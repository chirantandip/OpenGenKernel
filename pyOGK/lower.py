"""Lower a parsed solver to pystencils kernels.

Steps (doc/language.md, "What the generator derives"):

1. execution order: assignments are sorted by dependency; a cycle is an error;
2. index analysis: each index letter gets its index space from where it is
   used; letters not on the left-hand side are summed over the smallest
   product containing all their uses, term by term in + and -; a single use in
   a term is an error, unless SUM says where the sum is;
3. expansion: one scalar expression per value of the free indices, with the
   constants as names such as Kappa_0_1 (zero entries drop out here);
4. discretisation, of the order KERNEL_ORDER, applied directly to expressions so
   inlined names can be evaluated at neighbour points:
     LAPLACIAN(f)        central second differences
     DIV(k GRAD(f))      difference of the fluxes k GRAD(f) through the cell faces
                         (k constant: k LAPLACIAN(f))
     BIHARMONIC(f)       LAPLACIAN(LAPLACIAN(f))
     DIFF(f, x) and DOT(GRAD(f), GRAD(g)): central first differences
   Derivatives along an axis that the mesh does not have are left out;
5. SUM_TO_ONE: r_i -= (1/N) sum_k r_k on the DDT right-hand side.

An assigned name that is declared as a field is stored: it gets its own
kernel. An assigned name that is not declared is inlined where it is used.
"""
from dataclasses import dataclass
from itertools import product
from math import prod

import numpy as np
import sympy as sp
import pystencils as ps

from .parse import AXES, DIRECTION, SPACE, Bin, Call, Neg, Num, ParseError, Pick, Ref, Sum

IDX = sp.symbols("idx_0:3", real=True)        # 1/dx, 1/dy, 1/dz
IDX2 = sp.symbols("idx2_0:3", real=True)      # 1/dx^2, ...
FUNCS = {"EXP": sp.exp, "LOG": sp.log, "SQRT": sp.sqrt, "SIN": sp.sin, "COS": sp.cos,
         "TAN": sp.tan, "ATAN": sp.atan, "TANH": sp.tanh, "ABS": sp.Abs}


def entry_name(name, idx):
    """Kappa_0_1 for Kappa[0, 1]; also in src/constants.cpp."""
    return "_".join([name, *map(str, idx)])


# ---------------------------------------------------------------- tree helpers

def children(node):
    if isinstance(node, Bin):
        return [node.a, node.b]
    if isinstance(node, (Neg, Sum)):
        return [node.arg]
    if isinstance(node, Call):
        return list(node.args)
    if isinstance(node, Pick):
        return [node.axis, *node.entries]
    return []


def refs(node):
    if isinstance(node, Ref):
        yield node
    for c in children(node):
        yield from refs(c)


def letters(node):
    """The index letters in a node, without those that belong to a SUM inside it. x, y, z are no letters."""
    if isinstance(node, Ref):
        return {i for i in node.indices if isinstance(i, str) and i not in AXES}
    found = set().union(*map(letters, children(node)))
    return found - {node.index} if isinstance(node, Sum) else found


def with_children(node, change):
    """Copy of the node with change(child) in place of each child."""
    if isinstance(node, Bin):
        return Bin(node.op, change(node.a), change(node.b))
    if isinstance(node, Neg):
        return Neg(change(node.arg))
    if isinstance(node, Sum):
        return Sum(node.index, node.n, change(node.arg))
    if isinstance(node, Call):
        return Call(node.name, tuple(change(a) for a in node.args))
    if isinstance(node, Pick):
        return Pick(change(node.axis), tuple(change(e) for e in node.entries))
    return node


def insert_sum(node, letter, n):
    """Sum over the letter around the smallest product with all its uses, in each term of + and -."""
    if letter not in letters(node):
        return node
    if isinstance(node, Ref) and node.indices.count(letter) == 1:
        raise ParseError(f"index {letter} is used only once in a term; write SUM({letter}, ...) if a sum is meant")
    is_product = not (isinstance(node, Pick) or isinstance(node, Bin) and node.op in "+-")
    if isinstance(node, Ref) or is_product and sum(letter in letters(c) for c in children(node)) > 1:
        return Sum(letter, n, node)
    return with_children(node, lambda child: insert_sum(child, letter, n))


def complete_sums(node, size_of, outside):
    """Check the letters of the written SUMs, and fill in their sizes. outside: the letters that a SUM cannot have."""
    if isinstance(node, Sum):
        if node.index not in letters(node.arg):
            raise ParseError(f"SUM({node.index}, ...) does not use {node.index}")
        if node.index in outside:
            raise ParseError(f"index {node.index} belongs to SUM({node.index}, ...), so it cannot be used outside of it")
        return Sum(node.index, size_of(node.index), complete_sums(node.arg, size_of, outside | letters(node.arg)))
    return with_children(node, lambda child: complete_sums(child, size_of, outside))


def add_sums(rhs, free, spaces, sizes):
    def size_of(letter):
        return sizes[spaces[letter]]

    summed = letters(rhs) - set(free)
    rhs = complete_sums(rhs, size_of, letters(rhs) | set(free))
    for letter in sorted(summed):
        rhs = insert_sum(rhs, letter, size_of(letter))
    return rhs


# ---------------------------------------------------------------- spatial vectors

class Vec:
    """A spatial vector: sum of coef * GRAD(f) terms."""

    def __init__(self, flux):
        self.flux = list(flux)

    def __add__(self, o):
        return Vec(self.flux + o.flux)

    def __neg__(self):
        return self.scale(-1)

    def __sub__(self, o):
        return self + (-o)

    def scale(self, s):
        return Vec([(s * c, f) for c, f in self.flux])


def weights(derivative, points):
    """Whole numbers and their divisor, which give a derivative at 0 from the values at the points."""
    exact = sp.finite_diff_weights(derivative, points, 0)[derivative][-1]
    divisor = sp.ilcm(*(w.q for w in exact))
    return [w * divisor for w in exact], divisor


class Differences:
    """Finite differences on a mesh with the given axes. Along any other axis nothing changes, so derivatives are 0."""

    def __init__(self, axes, order):
        self.axes = [AXES[a] for a in axes]
        self.shifted = {}
        self.reach = order // 2
        points = range(-self.reach, self.reach + 1)
        # From a face to the points around it, or from a point to the faces around it.
        halves = [s + sp.Rational(1, 2) for s in range(-self.reach, self.reach)]
        self.first, self.second = weights(1, points), weights(2, points)
        self.at_face, self.across_face = weights(0, halves), weights(1, halves)

    def shift(self, expr, d, s):
        key = (expr, d, s)
        if key not in self.shifted:
            if variables := [v.name for v in expr.atoms(sp.Dummy)]:
                raise ParseError(f"DERIVATIVE by {min(variables)}: it is also used in a spatial derivative")
            off = [0, 0, 0]
            off[d] = s
            self.shifted[key] = expr.xreplace({a: a.get_shifted(*off) for a in expr.atoms(ps.Field.Access)})
        return self.shifted[key]

    def combine(self, numbers, expr, d, start):
        """Weighted sum of expr at the points start, start + 1, ... along axis d."""
        return sum((w * self.shift(expr, d, s) for s, w in enumerate(numbers, start) if w), sp.Integer(0))

    def central(self, f, d):
        if d not in self.axes:
            return sp.Integer(0)
        numbers, divisor = self.first
        return IDX[d] * self.combine(numbers, sp.sympify(f), d, -self.reach) / divisor

    def second_difference(self, f, d):
        numbers, divisor = self.second
        return self.combine(numbers, f, d, -self.reach) / divisor

    def flux_difference(self, k, f, d):
        """Difference of the fluxes k * (slope of f). What leaves a cell enters another one, so the total is conserved."""
        numbers, divisor = self.across_face
        slope = self.combine(numbers, f, d, 1 - self.reach)         # all three at the face between points 0 and 1
        k_there = self.combine(self.at_face[0], k, d, 1 - self.reach) / self.at_face[1]
        return self.combine(numbers, k_there * slope, d, -self.reach) / divisor**2

    def div_grad(self, k, f):
        """div(k grad f)"""
        k, f = sp.sympify(k), sp.sympify(f)
        if k.atoms(ps.Field.Access, sp.Dummy):        # shift reports a Dummy
            return sum((IDX2[d] * self.flux_difference(k, f, d) for d in self.axes), sp.Integer(0))
        return sum((IDX2[d] * k * self.second_difference(f, d) for d in self.axes), sp.Integer(0))

    def div(self, v):
        return sum((self.div_grad(k, f) for k, f in v.flux), sp.Integer(0))

    def dot(self, u, v):
        components = [[sum(k * self.central(f, d) for k, f in w.flux) for d in self.axes] for w in (u, v)]
        return sum((a * b for a, b in zip(*components)), sp.Integer(0))


def scalar(v, what):
    if isinstance(v, Vec):
        raise ParseError(f"{what} needs a scalar, got a spatial vector")
    return v


# ---------------------------------------------------------------- lowering

@dataclass
class KernelSpec:
    name: str
    written: str                  # field written
    reads: list                   # fields the equation refers to, whatever the values
    assignments: object           # ps.AssignmentCollection
    radius: int


class Lowering:
    def __init__(self, program, sizes, values, axes, order):
        self.differences = Differences(axes, order)
        self.p, self.sizes, self.values = program, sizes, values
        self.eqs = {e.target: e for e in program.equations if not e.ddt}
        self.ddts = [e for e in program.equations if e.ddt]
        self.order = self._order()
        self.spaces = {}          # inlined name -> index spaces of its LHS
        self.rhs = {}             # equation key -> rhs with Sum nodes
        for e in [self.eqs[t] for t in self.order] + self.ddts:
            self._analyse(e)
        self.ps_fields = {}
        for name, spaces in program.fields.items():
            self._field(name, spaces)
        for e in self.ddts:
            self._field(f"ddt_{e.target}", program.fields[e.target])
        self.cache = {}
        self.variables = {}       # (name, component) -> its symbol while DERIVATIVE differentiates by the name
        self.varied = frozenset() # the names it currently differentiates by

    # -- setup
    def _order(self):
        deps = {t: {r.name for r in refs(e.rhs)} & set(self.eqs) for t, e in self.eqs.items()}
        order, state = [], {}

        def visit(t, stack):
            if state.get(t) == 1:
                raise ParseError("cycle among assignments: " + " -> ".join(stack + [t]))
            if state.get(t) == 2:
                return
            state[t] = 1
            for d in sorted(deps[t]):
                visit(d, stack + [t])
            state[t] = 2
            order.append(t)

        for t in self.eqs:
            visit(t, [])
        return order

    def _decl_spaces(self, name):
        if name == DIRECTION:
            return (SPACE,)
        if name in AXES:
            raise ParseError(f"{name} is an axis, so it has no value")
        if name in self.p.fields:
            return self.p.fields[name]
        if name in self.p.tensors:
            return self.p.tensors[name]
        if name in self.spaces:
            return self.spaces[name]
        if name in self.p.scalars or name in self.p.index_spaces:
            return ()
        if name in self.eqs:
            raise ParseError(f"{name} used before its index spaces are known")
        raise ParseError(f"unknown name {name}")

    def _analyse(self, e):
        where = f"line {e.line} ({'DDT(' + e.target + ')' if e.ddt else e.target})"
        ls = {}
        names = self.p.declared | set(self.eqs)
        for r in refs(e.rhs):
            spaces = self._decl_spaces(r.name)
            if len(r.indices) != len(spaces):
                raise ParseError(f"{where}: {r.name} takes {len(spaces)} indices")
            for i, s in zip(r.indices, spaces):
                if isinstance(i, int):
                    if not 0 <= i < self.sizes[s]:
                        raise ParseError(f"{where}: {r.name}[{i}] out of range")
                elif i in AXES:
                    if s != SPACE:
                        raise ParseError(f"{where}: {r.name}[{i}]: {i} is an axis, but this is an index of {s}")
                elif i in names:
                    raise ParseError(f"{where}: {i} is a name, so it cannot be an index letter")
                elif ls.setdefault(i, s) != s:
                    raise ParseError(f"{where}: index {i} used in both {ls[i]} and {s}")
        if e.target in self.p.fields:
            lhs_spaces = self.p.fields[e.target]
            if len(e.indices) != len(lhs_spaces):
                raise ParseError(f"{where}: {e.target} takes {len(lhs_spaces)} indices")
            for i, s in zip(e.indices, lhs_spaces):
                if ls.setdefault(i, s) != s:
                    raise ParseError(f"{where}: index {i} used in both {ls[i]} and {s}")
        else:
            missing = [i for i in e.indices if i not in ls]
            if missing:
                raise ParseError(f"{where}: cannot infer the index space of {missing}")
            self.spaces[e.target] = tuple(ls[i] for i in e.indices)
        try:
            self.rhs[(e.target, e.ddt)] = add_sums(e.rhs, e.indices, ls, self.sizes)
        except ParseError as error:
            raise ParseError(f"{where}: {error}")

    def _field(self, name, spaces):
        if name in self.ps_fields:
            raise ParseError(f"the name {name} is reserved for a generated field")
        w = prod(self.sizes[s] for s in spaces)
        self.ps_fields[name] = ps.fields(f"{name}({w}): double[3D]", layout="c")

    @property
    def components(self):
        """Number of components of every declared field and rate."""
        return {name: f.index_shape[0] for name, f in self.ps_fields.items()}

    def _flat(self, spaces, idx):
        flat = 0
        for s, i in zip(spaces, idx):
            flat = flat * self.sizes[s] + i
        return flat

    def constant(self, name, idx):
        """An index-space size is a number, any other constant a name. The app defines the names."""
        if name in self.p.size_names:
            return sp.Integer(int(self.values[name]))
        return sp.Symbol(entry_name(name, idx), real=True) if self.values[name][idx] else sp.Integer(0)

    def constants(self):
        """Entry name -> value, for every entry of every constant."""
        out = {}
        for name, value in self.values.items():
            for idx in np.ndindex(value.shape):
                entry = entry_name(name, idx)
                if entry in out:
                    raise ParseError(f"two constants have an entry with the name {entry}; rename one of them")
                out[entry] = value[idx]
        return out

    def reflections(self):
        """Field -> for each component the axes along which a reflection changes its sign, such as xy, or - if none.

        It changes once for each index of the space x, y, z that is the axis. Only fields with such an index are listed.
        """
        def flips(spaces, idx):
            along = [i for s, i in zip(spaces, idx) if s == SPACE]
            return "".join(a for a, axis in AXES.items() if along.count(axis) % 2) or "-"

        return {name: [flips(spaces, idx) for idx in product(*(range(self.sizes[s]) for s in spaces))]
                for name, spaces in self.p.fields.items() if SPACE in spaces}

    # -- evaluation
    @staticmethod
    def at(e, idx):
        """The numbers that x, y, z and the letters on the left-hand side of e stand for."""
        return {**AXES, **dict(zip(e.indices, idx))}

    def value(self, name, idx):
        """An assigned name at the given component."""
        key = (name, idx, self.varied)
        if key not in self.cache:
            e = self.eqs[name]
            self.cache[key] = self.eval(self.rhs[(name, False)], self.at(e, idx))
        return self.cache[key]

    def derivative(self, f, x, env):
        """Partial derivative of f by the name x; what f uses is followed until x is reached."""
        if x.name not in self.p.fields and x.name not in self.eqs:
            raise ParseError(f"DERIVATIVE by {x.name}, which is not a field or an assigned name")
        scalar(self.eval(x, env), "DERIVATIVE")
        outer = self.varied
        self.varied = outer | {x.name}
        try:
            slope = sp.diff(scalar(self.eval(f, env), "DERIVATIVE"), self.eval(x, env))
        finally:
            self.varied = outer
        slope = slope.replace(sp.sign, lambda s: sp.Piecewise((-1, s < 0), (1, s > 0), (0, True)))        # from abs
        return slope.xreplace({symbol: sp.sympify(self.eval(Ref(name, idx), {}))
                               for (name, idx), symbol in self.variables.items() if name == x.name})

    def eval(self, node, env):
        if isinstance(node, Num):
            return sp.Float(node.value) if isinstance(node.value, float) else sp.Integer(node.value)
        if isinstance(node, Ref):
            idx = tuple(env[i] if isinstance(i, str) else i for i in node.indices)
            n = node.name
            if n in self.varied:
                return self.variables.setdefault((n, idx), sp.Dummy(entry_name(n, idx), real=True))
            if n in self.p.fields:
                if self.varied and n in self.eqs and sp.sympify(self.value(n, idx)).atoms(sp.Dummy):
                    raise ParseError(f"DERIVATIVE of the stored field {n}: leave out its declaration, so that it is inlined")
                return self.ps_fields[n](self._flat(self.p.fields[n], idx))
            if n in self.eqs:
                return self.value(n, idx)
            if n in self.values:
                return self.constant(n, idx)
            raise ParseError(f"unknown name {n}")
        if isinstance(node, Neg):
            return -self.eval(node.arg, env)
        if isinstance(node, Sum):
            vals = [self.eval(node.arg, {**env, node.index: v}) for v in range(node.n)]
            out = vals[0]
            for v in vals[1:]:
                out = out + v
            return out
        if isinstance(node, Bin):
            a, b = self.eval(node.a, env), self.eval(node.b, env)
            va, vb = isinstance(a, Vec), isinstance(b, Vec)
            if node.op in "+-":
                if va != vb:
                    raise ParseError("cannot add a scalar and a spatial vector")
                return a + b if node.op == "+" else a - b
            if node.op == "*":
                if va and vb:
                    raise ParseError("a product of two spatial vectors is written DOT(u, v)")
                return a.scale(b) if va else b.scale(a) if vb else a * b
            if node.op == "/":
                scalar(b, "division")
                return a.scale(1 / b) if va else a / b
            if node.op == "POW":
                return scalar(a, "POW") ** scalar(b, "POW")
            if node.op == "DOT":
                if not (va and vb):
                    raise ParseError("DOT needs two whole vectors, such as GRAD(f); for components write u[k] * v[k]")
                return self.differences.dot(a, b)
        if isinstance(node, Call):
            if node.name == "DIFF":
                f, axis = node.args
                return self.differences.central(scalar(self.eval(f, env), "DIFF"), self.axis(axis, env))
            if node.name == "DERIVATIVE":
                return self.derivative(*node.args, env)
            a = self.eval(node.args[0], env)
            if node.name == "GRAD":
                return Vec([(sp.Integer(1), scalar(a, "GRAD"))])
            if node.name == "DIV":
                if not isinstance(a, Vec):
                    raise ParseError("DIV needs a whole vector, such as k * GRAD(f); for components write DIFF(v[k], k)")
                return self.differences.div(a)
            if node.name == "LAPLACIAN":
                return self.differences.div_grad(1, scalar(a, "LAPLACIAN"))
            if node.name == "BIHARMONIC":
                laplacian = self.differences.div_grad(1, scalar(a, "BIHARMONIC"))
                return self.differences.div_grad(1, laplacian)
            return FUNCS[node.name](scalar(a, node.name))
        if isinstance(node, Pick):
            return self.eval(node.entries[self.axis(node.axis, env)], env)
        raise TypeError(node)

    @staticmethod
    def axis(node, env):
        """The number of the axis that DIRECTION[k] stands for."""
        k, = node.indices
        return env[k] if isinstance(k, str) else k

    # -- kernels
    def _components(self, e):
        """The right-hand side of e, one scalar expression per component."""
        rhs = self.rhs[(e.target, e.ddt)]
        for idx in product(*(range(self.sizes[s]) for s in self.p.fields[e.target])):
            yield scalar(self.eval(rhs, self.at(e, idx)), e.target)

    def _reads(self, e):
        """Declared fields e refers to, directly or through inlined names."""
        out = []
        for r in refs(e.rhs):
            found = ([r.name] if r.name in self.p.fields
                     else self._reads(self.eqs[r.name]) if r.name in self.eqs else [])
            out += [f for f in found if f not in out]
        return out

    def _spec(self, e, name, written, exprs, sub=()):
        fld = self.ps_fields[written]
        ac = ps.AssignmentCollection([ps.Assignment(fld(i), v) for i, v in enumerate(exprs)], list(sub))
        acc = {x for a in ac.all_assignments for x in sp.sympify(a.rhs).atoms(ps.Field.Access)}
        radius = max((abs(int(o)) for a in acc for o in a.offsets), default=0)
        return KernelSpec(name, written, self._reads(e), ac, radius)

    def kernels(self):
        solver = self.p.solver
        out = [self._spec(self.eqs[t], f"{solver}_{t}", t, self._components(self.eqs[t]))
               for t in self.order if t in self.p.fields]
        for e in self.ddts:
            vals, sub = list(self._components(e)), []
            if "SUM_TO_ONE" in self.p.properties[e.target]:
                if len(e.indices) != 1:
                    raise ParseError("SUM_TO_ONE needs a field with one index")
                mean = sp.Symbol(f"{e.target}_mean")
                sub = [ps.Assignment(mean, sum(vals) / len(vals))]
                vals = [v - mean for v in vals]
            out.append(self._spec(e, f"{solver}_ddt_{e.target}", f"ddt_{e.target}", vals, sub))
        return out
