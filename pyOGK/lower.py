"""Lower a parsed solver to pystencils kernels.

Steps (doc/language.md, "What the generator derives"):

1. execution order: assignments are sorted by dependency; a cycle is an error;
2. index analysis: each index letter gets its index space from where it is
   used; letters not on the left-hand side are summed at the smallest
   subexpression containing all their uses, term by term in + and -; a single
   use inside a power, function or divisor is an error, as it is ambiguous;
3. expansion: one scalar expression per value of the free indices, with the
   constants as names such as Kappa_0_1 (zero entries drop out here);
4. discretisation, 2nd order, applied directly to expressions so inlined names
   can be evaluated at neighbour points:
     LAPLACIAN(f)        sum_d (f[+d] - 2 f + f[-d]) / h_d^2
     DIV(k GRAD(f))      face fluxes, k averaged to half points
                         (k constant: same as k LAPLACIAN(f))
     BIHARMONIC(f)       LAPLACIAN(LAPLACIAN(f))
     DIFF(f, x), other GRAD/DIV/DOT uses: central differences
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

from .parse import FUNCTIONS, Bin, Call, Neg, Num, ParseError, Ref, Sum

IDX = sp.symbols("idx_0:3")       # 1/dx, 1/dy, 1/dz
IDX2 = sp.symbols("idx2_0:3")     # 1/dx^2, ...
AXIS = {"x": 0, "y": 1, "z": 2}
FUNCS = {"exp": sp.exp, "log": sp.log, "sqrt": sp.sqrt, "sin": sp.sin, "cos": sp.cos,
         "tan": sp.tan, "atan": sp.atan, "tanh": sp.tanh, "abs": sp.Abs}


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
    return []


def refs(node):
    if isinstance(node, Ref):
        yield node
    for c in children(node):
        yield from refs(c)


def letters(node):
    return {i for r in refs(node) for i in r.indices if isinstance(i, str)}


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
    return node


def nonlinear(node, letter):
    """What makes a sum over the letter inside the node differ from one outside, if anything."""
    if isinstance(node, Call) and node.name in FUNCTIONS:
        return node.name
    if isinstance(node, Bin) and node.op == "^":
        return "a power"
    if isinstance(node, Bin) and node.op == "/" and letter in letters(node.b):
        return "a divisor"
    return None


def insert_sum(node, letter, n, inside=None):
    """Sum over the letter around the smallest part with all its uses, in each term of + and -."""
    if letter not in letters(node):
        return node
    if isinstance(node, Ref):
        if inside and node.indices.count(letter) == 1:
            raise ParseError(f"index {letter} is used only once inside {inside}, so it is not clear what is summed; "
                             'see "Indices" in doc/language.md')
        return Sum(letter, n, node)
    if isinstance(node, Bin) and node.op not in "+-" and letter in letters(node.a) & letters(node.b):
        return Sum(letter, n, node)
    inside = nonlinear(node, letter) or inside
    return with_children(node, lambda child: insert_sum(child, letter, n, inside))


def add_sums(rhs, free, spaces, sizes):
    for letter in sorted(letters(rhs) - set(free)):
        rhs = insert_sum(rhs, letter, sizes[spaces[letter]])
    return rhs


# ---------------------------------------------------------------- spatial vectors

def shift(expr, d, s):
    expr = sp.sympify(expr)
    acc = expr.atoms(ps.Field.Access)
    if not acc:
        return expr
    off = [0, 0, 0]
    off[d] = s
    return expr.subs({a: a.get_shifted(*off) for a in acc}, simultaneous=True)


def central(expr, d):
    return IDX[d] * (shift(expr, d, 1) - shift(expr, d, -1)) / 2


def face_div(k, f):
    """div(k grad f), compact, k averaged to faces."""
    k, f = sp.sympify(k), sp.sympify(f)
    out = 0
    for d in range(3):
        fp, fm = shift(f, d, 1), shift(f, d, -1)
        if not k.atoms(ps.Field.Access):
            out += IDX2[d] * k * (fp - 2 * f + fm)
        else:
            kp, km = (k + shift(k, d, 1)) / 2, (k + shift(k, d, -1)) / 2
            out += IDX2[d] * (kp * (fp - f) - km * (f - fm))
    return out


class Vec:
    """A spatial vector: sum of coef * GRAD(f) terms plus explicit components."""

    def __init__(self, flux=(), comps=(0, 0, 0)):
        self.flux = list(flux)
        self.comps = [sp.sympify(c) for c in comps]

    def __add__(self, o):
        return Vec(self.flux + o.flux, [a + b for a, b in zip(self.comps, o.comps)])

    def __neg__(self):
        return self.scale(-1)

    def __sub__(self, o):
        return self + (-o)

    def scale(self, s):
        return Vec([(s * c, f) for c, f in self.flux], [s * c for c in self.comps])

    def components(self):
        return [self.comps[d] + sum(c * central(f, d) for c, f in self.flux) for d in range(3)]

    def div(self):
        return (sum(face_div(c, f) for c, f in self.flux)
                + sum(central(self.comps[d], d) for d in range(3)))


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
    def __init__(self, program, sizes, values):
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
        for r in refs(e.rhs):
            if r.name in AXIS and not r.indices:
                continue
            spaces = self._decl_spaces(r.name)
            if len(r.indices) != len(spaces):
                raise ParseError(f"{where}: {r.name} takes {len(spaces)} indices")
            for i, s in zip(r.indices, spaces):
                if isinstance(i, int):
                    if not 0 <= i < self.sizes[s]:
                        raise ParseError(f"{where}: {r.name}[{i}] out of range")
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

    def entries(self, wanted):
        """Names of the entries, of all constants but the sizes, that are zero (wanted False) or not."""
        return [entry_name(name, idx) for name, value in self.values.items() if name not in self.p.size_names
                for idx in np.ndindex(value.shape) if bool(value[idx]) == wanted]

    # -- evaluation
    def value(self, name, idx):
        """An inlined name at the given component."""
        key = (name, idx)
        if key not in self.cache:
            e = self.eqs[name]
            self.cache[key] = self.eval(self.rhs[(name, False)], dict(zip(e.indices, idx)))
        return self.cache[key]

    def eval(self, node, env):
        if isinstance(node, Num):
            return sp.Float(node.value) if isinstance(node.value, float) else sp.Integer(node.value)
        if isinstance(node, Ref):
            idx = tuple(env[i] if isinstance(i, str) else i for i in node.indices)
            n = node.name
            if n in self.p.fields:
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
                    raise ParseError("vector * vector: use DOT")
                return a.scale(b) if va else b.scale(a) if vb else a * b
            if node.op == "/":
                scalar(b, "division")
                return a.scale(1 / b) if va else a / b
            if node.op == "^":
                return scalar(a, "^") ** scalar(b, "^")
            if node.op == "DOT":
                if not (va and vb):
                    raise ParseError("DOT needs two spatial vectors")
                return sum(x * y for x, y in zip(a.components(), b.components()))
        if isinstance(node, Call):
            if node.name == "DIFF":
                if len(node.args) != 2 or not (isinstance(node.args[1], Ref) and node.args[1].name in AXIS):
                    raise ParseError("DIFF(f, x|y|z)")
                return central(scalar(self.eval(node.args[0], env), "DIFF"), AXIS[node.args[1].name])
            if len(node.args) != 1:
                raise ParseError(f"{node.name} takes one argument")
            a = self.eval(node.args[0], env)
            if node.name == "GRAD":
                return Vec([(sp.Integer(1), scalar(a, "GRAD"))])
            if node.name == "DIV":
                if not isinstance(a, Vec):
                    raise ParseError("DIV needs a spatial vector")
                return a.div()
            if node.name == "LAPLACIAN":
                return face_div(1, scalar(a, "LAPLACIAN"))
            if node.name == "BIHARMONIC":
                return face_div(1, face_div(1, scalar(a, "BIHARMONIC")))
            return FUNCS[node.name](scalar(a, node.name))
        raise TypeError(node)

    # -- kernels
    def _components(self, e):
        """The right-hand side of e, one scalar expression per component."""
        rhs = self.rhs[(e.target, e.ddt)]
        for idx in product(*(range(self.sizes[s]) for s in self.p.fields[e.target])):
            yield scalar(self.eval(rhs, dict(zip(e.indices, idx))), e.target)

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
