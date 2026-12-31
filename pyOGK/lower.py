"""Lower a parsed solver to pystencils assignments, one kernel for each stored field and each time derivative.

Steps (doc/language.md, "What the generator derives"):

1. execution order: assignments are sorted by dependency; a cycle is an error;
2. index analysis: each index letter gets its index space from where it is used, and indices.py inserts the sums;
3. expansion: one scalar expression per value of the free indices, with the constants as names such as Kappa_0_1.
   Entries that are 0 or 1 drop out here, and equal entries of one constant get one name;
4. discretisation: differences.py. Derivatives along an axis that the mesh does not have are left out;
5. SUM_TO_ONE: r_i -= (1/N) sum_k r_k on the DDT right-hand side.

An assigned name that is declared as a field is stored: it gets its own kernel. An assigned name that is not declared
is inlined where it is used. What no DDT needs, directly or through other stored fields, is left out.
"""
import operator
import sys
from dataclasses import dataclass, replace
from functools import reduce
from graphlib import CycleError, TopologicalSorter
from itertools import product
from math import prod

import numpy as np
import pystencils as ps
import sympy as sp

from .differences import Differences, grad, scalar
from .indices import add_sums, refs
from .optimize import operations, points_of, subexpressions
from .parse import AXES, DIRECTION, SPACE, Num, Op, ParseError, Ref, Sum


def entry_name(name, idx):
    """Kappa_0_1 for Kappa[0, 1]; also in src/constants.cpp."""
    return "_".join([name, *map(str, idx)])


def of_scalars(name, function):
    return lambda *args: function(*(scalar(a, name) for a in args))


@dataclass
class KernelSpec:
    name: str
    field: str                    # the field with the equation
    written: list                 # fields written: the field, or its rate
    reads: list                   # fields read, and the value of each rate that is written
    assignments: object           # ps.AssignmentCollection
    is_rate: bool                 # whether it writes rates, not stored fields
    properties: dict              # field -> its properties, for all declared fields
    arithmetic: str = None        # the kind of DDT<kind>; None: real_t

    @property
    def radius(self):
        """The largest distance at which the kernel reads."""
        return max((abs(int(o)) for a in self.accesses for o in a.offsets), default=0)

    @property
    def accesses(self):
        return set().union(*(a.rhs.atoms(ps.Field.Access) for a in self.assignments.all_assignments))

    @property
    def results(self):
        """Field written -> its components that are computed."""
        found = {f: [] for f in self.written}
        for a in self.assignments.main_assignments:
            found[a.lhs.field.name].append(a.lhs.index[0])
        return found

    def part(self, number, assignments):
        """The kernel for some of the components."""
        return replace(self, name=f"{self.name}_part{number}", assignments=ps.AssignmentCollection(assignments, []))


class Lowering:
    def __init__(self, program, sizes, values, axes, order):
        """order is the one of the finite differences."""
        self.p, self.sizes, self.values = program, sizes, values
        self.eqs = {e.target: e for e in program.equations if not e.ddt}
        self.ddts = [e for e in program.equations if e.ddt]
        self.sequence = self._sequence()
        self.spaces = {}          # inlined name -> index spaces of its LHS
        self.rhs = {}             # equation key -> rhs with Sum nodes
        for e in [self.eqs[t] for t in self.sequence] + self.ddts:
            try:
                self._analyse(e)
            except ParseError as error:
                raise ParseError(f"line {e.line} ({f'DDT({e.target})' if e.ddt else e.target}): {error}")
        self.unused = []          # stored fields that no DDT needs; kernels() finds them
        self.ps_fields = {}
        for name, spaces in program.fields.items():
            self._field(name, spaces)
        for e in self.ddts:
            self._field(f"ddt_{e.target}", program.fields[e.target])
        self.cache = {}
        self.first = {name: self._first_entries(value) for name, value in self.values.items()}
        self.variables = {}       # (name, component) -> its symbol while DERIVATIVE differentiates by the name
        self.varied = frozenset() # the names it currently differentiates by
        self.differences = d = Differences(axes, order)
        self.operators = {
            "+": operator.add, "-": operator.sub, "*": operator.mul, "/": operator.truediv, "NEG": operator.neg,
            "GRAD": grad, "DIV": d.div, "DOT": d.dot, "LAPLACIAN": d.laplacian, "BIHARMONIC": d.biharmonic,
            **{name: of_scalars(name, function) for name, function in {
                "POW": operator.pow, "EXP": sp.exp, "LOG": sp.log, "SQRT": sp.sqrt, "SIN": sp.sin, "COS": sp.cos,
                "TAN": sp.tan, "ATAN": sp.atan, "TANH": sp.tanh, "ABS": sp.Abs}.items()}}

    # -- setup
    def _sequence(self):
        """The assigned names, each after the ones it depends on."""
        needs = {t: sorted({r.name for r in refs(e.rhs)} & set(self.eqs)) for t, e in self.eqs.items()}
        try:
            return list(TopologicalSorter(needs).static_order())
        except CycleError as error:
            raise ParseError("cycle among assignments: " + " -> ".join(reversed(error.args[1])))

    def _spaces_of(self, name):
        """The index spaces of anything that can be used in an expression."""
        if name == DIRECTION:
            return (SPACE,)
        if name in AXES:
            raise ParseError(f"{name} is an axis, so it has no value")
        for known in (self.p.fields, self.p.tensors, self.spaces):
            if name in known:
                return known[name]
        if name in self.p.scalars or name in self.p.index_spaces:
            return ()
        raise ParseError(f"unknown name {name}")

    def _analyse(self, e):
        space_of = {}             # letter -> its index space

        def use(letter, space):
            if space_of.setdefault(letter, space) != space:
                raise ParseError(f"index {letter} used in both {space_of[letter]} and {space}")

        def with_spaces(name, indices):
            spaces = self._spaces_of(name)
            if len(indices) != len(spaces):
                raise ParseError(f"{name} takes {len(spaces)} indices")
            return zip(indices, spaces)

        for r in refs(e.rhs):
            for i, space in with_spaces(r.name, r.indices):
                if isinstance(i, int):
                    if i >= self.sizes[space]:
                        raise ParseError(f"{r.name}[{i}] out of range")
                elif i in AXES:
                    if space != SPACE:
                        raise ParseError(f"{r.name}[{i}]: {i} is an axis, but this is an index of {space}")
                elif i in self.p.declared or i in self.eqs:
                    raise ParseError(f"{i} is a name, so it cannot be an index letter")
                else:
                    use(i, space)
        if e.target in self.p.fields:
            for i, space in with_spaces(e.target, e.indices):
                use(i, space)
        elif missing := [i for i in e.indices if i not in space_of]:
            raise ParseError(f"cannot infer the index space of {missing}")
        else:
            self.spaces[e.target] = tuple(space_of[i] for i in e.indices)
        self.rhs[e.target, e.ddt] = add_sums(e.rhs, e.indices, {i: self.sizes[s] for i, s in space_of.items()})

    def _field(self, name, spaces):
        if name in self.ps_fields:
            raise ParseError(f"the name {name} is reserved for a generated field")
        self.ps_fields[name] = ps.fields(f"{name}({prod(self.sizes[s] for s in spaces)}): double[3D]", layout="c")

    @staticmethod
    def _first_entries(value):
        """Size -> the first entry of that size, whose name all of them get."""
        first = {}
        for idx in np.ndindex(value.shape):
            first.setdefault(abs(int(value[idx])), idx)
        return first

    # -- what the generated files say about the fields and constants
    @property
    def fields(self):
        """The declared fields, without the ones that nothing needs."""
        return [f for f in self.p.fields if f not in self.unused]

    @property
    def components(self):
        """Number of components of every field and rate."""
        return {name: f.index_shape[0] for name, f in self.ps_fields.items() if name not in self.unused}

    def patterns(self):
        """Constant with indices -> its entries as bind in parse.py describes them."""
        return {name: [int(x) for x in value.flat] for name, value in self.values.items() if value.shape}

    def constants(self):
        """Entry name -> whether it is zero, for every entry of every constant."""
        out = {}
        for name, value in self.values.items():
            for idx in np.ndindex(value.shape):
                entry = entry_name(name, idx)
                if entry in out:
                    raise ParseError(f"two constants have an entry with the name {entry}; rename one of them")
                out[entry] = not value[idx]
        return out

    def reflections(self):
        """Field -> for each component the axes along which a reflection changes its sign, such as xy, or - if none.

        It changes once for each index of the space x, y, z that is the axis. Only fields with such an index are listed.
        """
        def flips(spaces, idx):
            along = [i for s, i in zip(spaces, idx) if s == SPACE]
            return "".join(a for a, axis in AXES.items() if along.count(axis) % 2) or "-"

        return {name: [flips(spaces, idx) for idx in self._indices(spaces)]
                for name, spaces in self.p.fields.items() if SPACE in spaces and name not in self.unused}

    def _indices(self, spaces):
        return product(*(range(self.sizes[s]) for s in spaces))

    # -- evaluation
    def eval(self, node, env):
        """The expression for one value of each letter: env has the number of every letter, and of x, y, z."""
        match node:
            case Num(value):
                return sp.sympify(value)
            case Ref(name, indices):
                return self.component(name, tuple(self.number(i, env) for i in indices))
            case Sum(index, size, arg):
                return reduce(operator.add, (self.eval(arg, {**env, index: i}) for i in range(size)))
            case Op("DIFF", (f, axis)):
                return self.differences.diff(self.eval(f, env), self.axis(axis, env))
            case Op("ENTRY", (axis, *entries)):
                return self.eval(entries[self.axis(axis, env)], env)
            case Op("DERIVATIVE", (f, x)):
                return self.derivative(f, x, env)
            case Op(name, args):
                return self.operators[name](*(self.eval(a, env) for a in args))

    @staticmethod
    def number(index, env):
        return env[index] if isinstance(index, str) else index

    def axis(self, direction, env):
        """The number of the axis that DIRECTION[k] stands for."""
        return self.number(direction.indices[0], env)

    def component(self, name, idx):
        """One component of a field, an assigned name or a constant."""
        if name in self.varied:
            return self.variables.setdefault((name, idx), sp.Dummy(entry_name(name, idx), real=True))
        if name in self.p.fields:
            if self.varied and name in self.eqs and scalar(self.assigned(name, idx), name).atoms(sp.Dummy):
                raise ParseError(f"DERIVATIVE of the stored field {name}: "
                                 "leave out its declaration, so that it is inlined")
            shape = [self.sizes[s] for s in self.p.fields[name]]
            return self.ps_fields[name](int(np.ravel_multi_index(idx, shape)) if shape else 0)
        if name in self.eqs:
            return self.assigned(name, idx)
        if name in self.p.size_names:
            return sp.Integer(int(self.values[name]))
        if name in self.values:        # a name, which the app defines
            value = int(self.values[name][idx])
            if not value:
                return sp.Integer(0)
            if not idx:
                return sp.Symbol(name, real=True)
            if abs(value) == 1:
                return sp.Integer(value)
            return (1 if value > 0 else -1) * sp.Symbol(entry_name(name, self.first[name][abs(value)]), real=True)
        raise ParseError(f"unknown name {name}")

    def assigned(self, name, idx):
        """The right-hand side of an assigned name."""
        key = (name, idx, self.varied)
        if key not in self.cache:
            self.cache[key] = self.right_hand_side(self.eqs[name], idx)
        return self.cache[key]

    def right_hand_side(self, e, idx):
        return self.eval(self.rhs[e.target, e.ddt], {**AXES, **dict(zip(e.indices, idx))})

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
        slope = slope.replace(sp.sign, lambda s: sp.Piecewise((-1, s < 0), (1, s > 0), (0, True)))        # from ABS
        return slope.xreplace({symbol: self.component(name, idx)
                               for (name, idx), symbol in self.variables.items() if name == x.name})

    # -- kernels
    def _reads(self, e):
        """Declared fields e refers to, directly or through inlined names."""
        out = {}                  # a dict keeps the order
        for r in refs(e.rhs):
            if r.name in self.p.fields:
                out[r.name] = None
            elif r.name in self.eqs:
                out |= dict.fromkeys(self._reads(self.eqs[r.name]))
        return list(out)

    def _kernel(self, e, name, written):
        rates = [scalar(self.right_hand_side(e, idx), e.target) for idx in self._indices(self.p.fields[e.target])]
        mean = []
        if "SUM_TO_ONE" in self.p.properties[e.target]:
            if len(e.indices) != 1:
                raise ParseError("SUM_TO_ONE needs a field with one index")
            symbol = sp.Symbol(f"{e.target}_mean", real=True)
            own = [sp.Symbol(f"{e.target}_rate_{i}", real=True) for i in range(len(rates))]
            mean = [*map(ps.Assignment, own, rates), ps.Assignment(symbol, sum(own) / len(own))]
            rates = [r - symbol for r in own]
        field = self.ps_fields[written]
        assignments = ps.AssignmentCollection([ps.Assignment(field(i), r) for i, r in enumerate(rates)], mean)
        return KernelSpec(f"{self.p.solver}_{name}", e.target, [written], self._reads(e), assignments, e.ddt,
                          self.p.properties, e.kind)

    def repeated(self, spec, least=20):
        """(name, operations, points) of the most expensive inlined name that the kernel computes at several points."""
        costs = []
        among = subexpressions(a.rhs for a in spec.assignments.all_assignments)
        for name in self.spaces:
            values = [v for (n, _, varied), v in self.cache.items()
                      if n == name and not varied and isinstance(v, sp.Expr) and not v.is_Mul]
            # One component is enough. A product is left out, because sympy does not keep it as one expression.
            cost, value = max(((operations(v), v) for v in values), key=operator.itemgetter(0), default=(0, None))
            if cost >= least and (points := points_of(value, among)) > 1:
                costs.append((name, cost, points))
        return sorted(costs, key=lambda cost: cost[1] * cost[2])[-1:]

    def _needed(self, spec, components):
        """The kernel without the components that nothing needs, and without the fields that only they read."""
        main = [a for a in spec.assignments.main_assignments if a.lhs.index[0] in components]
        spec = replace(spec, assignments=ps.AssignmentCollection(main, spec.assignments.subexpressions))
        read = {a.field.name for a in spec.accesses}
        return replace(spec, reads=[f for f in spec.reads if f in read])

    def kernels(self):
        """In execution order, only the ones that a DDT needs."""
        stored = [self._kernel(self.eqs[t], t, t) for t in self.sequence if t in self.p.fields]
        rates = [self._kernel(e, f"ddt_{e.target}", f"ddt_{e.target}") for e in self.ddts]
        everything, needed = {}, {}
        for spec in rates:
            everything[spec.field] = self._needed(spec, range(len(spec.assignments.main_assignments)))
        for spec in [*everything.values()]:
            for a in spec.accesses:
                needed.setdefault(a.field.name, set()).add(a.index[0])
        kept = []
        for spec in reversed(stored):
            if spec.field not in needed:
                self.unused.append(spec.field)
                print(f"pyOGK: no DDT needs {spec.field}, so it is not computed", file=sys.stderr)
                continue
            spec = self._needed(spec, needed[spec.field])
            kept.insert(0, spec)
            for a in spec.accesses:
                needed.setdefault(a.field.name, set()).add(a.index[0])
        # The kernels that make an Euler step also read the value.
        rates = [replace(s, reads=list(dict.fromkeys([*s.reads, s.field]))) for s in everything.values()]
        return kept + rates
