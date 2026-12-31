"""Rewrites the expressions of a kernel so that they cost less. The values stay the same up to rounding.

  optimized(specs, strategy_of)     KernelSpecs -> Bodies, by the KERNEL_OPTIMIZE of each one

A Body is a list of definitions, name = expression, and the results. It is made in these steps:

1. every sum becomes a name. Sums that are equal up to a factor or the sign share it: b - a is -(a - b);
2. all negative and half powers of one base come from one 1/sqrt(base) or 1/base;
3. common subexpressions of what is left, as sympy finds them;
4. the definitions are ordered so that few values have to be kept at a time.

Strategies differ in what they do with whole kernels: fuse the ones that read the same fields, so that each value is
loaded once, or split one by its components, so that it needs fewer registers. The choice rests only on what can be
counted in the kernels.
"""
from collections import Counter
from dataclasses import dataclass, field, replace
from functools import cached_property

import pystencils as ps
import sympy as sp
from sympy.core.function import AppliedUndef

from .arithmetic import split as split_parts
from .parse import ParseError
from .storage import decoded

# Rules of thumb from measurements on an NVIDIA GPU (doc/benchmark.md); other devices differ.
MOST_FUSED = 150         # auto fuses kernels up to this number of live values
MOST_SPLIT = 80          # least_registers splits a kernel that has more
DIVISION = 4             # cost of a division or a root, in operations
FUNCTION = 16            # cost of exp, sin, ...
DECODING = 2             # cost of a function that sympy does not know: those in storage.py and arithmetic.py

NONE, AUTO = "none", "auto"
LEAST_OPERATIONS, LEAST_MEMORY, LEAST_REGISTERS = "least_operations", "least_memory", "least_registers"
STRATEGIES = (AUTO, LEAST_OPERATIONS, LEAST_MEMORY, LEAST_REGISTERS, NONE)


class rsqrt(sp.Function):
    """1/sqrt(x), which OpenCL has as one function."""
    nargs = 1


def is_leaf(e):
    return e.is_Atom or isinstance(e, ps.Field.Access)


# ---- what an expression costs

def operations(e):
    """Operations of one expression whose names are already computed."""
    if is_leaf(e):
        return 0
    if isinstance(e, AppliedUndef):
        return DECODING + sum(operations(a) for a in e.args)
    inner = sum(operations(a) for a in e.args)
    if e.is_Add or e.is_Mul:
        return inner + len(e.args) - 1 - (1 if e.is_Mul and e.args[0] == -1 else 0)
    if e.is_Pow:
        base, exponent = e.as_base_exp()
        if not (2 * exponent).is_Integer:
            return inner + 2 * FUNCTION
        size = abs(exponent)
        products = int(size).bit_length() - 1 + bin(int(size)).count("1") - 1 if size >= 1 else 0
        return inner + products + (0 if size.is_Integer else DIVISION) + (DIVISION if exponent < 0 else 0)
    if isinstance(e, rsqrt):
        return inner + DIVISION
    return inner + (1 if isinstance(e, (sp.Piecewise, sp.Abs)) or e.is_Boolean or e.is_Relational
                    or isinstance(e, sp.functions.elementary.piecewise.ExprCondPair) else FUNCTION)


@dataclass
class Body:
    spec: object              # the KernelSpec it computes
    strategy: str
    definitions: list         # (symbol, expression), in order
    results: list             # (access that is written, expression)
    types: dict = field(default_factory=dict)        # name -> C type, if it is not real_t
    terms: int = 0            # computed in the kind of DDT<kind>

    @cached_property
    def loads(self):
        """The values that are read, in the order of their first use."""
        found = {}
        for _, e in self.definitions + self.results:
            for a in sorted(e.atoms(ps.Field.Access), key=str):
                found.setdefault(a)
        return list(found)

    @cached_property
    def operations(self):
        return sum(operations(e) for _, e in self.definitions + self.results)

    @cached_property
    def live_values(self):
        """The largest number of values that are kept at the same time, if a value is loaded just before its first use."""
        steps = self.definitions + self.results
        names = {name for name, _ in self.definitions}
        first, last = {}, {}
        for n, (name, e) in enumerate(steps):
            for used in e.atoms(ps.Field.Access) | (e.free_symbols & names):
                first.setdefault(used, n)
                last[used] = n
        for n, (name, _) in enumerate(self.definitions):
            first[name] = n
        change = Counter()
        for value, n in first.items():
            change[n] += 1
            change[last.get(value, n) + 1] -= 1
        largest = now = 0
        for n in range(len(steps)):
            now += change[n]
            largest = max(largest, now)
        return largest


# ---- 1. names for sums

class Sums:
    def __init__(self, collect):
        self.collect = collect
        self.definitions = {}         # symbol -> sum
        self.names = {}               # sum -> symbol
        self.known = {}

    def name(self, e):
        """e with a name in place of every sum."""
        if is_leaf(e):
            return self.known.get(e, e)
        if e not in self.known:
            args = [self.name(a) for a in e.args]
            self.known[e] = self.sum(sp.Add(*args)) if e.is_Add else e.func(*args)
        return self.known[e]

    def sum(self, e):
        if not e.is_Add:
            return e
        factor, e = common_factor(e)
        if self.collect:
            e = self.collected(e)
            if not e.is_Add:
                return factor * e
        if e.could_extract_minus_sign():
            factor, e = -factor, sp.Add(*(-t for t in e.args))
        if e not in self.names:
            self.names[e] = sp.Dummy("s", real=True)
            self.definitions[self.names[e]] = e
        return factor * self.names[e]

    def collected(self, e):
        """a f + b f + c -> f (a + b) + c, beginning with the factor of the most terms."""
        while e.is_Add:
            counts = Counter(b for t in e.args for b, n in t.as_powers_dict().items()
                             if not b.is_number and n.is_Integer and n > 0)
            if not counts:
                return e
            most = max(counts.values())
            if most < 2 or most == len(e.args):
                return e
            f = min((b for b, n in counts.items() if n == most), key=sp.default_sort_key)
            having = [t for t in e.args if t.as_powers_dict().get(f, 0) >= 1 and t.as_powers_dict()[f].is_Integer]
            others = [t for t in e.args if t not in having]
            e = sp.Add(*others, f * self.sum(sp.Add(*(t / f for t in having))))
        return e


def common_factor(e):
    """(f, g) with e = f g: the number and the powers that all terms of the sum e have in common."""
    number, e = e.primitive()
    if not e.is_Add:
        return number, e
    powers = [t.as_powers_dict() for t in e.args]
    factor = sp.Integer(1)
    for base in powers[0]:
        exponents = [p.get(base, sp.Integer(0)) for p in powers]
        if base.is_number or not all(n.is_Rational for n in exponents):
            continue
        if all(n > 0 for n in exponents):
            factor *= base**min(exponents)
        elif all(n < 0 for n in exponents):
            factor *= base**max(exponents)
    return number * factor, e if factor == 1 else sp.Add(*(t / factor for t in e.args))


# ---- 2. roots and divisions

def with_few_divisions(definitions, results):
    """All negative powers of a base from one division, or from one 1/sqrt if there is a half power too."""
    exponents = {}
    for e in [*definitions.values(), *results]:
        for p in e.atoms(sp.Pow):
            base, n = p.as_base_exp()
            if not base.is_number and n.is_Rational and (2 * n).is_Integer and (n < 0 or not n.is_Integer):
                exponents.setdefault(base, set()).add(n)
    new, replaced = {}, {}
    for base, found in exponents.items():
        negative = [n for n in found if n < 0]
        if not negative:
            continue
        with_root = any(not n.is_Integer for n in negative)        # else base may be 0, and 1/sqrt cannot be used
        inverse = sp.Dummy("r" if with_root else "q", real=True)
        new[inverse] = rsqrt(base) if with_root else 1 / base
        for n in found:
            if n < 0:
                replaced[base**n] = inverse**(-2 * n if with_root else -n)
            elif with_root:
                replaced[base**n] = base**(n + sp.Rational(1, 2)) * inverse
    if not replaced:
        return definitions, results

    def put(e):
        return e.replace(lambda x: x.is_Pow and x in replaced, lambda x: replaced[x])
    # The base of an inverse can contain other inverses, but not itself.
    inverses = {s: rsqrt(put(e.args[0])) if isinstance(e, rsqrt) else 1 / put(e.args[0] if e.is_Pow else 1 / e)
                for s, e in new.items()}
    return {**{s: put(e) for s, e in definitions.items()}, **inverses}, [put(e) for e in results]


# ---- 4. order

def ordered(definitions, results):
    """The definitions that the results need, each just before it is needed; what needs more values comes first."""
    need = {}

    def names_in(e):
        return sorted((s for s in e.free_symbols if s in definitions), key=lambda s: (-need[s], str(s), s.dummy_index
                      if isinstance(s, sp.Dummy) else 0))

    def measure(s):
        if s not in need:
            parts = [s for s in definitions[s].free_symbols if s in definitions]
            for p in parts:
                measure(p)
            leaves = len(definitions[s].atoms(ps.Field.Access))
            need[s] = max([leaves + 1, *(n + i for i, n in enumerate(sorted((need[p] for p in parts), reverse=True)))])

    done = {}

    def visit(s):
        if s not in done:
            for p in names_in(definitions[s]):
                visit(p)
            done[s] = definitions[s]

    for e in results:
        for s in sorted((s for s in e.free_symbols if s in definitions), key=str):
            measure(s)
        for s in names_in(e):
            visit(s)
    return list(done.items())


def numbered(definitions, results):
    """Plain names in place of the unique symbols."""
    names = {s: sp.Symbol(f"xi_{n}", real=True) for n, (s, _) in enumerate(definitions)}
    return [(names[s], e.xreplace(names)) for s, e in definitions], [e.xreplace(names) for e in results]


# ---- a hint for the user

def subexpressions(expressions):
    """Every different subexpression."""
    found, left = set(), list(expressions)
    while left:
        e = left.pop()
        if e not in found:
            found.add(e)
            if not is_leaf(e):
                left.extend(e.args)
    return found


def points_of(e, among):
    """At how many grid points the expression is computed."""
    def place(a):
        return a.field.name, a.index, tuple(map(int, a.offsets))

    reads = e.atoms(ps.Field.Access)
    if not reads:
        return 1
    read = {place(a) for a in among if isinstance(a, ps.Field.Access)}
    name, index, start = place(next(iter(reads)))
    # Only where the kernel reads everything that the expression needs.
    steps = [[b - a for a, b in zip(start, end)] for n, i, end in read if (n, i) == (name, index)]
    possible = [step for step in steps
                if all((n, i, tuple(o + s for o, s in zip(at, step))) in read for n, i, at in map(place, reads))]
    return sum(e.xreplace({a: a.get_shifted(*step) for a in reads}) in among for step in possible)


# ---- one kernel

def rewritten(spec, strategy, collect):
    sums = Sums(collect)
    for a in spec.assignments.subexpressions:
        sums.known[a.lhs] = sums.name(a.rhs)
    targets = [a.lhs for a in spec.assignments.main_assignments]
    results = [sums.name(a.rhs) for a in spec.assignments.main_assignments]
    definitions, results = with_few_divisions(sums.definitions, results)
    symbols = sp.numbered_symbols("t", cls=sp.Dummy, real=True)
    shared, rest = sp.cse([*definitions.values(), *results], symbols=symbols)
    definitions = {**dict(shared), **dict(zip(definitions, rest))}
    definitions, results = numbered(ordered(definitions, rest[len(rest) - len(results):]), rest[len(rest) - len(results):])
    return Body(spec, strategy, definitions, list(zip(targets, results)))


def plain(spec):
    """Only the common subexpressions."""
    assignments = ps.simp.sympy_cse(spec.assignments)
    return Body(spec, NONE, [(a.lhs, a.rhs) for a in assignments.subexpressions],
                [(a.lhs, a.rhs) for a in assignments.main_assignments])


def body(spec, strategy):
    """The Body keeps the spec as it was: only the expressions deal with the number kinds."""
    assignments, parts = split_parts(spec) if spec.arithmetic else (spec.assignments, None)
    exact = replace(spec, assignments=decoded(assignments, spec.properties))
    best = plain(exact) if strategy == NONE else min((rewritten(exact, strategy, collect) for collect in (False, True)),
                                                     key=lambda b: b.operations)
    if parts:
        best = replace(best, definitions=parts.definitions + best.definitions, types=parts.types, terms=parts.terms)
    return replace(best, spec=spec)


# ---- cells away from an interface

def reads_neighbors(spec, field):
    return any(a.field.name == field and any(a.offsets) for a in spec.accesses)


def in_bulk(whole, field):
    """The Body for the cells where the field is constant around the cell: its neighbor values become the one of the cell."""
    spec = whole.spec
    center = {a: a.get_shifted(*(-o for o in a.offsets)) for a in spec.accesses if a.field.name == field}
    assignments = spec.assignments.new_with_substitutions(center, substitute_on_lhs=False)
    if any(a.rhs.has(sp.nan, sp.zoo, sp.oo, -sp.oo) for a in assignments.all_assignments):
        raise ParseError(f"KERNEL_INTERFACE_SOLVE: {spec.name} divides by 0 where {field} is constant. "
                         "Add a small number to that denominator")
    return body(replace(spec, assignments=assignments), whole.strategy)


# ---- fusing and splitting

def fused(specs):
    """One kernel with the results of all of them."""
    names = [s.written[0] for s in specs]
    first = specs[0]
    return replace(
        first, name="_".join([first.name, *names[1:]]), written=names,
        reads=list(dict.fromkeys(r for s in specs for r in s.reads)),
        assignments=ps.AssignmentCollection([a for s in specs for a in s.assignments.main_assignments],
                                            [a for s in specs for a in s.assignments.subexpressions]))


def parts(spec, count):
    """Kernels that each compute some of the components; one if all components need a common value."""
    main = spec.assignments.main_assignments
    if spec.assignments.subexpressions or len(main) < 2 or count < 2:
        return [spec]
    count = min(count, len(main))
    limits = [round(n * len(main) / count) for n in range(count + 1)]
    return [spec.part(n, main[a:b]) for n, (a, b) in enumerate(zip(limits, limits[1:]))]


def split(spec, strategy):
    """As few parts as fit in the registers; if none fit, one for each component."""
    whole = body(spec, strategy)
    count, bodies = 1, [whole]
    while max(b.live_values for b in bodies) > MOST_SPLIT and len(bodies) == count:
        count *= 2
        bodies = [body(p, strategy) for p in parts(spec, count)]
    return bodies


def can_join(group, spec):
    """Whether spec reads what the group reads, but not what it writes. Only rates have a version that makes a step.
    One kernel has one number kind."""
    written, read = {w for s in group for w in s.written}, {r for s in group for r in s.reads}
    alike = group[0].is_rate == spec.is_rate and group[0].arithmetic == spec.arithmetic
    return alike and bool(read & set(spec.reads)) and not written & set(spec.reads)


def optimized(specs, strategy_of):
    """The bodies of all kernels, in execution order. strategy_of(field) is its KERNEL_OPTIMIZE."""
    bodies, group = [], []

    def close():
        if len(group) > 1:
            one, each = body(fused(group), strategy), [b for s in group for b in single(s)]
            fewer = one.operations < sum(b.operations for b in each)
            fits = one.live_values <= MOST_FUSED
            if strategy == LEAST_MEMORY or (strategy == LEAST_OPERATIONS and fewer) or (strategy == AUTO and fits):
                bodies.append(one)
            else:
                bodies.extend(each)
        elif group:
            bodies.extend(single(group[0]))
        group.clear()

    def single(spec):
        return split(spec, strategy) if strategy == LEAST_REGISTERS else [body(spec, strategy)]

    strategy = None
    for spec in specs:
        its = strategy_of(spec.field)
        if group and not (its == strategy and its in (AUTO, LEAST_MEMORY, LEAST_OPERATIONS) and can_join(group, spec)):
            close()
        strategy = its
        group.append(spec)
    close()
    return bodies
