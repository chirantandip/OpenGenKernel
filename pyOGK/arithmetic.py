"""Kernels that compute in a number kind: DDT<i32>(phi) = ...;

A part of an equation that has only sums and products of fields is a sum of terms n*c*M: a whole number, constants, and
a product of field values. It is computed in the kind, and its result is a real_t:

    e = exponent_i32(sum of |n*c|)              so that the sum below fits, whatever the constants are
    m = mantissa_i32(c, e)                      c * 2^e
    p = result_i32(sum of n*scaled_i32(m, M), e)

M = times_i32(times_i32(a, b), c) must stay in the range of the kind, as fields between 0 and 1 do. Everything else,
such as a root or a division by a field, is computed in real_t with all that is in it: under a root, very small values
often count, for which an integer has few digits. For the same reason the factors of such a product are separate parts.

Equal terms have the same n*c, so they cancel exactly. A large n would take digits from m, so it becomes part of c where
it can: an unsigned kind needs it, because it has no differences that are 0 in a uniform field.
Rounding goes to the nearest number, and to an even one if two are equally near. Upwards would be a drift, because
constants such as 0.5 give many such cases.
"""
import math
import operator
from collections import defaultdict
from functools import reduce

import pystencils as ps
import sympy as sp

from .parse import ParseError
from .storage import KINDS, center, storage_of

LARGEST_NUMBER = 8       # n
MOST_TERMS = 1000        # a part that could have more is computed as several ones, which are joined in real_t


class Parts:
    """The parts of one kernel, as definitions of names. Used by split."""

    def __init__(self, kind, properties):
        self.kind, self.properties = kind, properties
        self.definitions, self.types = [], {}        # [(name, expression)] in order, name -> C type
        self.terms = 0
        self.names, self.sizes, self.known = {}, {}, {}

    # -- names
    def name(self, letter, expression, c_type):
        """The name of an expression, which is computed once."""
        if expression not in self.names:
            name = sp.Symbol(f"{letter}_{sum(n.name.startswith(letter + '_') for n in self.types)}", real=True)
            self.names[expression] = name
            self.definitions.append((name, expression))
            self.types[name] = c_type
        return self.names[expression]

    def call(self, function, *args):
        return sp.Function(f"{function}_{self.kind.name}", real=True)(*args)

    # -- what is a part
    def is_number(self, access):
        """Only integers have a known range, so only they can be read as integers."""
        storage = storage_of(self.properties.get(access.field.name, ()))
        return not self.kind.is_integer or bool(storage and storage.is_integer)

    def size(self, e):
        """The largest number of terms that e can have; None if it is not a polynomial of the fields."""
        if e not in self.sizes:
            self.sizes[e] = self._size(e)
        return self.sizes[e]

    def _size(self, e):
        if isinstance(e, ps.Field.Access):
            return (1 if self.kind.is_unsigned or not any(e.offsets) else 2) if self.is_number(e) else None
        if not e.has(ps.Field.Access):
            return 1
        if e.is_Add or e.is_Mul:
            sizes = [self.size(a) for a in e.args]
            return None if None in sizes else sum(sizes) if e.is_Add else reduce(operator.mul, sizes)
        if e.is_Pow and e.exp.is_Integer and e.exp > 0:
            size = self.size(e.base)
            return size and size**int(e.exp)
        return None

    def split(self, e):
        """e with a name in place of each part."""
        if e.is_Atom or isinstance(e, ps.Field.Access) or not e.has(ps.Field.Access):
            return e
        if e not in self.known:
            if (self.size(e) or MOST_TERMS + 1) <= MOST_TERMS:
                self.known[e] = self.part(e)
            else:
                self.known[e] = self.joined(e) if e.is_Add or e.is_Mul else e
        return self.known[e]

    def joined(self, e):
        """A sum or product that is not one part, as several ones."""
        if e.is_Mul and any(self.size(a) is None for a in e.args):
            # Factor by factor: a product of small values has few digits, and the factor in real_t can be large.
            return e.func(*(self.split(a.base)**a.exp if self.size(a) and a.is_Pow else self.split(a) for a in e.args))
        inside, outside, size = [], [], 0 if e.is_Add else 1
        for a in e.args:
            its = self.size(a) or MOST_TERMS + 1
            both = size + its if e.is_Add else size * its
            if both <= MOST_TERMS:
                inside.append(a)
                size = both
            else:
                outside.append(a)
        return e.func(self.split(e.func(*inside)), *map(self.split, outside))

    # -- one part
    def read(self, access):
        """The value; for signed numbers as the one at this point and the change to a neighbour, which is exact."""
        storage = storage_of(self.properties.get(access.field.name, ()))
        name = storage.name if storage else "real"

        def value(a):
            return self.name("v", self.call(f"value_{name}", a), self.kind.computed)

        here = center(access)
        if self.kind.is_unsigned or access == here:
            return value(access)
        return value(here) + self.name("v", self.call(f"change_{name}", access, here), self.kind.computed)

    def part(self, e):
        """The name of the real_t that a polynomial of the fields gives."""
        accesses = sorted(e.atoms(ps.Field.Access), key=lambda a: (a.field.name, a.index[0], *map(int, a.offsets)))
        reads = {a: self.read(a) for a in accesses}
        fields = set().union(*(r.free_symbols for r in reads.values()))
        numbers = {x: sp.Dummy(real=True) for x in e.atoms(sp.Float)}        # so that 2*0.1 and 3*0.1 stay whole
        back = {name: x for x, name in numbers.items()}
        terms = defaultdict(dict)                    # constants -> {product of values: number}
        for term in sp.Add.make_args(sp.expand(e.xreplace({**reads, **numbers}))):
            constants, product = term.as_independent(*fields, as_Add=False)
            number, constants = constants.as_coeff_Mul(rational=True)
            terms[constants][product] = number
        found = []                                   # (c, [(n, M)])
        for constants, of in sorted(terms.items(), key=lambda item: sp.default_sort_key(item[0].xreplace(back))):
            if of := {product: n for product, n in of.items() if n}:
                units = {n: common_unit(of.values()) for n in of.values()}
                if not self.kind.is_unsigned and max(abs(n / unit) for n, unit in units.items()) > LARGEST_NUMBER:
                    units = {n: abs(n) for n in units}
                for unit in sorted(set(units.values())):
                    found.append((unit * constants.xreplace(back),
                                  [(n / unit, product) for product, n in of.items() if units[n] == unit]))
        if not found:
            return sp.Integer(0)
        bound = sp.Add(*(sum(abs(n) for n, _ in of) * sp.Abs(c, evaluate=False) for c, of in found))
        exponent = self.name("e", self.call("exponent", bound), "int")
        total = []
        for c, of in found:
            mantissa = self.name("m", self.call("mantissa", c, exponent),
                                 self.kind.stored if self.kind.is_integer else self.kind.computed)
            self.terms += len(of)
            total += [n * self.call("scaled", mantissa, self.product(product)) for n, product in of]
        return self.name("p", self.call("result", sp.Add(*sorted(total, key=sp.default_sort_key)), exponent), "real_t")

    def product(self, product):
        """M, from products of two values. Terms that begin alike share them."""
        factors = [b for b, n in sorted(product.as_powers_dict().items(), key=lambda p: sp.default_sort_key(p[0]))
                   for _ in range(int(n)) if b != 1]
        if not factors:
            return sp.Symbol(f"ONE_{self.kind.name}", real=True)
        return reduce(lambda a, b: self.name("v", self.call("times", a, b), self.kind.computed), factors)


def common_unit(numbers):
    """The largest number of which all are whole multiples."""
    whole = math.lcm(*(int(n.q) for n in numbers))
    return sp.Rational(math.gcd(*(int(n * whole) for n in numbers)), whole)


def split(spec):
    """(the assignments of the kernel with names for its parts, the Parts)"""
    parts = Parts(KINDS[spec.arithmetic], spec.properties)
    stored = [storage_of(spec.properties.get(f, ())) for f in spec.reads]
    if parts.kind.is_integer and not any(s and s.is_integer for s in stored):
        raise ParseError(f"DDT<{spec.arithmetic}>({spec.field}) reads no field that is stored as integers. Only their "
                         f"range is known, so declare NDFIELD_t<{spec.arithmetic}> {spec.field}, for example")
    if parts.kind.is_unsigned:
        for f, s in zip(spec.reads, stored):
            if s and s.is_integer and not s.is_unsigned:
                raise ParseError(f"DDT<{spec.arithmetic}>({spec.field}) reads {f}, which can be negative because it is "
                                 f"stored as {s.name}. Store it as u{s.name}, or compute in {spec.arithmetic[1:]}")
    main, inner = ([ps.Assignment(a.lhs, parts.split(a.rhs)) for a in some]
                   for some in (spec.assignments.main_assignments, spec.assignments.subexpressions))
    return ps.AssignmentCollection(main, inner), parts


# ---- the functions in OpenCL C

INTEGERS = """\
// ---- {k}: the integer q stands for q / 2^{one}

#define ONE_{k} (({t})1 << {one})
#define HALF_{k} (({u})1 << {last})        // of what is cut off, as all bits after the point
static inline {t} times_{k}({t} a, {t} b)
{{
    const {u} low = ({u})(1u*({u})a*({u})b), whole = ({u})((({u})mul_hi(a, b) << {up}) + (low >> {one}));
    return ({t})(whole + (({u})(low << {up}) > HALF_{k} - (whole & 1)));
}}
// sum*2^e fits if sum is the one of the sizes of all factors
static inline int exponent_{k}(real_t sum) {{ return {bits} - 2 - ilogb(fmax(sum, (real_t)1e-30)); }}
static inline {s} mantissa_{k}(real_t c, int e) {{ return convert_{s}_sat_rte(ldexp(c, e)); }}
{scaled}
static inline real_t result_{k}({t} sum, int e) {{ return ldexp(convert_real(({s})sum), {up} - e); }}
"""
SCALED = """\
// m*a, only the first {bits} bits of it
static inline {t} scaled_{k}({t} m, {t} a)
{{
    const {t} whole = mul_hi(m, a);
    return whole + (({u})(1u*({u})m*({u})a) > HALF_{k} - (({u})whole & 1));
}}"""
SCALED_UNSIGNED = """\
// m*a, only the first {bits} bits of it. Below 0 it wraps around, and result_{k} reads the sum as a signed number
static inline {t} scaled_{k}({s} m, {t} a)
{{
    const {t} size = abs(m), whole = mul_hi(size, a);
    const {t} product = whole + (({u})(1u*size*a) > HALF_{k} - (whole & 1));
    return m < 0 ? -product : product;
}}"""
FLOATS = """\
// ---- {k}

#define ONE_{k} (({t})1)
static inline {t} times_{k}({t} a, {t} b) {{ return a*b; }}
static inline int exponent_{k}(real_t sum) {{ return -1 - ilogb(fmax(sum, (real_t)1e-30)); }}
static inline {t} mantissa_{k}(real_t c, int e) {{ return {into}(ldexp(c, e)); }}
static inline {t} scaled_{k}({t} m, {t} a) {{ return m*a; }}
static inline real_t result_{k}({t} sum, int e) {{ return ldexp((real_t){out}(sum), -e); }}
"""
# NVIDIA does not list the extension, but has it, without convert_half. Its compiler fails if a cast converts between
# half and double, so these two functions do it.
HALF = """\
// If the device cannot compute in half, this does not compile. A field can be stored as f16 on every device.
#pragma OPENCL EXTENSION cl_khr_fp16 : enable
static inline half half_from(float x) { half h; vstore_half(x, 0, &h); return h; }
static inline float from_half(half h) { return vload_half(0, &h); }
"""


def shifted(q, by, c_type):
    """q * 2^by, rounded."""
    if by == 0:
        return q
    return f"((u{c_type}){q} << {by})" if by > 0 else f"cut_{c_type}({q}, {-by})"


CUT = """\
static inline {t} cut_{t}({t} q, int bits)
{{
    const {t} whole = q >> bits;
    return whole + (q - (whole << bits) > (({t})1 << (bits - 1)) - (whole & 1));
}}
"""


def into(kind):
    return "half_from" if kind.name == "f16" else f"({kind.computed})"


def reads(kind, storage):
    """value_i16_i32(q) and change_i16_i32(q, p): a field that is stored as i16, for a kernel in i32."""
    name, stored = (storage.name, storage.stored) if storage else ("real", "real_t")
    start = f"static inline {kind.computed}"
    if kind.is_integer:
        wide = "long" if max(kind.bits, storage.bits) > 32 else "int"
        by = kind.one - storage.one
        one = f" + ONE_{kind.name}" if storage.is_unsigned else ""
        value, change = (f"({kind.computed})({shifted(f'({wide}){q}', by, wide)}{more})"
                         for q, more in (("q", one), ("sub_sat(q, p)", "")))
    else:
        wide = "double" if kind.bits == 64 else "float"
        if storage and storage.is_integer:
            unsigned = f"(as_u{stored}(q) ^ ((u{stored})1 << {storage.bits - 1}))"
            bits = f"(u{stored}){unsigned}" if storage.is_unsigned else "q"
            value, change = (f"convert_{wide}({q})*({wide}){2.0**-storage.one!r}" for q in (bits, "sub_sat(q, p)"))
        else:                                        # the difference in double if one of the two is double
            value, p = ("float_of(q)", "float_of(p)") if name == "f16" else ("q", "p")
            change = f"convert_double({value}) - convert_double({p})" if kind.bits == 64 else f"{value} - {p}"
        value, change = (f"{into(kind)}({x})" for x in (value, change))
    return (f"{start} value_{name}_{kind.name}({stored} q) {{ return {value}; }}\n"
            f"{start} change_{name}_{kind.name}({stored} q, {stored} p) {{ return {change}; }}\n")


def functions(kind, storages):
    """What the kernels of this kind call. storages: those of the fields that they read; None for real_t."""
    words = {"k": kind.name, "t": kind.computed, "s": kind.stored, "u": f"u{kind.stored}", "bits": kind.bits,
             "last": kind.bits - 1}
    if kind.is_integer:
        words |= {"one": kind.one, "up": kind.bits - kind.one}
        text = INTEGERS.format(scaled=(SCALED_UNSIGNED if kind.is_unsigned else SCALED).format(**words), **words)
        storages = [s for s in storages if s and s.is_integer]
        cut = {"long" if s.bits > 32 else "int" for s in storages if s.one > kind.one}
        text += "".join(CUT.format(t=t) for t in sorted(cut))
    else:
        is_half = kind.name == "f16"
        text = HALF * is_half + FLOATS.format(into=into(kind), out="from_half" * is_half, **words)
    return text + "".join(reads(kind, s) for s in sorted(set(storages), key=lambda s: s.name if s else ""))
