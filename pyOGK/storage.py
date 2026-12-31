"""The number kinds, and fields that are stored in one of them: NDFIELD_t<i32>, NDFIELD_t<f16>, ...

Such a field is only another encoding of its values. The expressions get two functions that decode it, and everything
else works with them as with any other function:

    value_i32(q)          the value of the stored q
    change_i32(q, p)      the value of q - p, for integers from an exact subtraction

They are in the prelude in src/compiler.cpp, with units_i32(x), a change x as it is added, and plus_i32(q, units).
"""
from dataclasses import dataclass

import pystencils as ps
import sympy as sp


@dataclass(frozen=True)
class Kind:
    name: str
    stored: str             # C type in memory; unsigned integers are stored as signed ones, see src/storage.cpp
    computed: str           # C type in a kernel
    bits: int
    one: int = None         # an integer q stands for q / 2^one; None: a floating-point number

    @property
    def is_integer(self):
        return self.one is not None

    @property
    def is_unsigned(self):
        return self.name.startswith("ui")


KINDS = {kind.name: kind for kind in (
    Kind("i16", "short", "short", 16, 14), Kind("ui16", "short", "ushort", 16, 15),
    Kind("i32", "int", "int", 32, 30), Kind("ui32", "int", "uint", 32, 31),
    Kind("i64", "long", "long", 64, 62), Kind("ui64", "long", "ulong", 64, 63),
    Kind("f16", "short", "half", 16), Kind("f32", "float", "float", 32), Kind("f64", "double", "double", 64))}


def storage_of(properties):
    """The Kind, or None for a field of real_t."""
    return next((KINDS[p] for p in properties if p in KINDS), None)


def decoded(assignments, properties):
    """The assignments with decoded reads. properties: field -> its properties.

    The value at a neighbour becomes the value at this point plus the change to the neighbour. The weights of a
    derivative add up to 0, so sympy removes the value at this point from it, and only exact changes are left.
    """
    def read(a, storage):
        value, change = (sp.Function(f"{name}_{storage.name}", real=True) for name in ("value", "change"))
        here = center(a)
        return value(here) + (change(a, here) if any(a.offsets) else 0)

    accesses = set().union(*(a.rhs.atoms(ps.Field.Access) for a in assignments.all_assignments))
    reads = {a: read(a, s) for a in accesses if (s := storage_of(properties.get(a.field.name, ())))}
    return assignments.new_with_substitutions(reads, substitute_on_lhs=False) if reads else assignments


def center(access):
    """The same component at this point."""
    return access.get_shifted(*(-o for o in access.offsets))
