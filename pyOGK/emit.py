"""Print a kernel as OpenCL C over stencil_t. Each kernel becomes two functions:

    void name_point(ans, c, ...)      one grid point; sees each field through a stencil_t
                                      (the prelude in src/compiler.cpp)
    __kernel void name(inv_dxyz, out, in...)
                                      anchors the stencil_ts at the work item's point;
                                      each field is a buffer and its frame

Reads are named after the neighbour: c3_1_0_0 = c.data[str_c.x + 3] is component 3 at
the x+1 neighbour. Component l of the result is ans[l].
"""
import pystencils as ps
import sympy as sp
from sympy.printing.c import C99CodePrinter
from sympy.printing.precedence import PRECEDENCE

from .differences import IDX, IDX2
from .parse import AXES, ParseError

# The names in the prelude and in the kernels below. A constant is a macro, so it would replace them.
OWN_NAMES = {"x", "y", "z", "w", "xyz", "data", "stride", "inv_dxyz", "real_t", "real3", "long3", "long4", "stencil_t",
             "this_point", "offset_of", "stencil_at"}


class OpenCLPrinter(C99CodePrinter):
    def __init__(self):
        super().__init__({"math_macros": {}})

    def _print(self, expr, **kwargs):
        if isinstance(expr, sp.Expr) and expr.is_number and not expr.is_Number:
            expr = expr.evalf(17)        # sqrt(2) has no meaning in OpenCL, where 2 is an int
        return super()._print(expr, **kwargs)

    def _print_Access(self, access):
        """The name of a neighbour read."""
        steps = [str(o).replace("-", "m") for o in access.offsets]
        return "_".join([f"{access.field.name}{access.index[0]}", *steps])

    def _print_Pow(self, power):
        """Whole and half powers as products, which are faster than pow."""
        base, exponent = power.as_base_exp()
        size = abs(exponent)
        if not (2 * size).is_Integer or size > 8:
            return f"pow((real_t)({self._print(base)}), (real_t)({self._print(exponent)}))"
        if size.is_Integer:
            text = repeated(self.parenthesize(base, PRECEDENCE["Func"]), int(size))
        else:
            text = repeated(f"sqrt({self._print(base)})", int(2 * size))
        return text if exponent > 0 else f"(1.0/{text})"


def repeated(factor, times):
    """The product of equal factors. The halves are equal too, so the compiler computes only one."""
    if times == 1:
        return factor
    half = repeated(factor, times // 2)
    return f"({half}*{half}*{factor})" if times % 2 else f"({half}*{half})"


def code(expr):
    return " ".join(OpenCLPrinter().doprint(expr).split())


def position(access):
    """Where the value is in the data of its stencil_t: str_c.x + 3"""
    strides = [sp.Symbol(f"str_{access.field.name}.{axis}") for axis in AXES]
    return sum((o * stride for o, stride in zip(access.offsets, strides)), sp.Integer(access.index[0]))


def declarations(spec, assignments):
    """(type, name, value) of everything that a point function declares, in order."""
    used = set().union(*(a.rhs.atoms(ps.Field.Access, sp.Symbol) for a in assignments.all_assignments))
    reads = sorted((a for a in used if isinstance(a, ps.Field.Access)),
                   key=lambda a: (a.field.name, a.index[0], *a.offsets))
    for field in sorted({a.field.name for a in reads if any(a.offsets)}):
        yield "long3", f"str_{field}", f"{field}.stride"
    for symbols, power in (IDX, 1), (IDX2, 2):
        for symbol, axis in zip(symbols, AXES):
            if symbol in used:
                yield "real_t", symbol.name, "*".join([f"{spec.reads[0]}.inv_dxyz.{axis}"] * power)
    for a in reads:
        yield "real_t", code(a), f"{a.field.name}.data[{code(position(a))}]"
    for a in assignments.subexpressions:
        yield "real_t", a.lhs.name, code(a.rhs)


def require_distinct(names, constants):
    """names: the ones that a point function declares."""
    for name in names:
        if names.count(name) > 1:
            raise ParseError(f"two things in a kernel would have the name {name}; rename a field")
    if clash := sorted((OWN_NAMES | set(names)) & set(constants)):
        raise ParseError(f"the kernels use the name {clash[0]} themselves; rename that constant")


def kernel(spec, constants):
    """OpenCL source of one kernel. constants are the names it may use without declaring them."""
    assignments = ps.simp.sympy_cse(spec.assignments)
    declared = list(declarations(spec, assignments))
    require_distinct(["ans", *spec.reads, *(name for _, name, _ in declared)], constants)
    body = [f"const {kind} {name} = {value};" for kind, name, value in declared]
    body += [f"ans[{a.lhs.index[0]}] = {code(a.rhs)};" for a in assignments.main_assignments]
    point_args = ["__global real_t* restrict ans"] + [f"const stencil_t {f}" for f in spec.reads]
    args = (["const real3 inv_dxyz_", f"__global real_t* restrict {spec.written}", f"const long4 {spec.written}_frame_"]
            + [a for f in spec.reads for a in (f"__global const real_t* restrict {f}", f"const long4 {f}_frame_")])
    calls = ([f"{spec.written} + offset_of({spec.written}_frame_, this_point())"]
             + [f"stencil_at({f}, {f}_frame_, this_point(), inv_dxyz_)" for f in spec.reads])
    return "\n".join([
        f"static inline void {spec.name}_point(", "    " + ",\n    ".join(point_args) + ")", "{",
        *("    " + line for line in body), "}", "",
        f"__kernel void {spec.name}(", "    " + ",\n    ".join(args) + ")", "{",
        f"    {spec.name}_point(", "        " + ",\n        ".join(calls) + ");", "}", ""])
