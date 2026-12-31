"""Print a kernel as OpenCL C over stencil_t. Each kernel becomes two functions:

    void name_point(ans, c, ...)      one grid point; sees each field through a stencil_t
                                      (the prelude in src/compiler.cpp)
    __kernel void name(inv_dxyz, out, in...)
                                      anchors the stencil_ts at the work item's point;
                                      each field is a buffer and its frame

A kernel that computes only rates has a third one, which makes a step of explicit Euler with them:

    __kernel void name_step(inv_dxyz, dt, out, in...)
                                      out = value + dt * rate

A field with another storage has its C type in place of real_t, such as int_stencil_t, and the functions in storage.py.
A kernel of DDT<i32> also has names of other types, and the functions in arithmetic.py.

Reads are named after the neighbour: c3_1_0_0 = c.data[str_c.x + 3*COMPONENT] is component 3
at the x+1 neighbour. Component l of the result is ans[l], or ans_c[l] if there are several.
"""
from collections import Counter

import pystencils as ps
import sympy as sp
from sympy.printing.c import C99CodePrinter
from sympy.printing.precedence import PRECEDENCE

from .differences import IDX, IDX2
from .optimize import NONE
from .parse import AXES, ParseError
from .storage import KINDS, storage_of

# The names in the prelude and in the kernels below. A constant is a macro, so it would replace them.
OWN_NAMES = {"x", "y", "z", "w", "xyz", "data", "stride", "inv_dxyz", "real_t", "real3", "long3", "long4", "stencil_t",
             "this_point", "offset_of", "stencil_at", "COMPONENT", "at_interface", "convert_real", "float_of",
             *(f"{kind.stored}_stencil{end}" for kind in KINDS.values() for end in ("_t", "_at")),
             *(f"{name}_{kind}" for kind in KINDS for name in ("value", "change", "units", "plus", "ONE", "times",
                                                               "exponent", "mantissa", "scaled", "result"))}


class OpenCLPrinter(C99CodePrinter):
    def __init__(self, inlined=None):
        """inlined: symbol -> the text to print in its place"""
        super().__init__({"math_macros": {}, "allow_unknown_functions": True})        # storage.py, arithmetic.py
        self.inlined = inlined or {}

    def _print(self, expr, **kwargs):
        if isinstance(expr, sp.Expr) and expr.is_number and not expr.is_Number:
            expr = expr.evalf(17)        # sqrt(2) has no meaning in OpenCL, where 2 is an int
        return super()._print(expr, **kwargs)

    def _print_Symbol(self, symbol):
        return self.inlined.get(symbol) or super()._print_Symbol(symbol)

    def _print_rsqrt(self, root):
        return f"rsqrt({self._print(root.args[0])})"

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


def code(expr, inlined=None):
    return " ".join(OpenCLPrinter(inlined).doprint(expr).split())


def c_type(spec, field):
    storage = storage_of(spec.properties.get(field, ()))
    return storage.stored if storage else "real_t"


def stencil(spec, field):
    stored = c_type(spec, field)
    return "stencil" if stored == "real_t" else f"{stored}_stencil"


def position(access):
    """Where the value is in the data of its stencil_t: str_c.x + 3*COMPONENT"""
    strides = [sp.Symbol(f"str_{access.field.name}.{axis}") for axis in AXES]
    return sum((o * stride for o, stride in zip(access.offsets, strides)), access.index[0] * sp.Symbol("COMPONENT"))


LONGEST = 90        # characters of an expression that is printed where it is used


def used_once(body):
    """The names that only one term uses. They are printed there, if they are short."""
    uses = Counter()
    for _, e in body.definitions + body.results:
        for part in sp.preorder_traversal(e):
            if part.is_Pow:
                uses.update(part.free_symbols)        # a power prints its base more than once
            elif part.is_Symbol:
                uses[part] += 1
    return {name for name, _ in body.definitions if uses[name] == 1}


def printed(body):
    """The definitions and the results as text."""
    once, inlined, definitions = used_once(body) if body.strategy != NONE else (), {}, []
    for name, e in body.definitions:
        text = code(e, inlined)
        if name in once and len(text) <= LONGEST:
            inlined[name] = f"({text})"
        else:
            definitions.append((body.types.get(name, "real_t"), name.name, text))
    return definitions, [(a, code(e, inlined)) for a, e in body.results]


def declarations(body, definitions):
    """(type, name, value) of everything that a point function declares, in order."""
    used = set().union(*(e.atoms(ps.Field.Access, sp.Symbol) for _, e in body.definitions + body.results))
    reads = sorted((a for a in used if isinstance(a, ps.Field.Access)),
                   key=lambda a: (a.field.name, a.index[0], *a.offsets))
    for field in sorted({a.field.name for a in reads if any(a.offsets)}):
        yield "long3", f"str_{field}", f"{field}.stride"
    for symbols, power in (IDX, 1), (IDX2, 2):
        for symbol, axis in zip(symbols, AXES):
            if symbol in used:
                yield "real_t", symbol.name, "*".join([f"{body.spec.reads[0]}.inv_dxyz.{axis}"] * power)
    for a in reads:
        yield c_type(body.spec, a.field.name), code(a), f"{a.field.name}.data[{code(position(a))}]"
    yield from definitions


def require_distinct(names, constants):
    """names: the ones that a point function declares."""
    for name in names:
        if names.count(name) > 1:
            raise ParseError(f"two things in a kernel would have the name {name}; rename a field")
    if clash := sorted((OWN_NAMES | set(names)) & set(constants)):
        raise ParseError(f"the kernels use the name {clash[0]} themselves; rename that constant")


def advanced(values, rates, properties):
    """The components of a field after a step."""
    changes, storage = [f"dt_*{rate}" for rate in rates], storage_of(properties)
    if not storage:
        return [f"{value} + {change}" for value, change in zip(values, changes)]
    units = [f"units_{storage.name}({change})" for change in changes]
    if storage.is_integer and "SUM_TO_ONE" in properties:        # the last one takes what rounding would add to the sum
        units[-1] = f"-({' + '.join(units[:-1]) or 0})"
    return [f"plus_{storage.name}({value}, {change})" for value, change in zip(values, units)]


def entry(spec, answers, step):
    """The kernel, or the one that makes a step."""
    def value_of(f):
        return f.removeprefix("ddt_")

    args = (["const real3 inv_dxyz_"] + ["const real_t dt_"] * step
            + [a for f in spec.written for a in (f"__global {c_type(spec, value_of(f) if step else f)}* restrict {f}",
                                                 f"const long4 {f}_frame_")]
            + [a for f in spec.reads for a in (f"__global const {c_type(spec, f)}* restrict {f}",
                                               f"const long4 {f}_frame_")])
    calls = [*answers.values(),
             *(f"{stencil(spec, f)}_at({f}, {f}_frame_, this_point(), inv_dxyz_)" for f in spec.reads)]
    body = [f"real_t {ans}[{max(components) + 1}];" for ans, components in zip(answers.values(), spec.results.values())]
    body.append(f"{spec.name}_point(\n        " + ",\n        ".join(calls) + ");")
    for f, components in spec.results.items():
        body.append(f"const long to_{f} = offset_of({f}_frame_, this_point());")
        results = [f"{answers[f]}[{l}]" for l in components]
        if step:
            value = value_of(f)
            body.append(f"const long at_{value} = offset_of({value}_frame_, this_point());")
            results = advanced([f"{value}[at_{value} + {l}*COMPONENT]" for l in components], results,
                               spec.properties[value])
        body += [f"{f}[to_{f} + {l}*COMPONENT] = {result};" for l, result in zip(components, results)]
    return [f"__kernel void {spec.name}{'_step' * step}(", "    " + ",\n    ".join(args) + ")", "{",
            *("    " + line for line in body), "}", ""]


def at_interface(spec, field, components, axes, tolerance):
    """OpenCL source of the test that KERNEL_INTERFACE_SOLVE puts at the start of a kernel."""
    storage = storage_of(spec.properties[field])
    change = f"change_{storage.name}({{}}, value_[0])" if storage else "({} - value_[0])"
    changes = [change.format(f"value_[{sign}f_.stride.{axis}]") for axis in axes for sign in ("", "-")]
    return "\n".join([
        "// whether the field changes between this point and its nearest neighbors; the spacing does not count",
        f"static inline bool at_interface(const {stencil(spec, field)}_t f_)", "{",
        "    real_t sum_ = 0;",
        f"    for (int l_ = 0; l_ < {components}; ++l_) {{",
        f"        __global const {c_type(spec, field)}* value_ = f_.data + l_*COMPONENT;",
        "        sum_ += " + "\n              + ".join(f"{c}*{c}" for c in changes) + ";",
        "    }",
        f"    return sum_ > (real_t)({tolerance!r})*(real_t)({tolerance!r});", "}", ""])


def statements(body, answers, constants):
    """The lines that compute the answers."""
    definitions, results = printed(body)
    declared = list(declarations(body, definitions))
    require_distinct([*answers.values(), *body.spec.reads, *(name for _, name, _ in declared)], constants)
    return ([f"const {kind} {name} = {value};" for kind, name, value in declared]
            + [f"{answers[a.field.name]}[{a.index[0]}] = {text};" for a, text in results])


def kernel(body, constants, repeated, interface=None, bulk=None):
    """OpenCL source of one kernel. constants are the names it may use without declaring them.

    repeated: (name, operations, points) of the inlined names that are computed at several points.
    interface, bulk: a field, and the Body for the cells where it is constant.
    """
    spec = body.spec
    answers = {f: "ans" if len(spec.written) == 1 else f"ans_{f}" for f in spec.written}
    lines = statements(body, answers, constants)
    if bulk:
        lines = [f"if (!at_interface({interface})) {{        // {bulk.operations} operations, {len(bulk.loads)} loads",
                 *("    " + line for line in statements(bulk, answers, constants)), "    return;", "}", *lines]
    point_args = [*(f"real_t* {ans}" for ans in answers.values()),
                  *(f"const {stencil(spec, f)}_t {f}" for f in spec.reads)]
    return "\n".join([
        f"// {body.strategy}: {body.operations} operations, {len(body.loads)} loads, {len(body.results)} stores, "
        f"at most {body.live_values} live values"
        + (f"; {body.terms} terms in {spec.arithmetic}" if spec.arithmetic else ""),
        *(f"// {name} ({cost} operations) is computed at {points} points. A declared field that contains it is computed once."
          for name, cost, points in repeated),
        f"static inline void {spec.name}_point(", "    " + ",\n    ".join(point_args) + ")", "{",
        *("    " + line for line in lines), "}", "",
        *entry(spec, answers, step=False), *(entry(spec, answers, step=True) if spec.is_rate else [])])
