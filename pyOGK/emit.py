"""Turn pystencils C kernels into OpenCL C kernels over stencil_t.

pystencils emits a function with its own loop nest over raw pointers. Here the
loop nest is dropped and each kernel becomes two functions:

    void name_point(ans, c, ...)      one grid point; sees each field through a
                                      stencil_t (the prelude in src/compiler.cpp)
    __kernel void name(inv_dxyz, out, in...)
                                      anchors the stencil_ts at the work item's point;
                                      each field is a buffer and its frame

Reads become named neighbour reads (c3_1_0_0 = c.data[str_c.x + 3] is component
3 at the x+1 neighbour) and writes become ans[l].
"""
import re

import sympy as sp

from .parse import ParseError

AXES = "xyz"
# The names in the prelude and in the kernels below. A constant is a macro, so it would replace them.
OWN_NAMES = {"x", "y", "z", "w", "xyz", "data", "stride", "inv_dxyz", "real_t", "real3", "long3", "long4", "stencil_t",
             "this_point", "offset_of", "stencil_at"}


def _split_top(s, sep=","):
    out, depth, cur = [], 0, ""
    for ch in s:
        depth += ch in "([" ; depth -= ch in ")]"
        if ch == sep and depth == 0:
            out.append(cur); cur = ""
        else:
            cur += ch
    return out + [cur]


def _block(src, start):
    """Text between the brace at/after `start` and its matching close."""
    i = src.index("{", start)
    depth = 0
    for j in range(i, len(src)):
        depth += (src[j] == "{") - (src[j] == "}")
        if depth == 0:
            return src[i + 1:j], j
    raise ValueError("unbalanced braces")


def _parse_index(field_name, text):
    """(dx, dy, dz, l) from a pystencils index expression."""
    text = re.sub(r"(\d+)LL", r"\1", text)
    ctr = sp.symbols("ctr_0:3")
    strides = sp.symbols(f"_stride_{field_name}_0:4")
    loc = {str(s): s for s in (*ctr, *strides)}
    e = sp.expand(sp.sympify(text, locals=loc))
    off = []
    for d in range(3):
        o = sp.simplify(e.coeff(strides[d]) - ctr[d])
        if not o.is_Integer:
            raise ValueError(f"non-constant offset in {text}")
        off.append(int(o))
    l = e.coeff(strides[3])
    rest = sp.expand(e - sum(e.coeff(s) * s for s in strides))
    if not l.is_Integer or rest != 0:
        raise ValueError(f"unexpected index expression {text}")
    return (*off, int(l))


def _accesses(body):
    """Yield (start, end, field, index_text) for every _data_X[...] in body."""
    for m in re.finditer(r"_data_(\w+)\[", body):
        depth, j = 1, m.end()
        while depth:
            depth += (body[j] == "[") - (body[j] == "]")
            j += 1
        yield m.start(), j, m[1], body[m.end():j - 1]


def _read_name(f, off):
    tag = lambda v: f"m{-v}" if v < 0 else str(v)
    dx, dy, dz, l = off
    return f"{f}{l}_{tag(dx)}_{tag(dy)}_{tag(dz)}"


def _read_expr(f, off):
    dx, dy, dz, l = off
    s = ""
    for v, a in zip((dx, dy, dz), AXES):
        if v:
            s += (" - " if v < 0 else " + ") + (f"{abs(v)}*" if abs(v) != 1 else "") + f"str_{f}.{a}"
    if l or not s:
        s += f" + {l}"
    s = "-" + s[3:] if s.startswith(" - ") else s[3:]
    return f"{f}.data[{s}]"


def point_body(c_src, func, constants):
    """Statements of pystencils function `func`, rewritten for one grid point."""
    m = re.search(rf"void\s+{func}\s*\((.*?)\)\s*\{{", c_src, re.S)
    params = [p.split()[-1] for p in _split_top(m[1])]
    body, _ = _block(c_src, m.end() - 1)

    # statements hoisted above the loops, then the innermost loop body
    pre = body[:body.index("for(")]
    for _ in range(3):
        body, _ = _block(body, body.index("for("))

    reads, pieces, last = {}, [], 0
    for s, e, f, idx in _accesses(body):
        off = _parse_index(f, idx)
        pieces.append(body[last:s])
        stmt_start = body.rfind(";", 0, s) + 1
        if body[stmt_start:s].strip() == "" and re.match(r"\s*=[^=]", body[e:]):
            if off[:3] != (0, 0, 0):
                raise ValueError(f"write to {f} at offset {off[:3]}")
            pieces.append(f"ans[{off[3]}]")
        else:
            reads.setdefault(f, set()).add(off)
            pieces.append(_read_name(f, off))
        last = e
    body = "".join(pieces) + body[last:]

    lines = [f"const long3 str_{f} = {f}.stride;" for f in sorted(reads)
             if any(off[:3] != (0, 0, 0) for off in reads[f])]
    for p in params:
        if m := re.fullmatch(r"idx(2?)_([0-2])", p):
            q = f"{min(reads)}.inv_dxyz.{AXES[int(m[2])]}"
            lines.append(f"const real_t {p} = {q}" + (f"*{q};" if m[1] else ";"))
        elif p not in constants and not p.startswith(("_data_", "_size_", "_stride_")):
            raise ValueError(f"unexpected kernel argument {p}")
    for f in sorted(reads):
        for off in sorted(reads[f], key=lambda o: (o[3], *o[:3])):
            lines.append(f"const real_t {_read_name(f, off)} = {_read_expr(f, off)};")
    for stmt in (pre + body).split(";"):
        if stmt := " ".join(stmt.split()):
            lines.append(re.sub(r"\bdouble\b", "real_t", stmt) + ";")
    return lines


def _require_distinct(names, constants):
    """names: the ones that a point function declares."""
    for n in names:
        if names.count(n) > 1:
            raise ParseError(f"two things in a kernel would have the name {n}; rename a field")
    if clash := sorted((OWN_NAMES | set(names)) & set(constants)):
        raise ParseError(f"the kernels use the name {clash[0]} themselves; rename that constant")


def kernel(c_src, name, written, reads, constants):
    """OpenCL source of one kernel. `constants` are the names it may use without declaring them."""
    body = point_body(c_src, name, constants)
    _require_distinct(["ans", *reads, *re.findall(r"^const \w+ (\w+) =", "\n".join(body), re.M)], constants)
    point_args = ["__global real_t* restrict ans"] + [f"const stencil_t {f}" for f in reads]
    args = (["const real3 inv_dxyz_", f"__global real_t* restrict {written}", f"const long4 {written}_frame_"]
            + [a for f in reads for a in (f"__global const real_t* restrict {f}", f"const long4 {f}_frame_")])
    calls = ([f"{written} + offset_of({written}_frame_, this_point())"]
             + [f"stencil_at({f}, {f}_frame_, this_point(), inv_dxyz_)" for f in reads])
    return "\n".join([
        f"static inline void {name}_point(", "    " + ",\n    ".join(point_args) + ")", "{",
        *("    " + ln for ln in body), "}", "",
        f"__kernel void {name}(", "    " + ",\n    ".join(args) + ")", "{",
        f"    {name}_point(", "        " + ",\n        ".join(calls) + ");", "}", ""])
