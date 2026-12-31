"""The program for one solver: the files in template/ with its constants, fields and launches."""
import pathlib
from string import Template

from .storage import storage_of

TEMPLATES = sorted((pathlib.Path(__file__).parent / "template").iterdir())


# ---- what a solver does, for the description in kernel.cl and as statements in main.tpp

def roles(low):
    """(role, field, ...) for each field; the rate of a field is named with it."""
    evolved = {e.target for e in low.ddts}
    for field in low.fields:
        if field in evolved:
            yield "evolves", field, f"ddt_{field}"
        else:
            yield "stores" if field in low.eqs else "given", field


def steps(low, specs):
    """What computing the rates takes, in execution order. A halo is filled as soon as its field has its values."""
    stored = [w for s in specs for w in s.written]
    for field in low.fields:
        if field not in stored:
            yield "fill_halo", field
    for n, s in enumerate(specs):
        yield "launch", s.name, ",".join(s.written), *s.reads
        for field in s.written:
            if field in low.fields and not any(field in later.written for later in specs[n + 1:]):
                yield "fill_halo", field


# ---- C++

def lines(items, indent=4):
    return "\n".join(" " * indent + item for item in items)


def member(low, name):
    shape = "".join(f"[{n}]" for n in low.values[name].shape)
    return f"{'int   ' if name in low.p.size_names else 'real_t'} {name}{shape};"


def read(low, name):
    if name in low.p.size_names:
        return (f'read_size(assigned, "{name}", constants.{name}, {int(low.values[name])});'
                "        // the kernels are made for this size")
    return f'read_constant(assigned, "{name}", constants.{name});'


def comments(low):
    """Field -> what it is."""
    text = {"evolves": "evolves", "stores": "stored", "given": "given"}
    for role, field, *rate in roles(low):
        properties = low.p.properties[field]
        yield field, (text[role] + (", components sum to 1" if "SUM_TO_ONE" in properties else "")
                      + (f", as {storage.name}" if (storage := storage_of(properties)) else ""))
        yield from ((r, f"rate of {field}") for r in rate)


def make(low, field):
    properties, flips = low.p.properties.get(field, ()), low.reflections().get(field, ())
    sums, storage = "SUM_TO_ONE" in properties, storage_of(properties)
    arguments = [f'"{field}"', str(low.components[field])]
    if sums or flips or storage:
        arguments.append("true" if sums else "false")
    if flips or storage:
        arguments.append("{" + ", ".join(f'"{axes}"' for axes in flips) + "}")
    if storage:
        arguments.append(f"storage_t::{storage.name}")
    return f"{field}(make_field({', '.join(arguments)}))"


def statement(step):
    match step:
        case "launch", kernel, outputs, *inputs:
            written, read = (", ".join("&" + f for f in fields) for fields in (outputs.split(","), inputs))
            return f'launch("{kernel}", {{{written}}}, {{{read}}});'
        case function, *fields:
            return f"{function}({', '.join(fields)});"


def program_files(low, specs, cache_path, package):
    """File name -> text."""
    solver, width, comment = low.p.solver, max(map(len, low.components)) + 1, dict(comments(low))
    parts = dict(
        solver=solver,
        cache_path=cache_path,
        package=package,
        constant_members=lines(member(low, n) for n in low.values),
        constant_reads=lines(read(low, n) for n in low.values),
        constructor_indent=" " * len(f"inline {solver}_t::{solver}_t"),
        constant_values=",\n".join(f'        {{"{n}", to_tensor(constants.{n})}}' for n in low.values),
        field_members=lines(f"ndfield_t {f + ';':{width}}        // [{n}], {comment[f]}"
                            for f, n in low.components.items()),
        field_makes=",\n".join("    " + make(low, f) for f in low.components),
        field_roles=lines(map(statement, roles(low))),
        launches=lines(map(statement, steps(low, specs))))
    return {path.name: Template(path.read_text()).substitute(parts) for path in TEMPLATES}
