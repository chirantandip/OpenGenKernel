"""main.hpp, main.tpp, main.cpp and CMakeLists.txt for one solver: the files in template/ with its constants, fields and launches."""
import pathlib
from string import Template

TEMPLATES = sorted((pathlib.Path(__file__).parent / "template").iterdir())


def lines(items, indent=4):
    return "\n".join(" " * indent + item for item in items)


def shape(program, low, name):
    return "".join(f"[{low.sizes[s]}]" for s in program.tensors.get(name, ()))


def members(program, low):
    for n in low.values:
        yield f"{'int   ' if n in program.size_names else 'real_t'} {n}{shape(program, low, n)};"


def reads(program, low):
    for n, value in low.values.items():
        if n in program.size_names:
            yield (f'read_size(assigned, "{n}", constants.{n}, {int(value)});'
                   "        // the kernels are made for this size")
        else:
            yield f'read_constant(assigned, "{n}", constants.{n});'


def rates(low):
    return {f"ddt_{e.target}" for e in low.ddts}


def role(program, low, field):
    if field in rates(low):
        return f"rate of {field.removeprefix('ddt_')}"
    if field in {e.target for e in low.ddts}:
        return "evolves" + (", components sum to 1" if "SUM_TO_ONE" in program.properties[field] else "")
    return "stored" if field in low.eqs else "given"


def make(program, low, field):
    sums, flips = "SUM_TO_ONE" in program.properties.get(field, ()), low.reflections().get(field)
    arguments = [f'"{field}"', str(low.components[field])]
    if sums or flips:
        arguments.append("true" if sums else "false")
    if flips:
        arguments.append("{" + ", ".join(f'"{axes}"' for axes in flips) + "}")
    return f"{field}(make_field({', '.join(arguments)}))"


def registrations(low):
    evolved = {e.target for e in low.ddts}
    for field in low.components:
        if field in evolved:
            yield f"evolves({field}, ddt_{field});"
        elif field in low.eqs:
            yield f"stores({field});"
        elif field not in rates(low):
            yield f"given({field});"


def launches(low, specs):
    """The same order as generic_solver_t::compute_rates."""
    written = {s.written for s in specs}
    for field in low.components:
        if field not in written:
            yield f"fill_halo({field});"
    for s in specs:
        yield f'launch("{s.name}", {s.written}, {{{", ".join("&" + r for r in s.reads)}}});'
        if s.written not in rates(low):
            yield f"fill_halo({s.written});"


def program_files(program, low, specs, halo, cache_path, package):
    """File name -> text."""
    width = max(map(len, low.components)) + 1
    parts = dict(
        solver=program.solver,
        cache_path=cache_path,
        package=package,
        halo=halo,
        constant_members=lines(members(program, low)),
        constant_reads=lines(reads(program, low)),
        constructor_indent=" " * len(f"inline {program.solver}_t::{program.solver}_t"),
        constant_values=",\n".join(f'        {{"{n}", to_tensor(constants.{n})}}' for n in low.values),
        field_members=lines(f"ndfield_t {f + ';':{width}}        // [{n}], {role(program, low, f)}"
                            for f, n in low.components.items()),
        field_makes=",\n".join("    " + make(program, low, f) for f in low.components),
        field_roles=lines(registrations(low)),
        launches=lines(launches(low, specs)))
    return {path.name: Template(path.read_text()).substitute(parts) for path in TEMPLATES}
