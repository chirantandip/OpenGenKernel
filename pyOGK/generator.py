"""The equations of a .code file -> kernel.cl, main.hpp, main.tpp, main.cpp and CMakeLists.txt.

kernel.cl begins with a description of the kernels; inc/generic_solver.hpp tells what it contains.
"""
from .arithmetic import functions
from .emit import at_interface, kernel
from .lower import Lowering
from .optimize import in_bulk, optimized, reads_neighbors
from .options import read_options, strategies
from .parse import ParseError, bind, parse_code
from .program import program_files, roles, steps
from .storage import KINDS, storage_of


def description(low, specs, axes, settings):
    yield from (("option", *setting) for setting in settings.items())
    yield "halo", max((s.radius for s in specs), default=0)
    yield "axes", axes
    yield "zero", *(entry for entry, is_zero in low.constants().items() if is_zero)
    yield from (("pattern", name, *entries) for name, entries in low.patterns().items())
    yield from (("field", f, n, *sorted(low.p.properties.get(f, ()))) for f, n in low.components.items())
    yield from (("reflect", f, *axes_of_components) for f, axes_of_components in low.reflections().items())
    yield from roles(low)
    yield from steps(low, specs)


def kernels(low, bodies, axes, interface):
    """OpenCL source of the kernels. interface: None, or the field and the tolerance of KERNEL_INTERFACE_SOLVE."""
    field, tolerance = interface or (None, None)
    branches = [reads_neighbors(b.spec, field) for b in bodies]
    if interface and not any(branches):
        raise ParseError(f"KERNEL_INTERFACE_SOLVE = {field}: " + (
            "no kernel reads it at neighbor points" if field in low.fields else
            f"it is not a stored field; there are {', '.join(low.fields)}"))
    for kind in KINDS:
        if fields := {f for b in bodies if b.spec.arithmetic == kind for f in b.spec.reads}:
            yield functions(KINDS[kind], {storage_of(low.p.properties.get(f, ())) for f in fields})
    if interface:
        yield at_interface(bodies[0].spec, field, low.components[field], axes, tolerance)
    for b, branch in zip(bodies, branches):
        yield kernel(b, low.constants(), low.repeated(b.spec), field, in_bulk(b, field) if branch else None)


def generate(equations, axes, cache_path, package, settings, constants):
    """File name -> text.

    axes      the ones with more than one cell, such as xy
    settings  the KERNEL_ settings as text, such as {"KERNEL_ORDER": "4"}
    constants as bind in parse.py takes them
    """
    options, of_field = read_options(settings)
    program = parse_code(equations)
    low = Lowering(program, *bind(program, constants), axes, options["KERNEL_ORDER"])
    specs = low.kernels()
    strategy = strategies(options["KERNEL_OPTIMIZE"], of_field, [s.field for s in specs])
    bodies = optimized(specs, strategy.get)
    specs = [b.spec for b in bodies]
    lines = ["//@ " + " ".join(map(str, words)) for words in description(low, specs, axes, settings)]
    return {"kernel.cl": "\n".join([*lines, "", *kernels(low, bodies, axes, options["KERNEL_INTERFACE_SOLVE"])]),
            **program_files(low, specs, cache_path, package)}
