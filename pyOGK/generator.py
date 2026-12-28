"""The equations of a .code file -> kernel.cl, main.hpp, main.tpp, main.cpp and CMakeLists.txt as one text.

kernel.cl begins with a description, which src/generic_solver.cpp reads:

    //@ option NAME VALUE             a KERNEL_ setting that the kernels were generated with
    //@ halo N                        the largest distance at which a kernel reads
    //@ axes xy                      the axes the kernels have derivatives along
    //@ zero NAME...                 entries of constants that were left out because they are zero
    //@ field NAME COMPONENTS [PROPERTY]
    //@ reflect FIELD AXES...        for each component, the axes along which a reflection changes its sign
    //@ evolve FIELD RATE
    //@ kernel NAME OUTPUT INPUT...  in execution order

Each file follows after a line `//@ file NAME`.
"""
import pystencils as ps

from .emit import kernel
from .lower import Lowering
from .options import read_options
from .parse import bind, parse_code
from .program import program_files


def description(program, low, specs, axes, settings):
    for name, value in settings.items():
        yield f"option {name} {value}"
    yield f"halo {halo(specs)}"
    yield f"axes {axes}"
    yield " ".join(["zero", *(n for n, x in low.constants().items() if x == 0)])
    for f, components in low.components.items():
        yield " ".join(["field", f, str(components), *program.properties.get(f, ())])
    for f, axes_of_components in low.reflections().items():
        yield " ".join(["reflect", f, *axes_of_components])
    for e in low.ddts:
        yield f"evolve {e.target} ddt_{e.target}"
    for s in specs:
        yield " ".join(["kernel", s.name, s.written, *s.reads])


def halo(specs):
    """It follows from the operators and their order: s.radius is the farthest point that the kernel s reads."""
    return max((s.radius for s in specs), default=0)


def kernel_source(program, low, specs, axes, settings):
    out = [f"//@ {line}" for line in description(program, low, specs, axes, settings)] + [""]
    cfg = ps.CreateKernelConfig(target=ps.Target.CPU, default_dtype="float64")
    for s in specs:
        k = ps.create_kernel(ps.simp.sympy_cse(s.assignments), cfg,
                             function_name=s.name, ghost_layers=s.radius)
        out.append(kernel(k.get_c_code(), s.name, s.written, s.reads, low.constants()))
    return "\n".join(out)


def generate(equations, axes, cache_path, package, settings):
    """axes are the ones with more than one cell, such as xy. settings are such as {"KERNEL_ORDER": "4"}."""
    options = read_options(settings)
    program = parse_code(equations)
    low = Lowering(program, *bind(program), axes, options["KERNEL_ORDER"])
    specs = low.kernels()
    files = {"kernel.cl": kernel_source(program, low, specs, axes, settings),
             **program_files(program, low, specs, halo(specs), cache_path, package)}
    return "".join(f"//@ file {name}\n{text}" for name, text in files.items())
