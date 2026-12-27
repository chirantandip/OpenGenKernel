"""The equations of a .code file -> kernel.cl, main.hpp, main.tpp, main.cpp and CMakeLists.txt as one text.

kernel.cl begins with a description, which src/generic_solver.cpp reads:

    //@ halo N
    //@ zero NAME...                 entries of constants that were left out because they are zero
    //@ field NAME COMPONENTS [PROPERTY]
    //@ evolve FIELD RATE
    //@ kernel NAME OUTPUT INPUT...  in execution order

Each file follows after a line `//@ file NAME`.
"""
import pystencils as ps

from .emit import kernel
from .lower import Lowering
from .parse import bind, parse_code
from .program import program_files


def description(program, low, specs):
    yield f"halo {halo(specs)}"
    yield " ".join(["zero", *low.entries(False)])
    for f, components in low.components.items():
        yield " ".join(["field", f, str(components), *program.properties.get(f, ())])
    for e in low.ddts:
        yield f"evolve {e.target} ddt_{e.target}"
    for s in specs:
        yield " ".join(["kernel", s.name, s.written, *s.reads])


def halo(specs):
    return max((s.radius for s in specs), default=0)


def kernel_source(program, low, specs):
    out = [f"//@ {line}" for line in description(program, low, specs)] + [""]
    cfg = ps.CreateKernelConfig(target=ps.Target.CPU, default_dtype="float64")
    for s in specs:
        k = ps.create_kernel(ps.simp.sympy_cse(s.assignments), cfg,
                             function_name=s.name, ghost_layers=s.radius)
        out.append(kernel(k.get_c_code(), s.name, s.written, s.reads, low.entries(True)))
    return "\n".join(out)


def generate(equations, cache_path, package):
    program = parse_code(equations)
    low = Lowering(program, *bind(program))
    specs = low.kernels()
    files = {"kernel.cl": kernel_source(program, low, specs),
             **program_files(program, low, specs, halo(specs), cache_path, package)}
    return "".join(f"//@ file {name}\n{text}" for name, text in files.items())
