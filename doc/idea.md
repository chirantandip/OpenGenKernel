# The idea

A finite-difference solver for a partial differential equation is mostly the
same program every time: fields on a grid, halos, a time loop, files. What
differs is a few lines of mathematics. Yet those lines are the ones that get
written by hand as long kernels full of neighbour indices, where a wrong sign
is hard to see.

OpenGenKernel lets you write only the mathematics, in the notation used on
paper, and generates the kernels from it:

```
mu[i]     = 2 * WellHeight * c[i] * (1 - c[i]) * (1 - 2*c[i]) - Kappa[i,j] * LAPLACIAN(c[j]);
DDT(c[i]) = DIV(Mobility[i,j] * GRAD(mu[j]));
```

The number of components appears nowhere in these lines. The same two
equations serve 2 components or 10.

## Three principles

**1. One file describes a run.** A `.code` file has the equations, the values
of the constants and the settings: mesh, time loop, initial condition, device
and paths. The program `main` runs any such file, so a new equation needs no
new C++. [language.md](language.md) describes the file.

**2. The equations say what, not how.** There are no loops, neighbour indices
or memory layouts in a `.code` file, and the order of the equations does not
matter. The generator derives all of that.

**3. The generated code belongs to you.** Every language like this one ends
somewhere, and a real problem often needs one thing more: a source term that
depends on time, a special wall, an extra output. So the generator also writes
a small C++ program for your solver only, in which its constants, fields and
kernel launches are spelled out. You continue from there in ordinary C++. This
is the reason for generating a program at all, and not only kernels.

## The gap it fills

Generating solvers from equations is not new, and each part of this idea exists
in good tools:

- [Devito](https://www.devitoproject.org/) and
  [pystencils](https://pypi.org/project/pystencils/) turn symbolic equations
  into fast finite-difference code. The equations are written in a Python
  program, and sums over components are written out there.
- [OpenSBLI](https://github.com/opensbli/opensbli) expands equations in Einstein
  notation, for compressible flow, and generates code for the OPS library.
- [UFL](https://docs.fenicsproject.org/ufl/main/), the language of FEniCS and
  Firedrake, has index notation for finite elements.

OpenGenKernel brings these parts together for finite differences, in a small
form:

- **Index notation for coupled fields.** `Kappa[i,j] * LAPLACIAN(c[j])` sums over
  components and applies a derivative in one expression, for any PDE that fits
  the language.
- **A text file instead of a program.** Equations, constants and settings are in
  one file, and changing any of them needs no Python or C++.
- **A result to continue from.** What comes out is a short C++ and OpenCL program
  for one solver, made to be read and edited.

Larger tools optimise across time steps, and run on many devices. OpenGenKernel
optimises within one evaluation of the equations: it shares work between
components and terms, and fuses kernels (`KERNEL_OPTIMIZE` in
[language.md](language.md)). Whether an expression gets a temporary field is your choice.

## From equations to a run

```
 file.code
    |
    |-- equations --> pyOGK (Python, pystencils) --> cache folder
    |                                                  kernel.cl            the kernels
    |                                                  main.hpp/.tpp/.cpp   a program to edit
    |                                                       |
    |-- constants --------------------------------------+   |
    |-- settings ---------------------------------+     |   |
                                                  v     v   v
                                                  main (C++, OpenCL) --> data folder
```

1. `main` splits the file into equations, constants and settings.
2. If the cache folder does not fit the equations, `main` starts `pyOGK`. It
   parses the equations, writes out the sums over indices, replaces derivatives
   by finite differences, simplifies the result (`pyOGK/optimize.py`), and prints
   it as OpenCL.
3. OpenCL compiles the kernels for the device, with the constants as numbers in
   the source.
4. `main` runs the time loop.

Python is needed only in step 2. The kernels are generated again only if the
equations, a `KERNEL_` setting such as the order of the finite differences, a size
such as the number of components, or the pattern of the constants (which entries are
0, 1 or equal) changes.
Another value, mesh, time step or device uses the same `kernel.cl`.

## Design

**Few kernels, plain fields.** Each stored field and each time derivative gets
one kernel, or shares one with others that read the same fields. A field is one buffer with a halo around the grid. The components
of a point are next to each other, or each component is apart (`HPC_FIELD_LAYOUT`). The halo is filled before a kernel reads
neighbours, so the kernels know nothing about boundary conditions.

**Parts that can be exchanged.** Each kind of choice has one type in C++, and
its options are listed by name in a table:

| Choice | Type | Options now |
|---|---|---|
| time integration | `integrator_t` | `euler`, `rk2`, `rk4` |
| boundary condition | `boundary_t` | `periodic`, `reflection` |
| initial condition | `initfield_t` | `noise`, `sphere`, `nuclei`, or a saved field |
| output | `data_format_t` | `vti`, `png` |
| compression | `compressor_t` | `gzip`, `lz4`, `lzma` |
| device | `device_t` | `gpu`, `cpu`, `any` |

A new option is one function and one line in its table. From then on a `.code`
file can use its name.

**A backend made of parts.** What computes is chosen when the project is compiled; the
`HPC_` settings of a `.code` file adjust it.
`inc/hpcbackend.hpp` puts three parts together:

```cpp
using backend_t = hpcbackend_t<opencl_memory_t, opencl_compiler_t, opencl_launcher_t>;
```

Each part has its own header, which begins with a concept: what a memory, a compiler
or a launcher must offer. A new part, for example memory shared by host and device, or
a launcher that starts a kernel in blocks, is one class and a change of this line. It
can wrap an existing part.

**One number type.** The host, the device memory and the kernels all use
`real_t`: `float` by default, or `double` with the other CMake preset.
A field can also be stored in another number kind (`NDFIELD_t<i32>`). That is only another
encoding of its values: `pyOGK/storage.py` puts two functions into the expressions that
decode it, and the prelude of the kernels defines them. A `DDT<i32>` kernel computes the
sums and products of fields in a kind: `pyOGK/arithmetic.py` writes each of them as a sum
of terms with small functions, and gives back a `real_t`. So nothing after it changes.

**Use what exists.** pystencils and sympy do the symbolic work and the common
subexpressions, OpenCL compiles for the device, and ParaView reads the output.
The project itself stays small enough to read.

| Folder | Content |
|---|---|
| `pyOGK/` | the generator, a Python module |
| `inc/`, `src/` | the C++ library, namespace `ogk`, and `main.cpp` |
| `examples/` | complete `.code` files |

## Limits

These follow from the simple design:

- a uniform, rectangular grid in 1D, 2D or 3D
- explicit time integration, so the largest stable time step shrinks with the
  spacing: like its square for diffusion, and like its fourth power for
  Cahn-Hilliard
- one device
- no implicit solves, so no equation without a time derivative that has to be
  solved for its field, such as the pressure in incompressible flow

In the language, the coordinates, the time and space-dependent constants are not
available yet. Deriving the equations from a free energy is planned; the keyword
`FUNCTIONAL` is reserved for it.
