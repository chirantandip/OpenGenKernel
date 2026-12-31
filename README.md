# OpenGenKernel
OpenCL C++ Finite-Difference PDE Kernel Generator (made with AI)

![Six simulations: precipitation, dendrite, Turing pattern, vortices, heat flux, two-phase flow](doc/show.gif)

Six of the files in `examples/`. Top: `acaniso.code`, `kobayashi.code` and `turing.code`.
Bottom: `flow.code`, `heat.code` and `twophase.code`. Each picture has its own time scale.
The dendrite is a larger run of `kobayashi.code`: one eighth of it was computed with 672^3 cells
and reflecting boundaries, and mirrored to 1344^3.

Write a partial differential equation in Einstein notation in a plain `.code`
file, and run it on a GPU or CPU. [pystencils](https://pypi.org/project/pystencils/)
turns the equations into OpenCL kernels, and one C++ program runs any `.code` file.

```
mu[i]     = 2 * WellHeight * c[i] * (1 - c[i]) * (1 - 2*c[i]) - Kappa[i,j] * LAPLACIAN(c[j]);
DDT(c[i]) = DIV(Mobility[i,j] * GRAD(mu[j]));
```

`examples/` has complete files:

| File | Content |
|---|---|
| `ch.code` | Cahn-Hilliard, a mixture of several components that separates |
| `chaniso.code` | the same with a different surface energy and anisotropy for each interface, and with reactions between the components |
| `ac.code` | Allen-Cahn, several phases of which one takes over |
| `acaniso.code` | Allen-Cahn in 3D, precipitates of six phases with different anisotropies that use up the solutes |
| `kobayashi.code` | Kobayashi's model of a dendrite with 4-fold symmetry, in 3D |
| `alloy.code` | dendrite of a dilute binary alloy at a fixed temperature: grand potential model with an obstacle potential |
| `flow.code` | Navier-Stokes, vortices that merge and decay |
| `heat.code` | heat conduction through an alloy that separates |
| `convection.code` | Rayleigh-Benard convection, heat carried by a flow |
| `turing.code` | reaction and diffusion of two substances that make a pattern of spots |
| `twophase.code` | two liquids that separate and flow |

Each has a folder of the same name, such as `examples/ch/`, with the C++ program generated from it.

| Document | Content |
|---|---|
| [doc/idea.md](doc/idea.md) | what the project is for, and how equations become a run |
| [doc/language.md](doc/language.md) | everything a `.code` file can contain |
| [doc/benchmark.md](doc/benchmark.md) | run time of the optimized kernels, and accuracy of euler, rk2 and rk4 in float and double |

## What it needs

- Linux, a C++20 compiler and CMake 3.22 or newer
- OpenCL with its C++ header, zlib and liblzma. On Ubuntu or Debian:

  ```
  sudo apt install g++ cmake opencl-headers opencl-clhpp-headers ocl-icd-opencl-dev zlib1g-dev liblzma-dev
  ```
- an OpenCL driver for your GPU or CPU. `pocl-opencl-icd` works on most CPUs.
- Python 3.12 or newer with pystencils, best in an environment of its own:

  ```
  python3 -m venv ~/opengenkernel-python
  source ~/opengenkernel-python/bin/activate
  pip install -r requirements.txt
  ```

lz4 is used if it is installed (`liblz4-dev`), and downloaded otherwise.

## Build and run

With the Python environment activated, in this folder:

```
cmake --preset float
cmake --build --preset float
../output/main examples/ch.code
```

The preset `double` computes in double precision. The first command is needed
only once, and it remembers the Python it found.

Everything that is built or computed goes to `../output`, next to this folder:

| Folder | Content |
|---|---|
| `../output/ch/data` | the saved fields, as `.vti` files for ParaView, or as `.png` pictures |
| `../output/ch/cache` | the kernels, and a C++ program for this solver only |

## Changing more than the equations

The program in the cache folder is yours to edit. It has the constants, fields
and kernel launches of this solver written out. In the cache folder:

```
cmake -B build
cmake --build build
```

This makes the program `main` in that folder. Start it from this folder, because
the paths in a `.code` file are relative to where a program starts:
`../output/ch/cache/main`. Edited files are never overwritten.
