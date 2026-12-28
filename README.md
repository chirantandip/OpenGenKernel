# OpenGenKernel
OpenCL C++ Finite-Difference PDE Kernel Generator (made with AI)

![Six simulations of crystals with different surface energy anisotropies](doc/chaniso.gif)

The equations of `examples/chaniso.code` with other values of the constants. From left to right,
the surface energy is two-fold, cubic and hexagonal. Top: round seeds, where each color has its own
crystal orientation. Bottom: a mixture of four components that separates.

Write a partial differential equation in Einstein notation in a plain `.code`
file, and run it on a GPU or CPU. [pystencils](https://pypi.org/project/pystencils/)
turns the equations into OpenCL kernels, and one C++ program runs any `.code` file.

```
mu[i]     = 2 * WellHeight * c[i] * (1 - c[i]) * (1 - 2*c[i]) - Kappa[i,j] * LAPLACIAN(c[j]);
DDT(c[i]) = DIV(Mobility[i,j] * GRAD(mu[j]));
```

`examples/` has three complete files: `ch.code` (Cahn-Hilliard), `ac.code` (Allen-Cahn) and
`chaniso.code` (Cahn-Hilliard with a different surface energy anisotropy for each interface).
The folders `examples/ch/` and `examples/ac/` have the C++ programs generated from them.

| Document | Content |
|---|---|
| [doc/idea.md](doc/idea.md) | what the project is for, and how equations become a run |
| [doc/language.md](doc/language.md) | everything a `.code` file can contain |
| [doc/benchmark.md](doc/benchmark.md) | run time and accuracy of euler, rk2 and rk4, in float and double |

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
