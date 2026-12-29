# Run time and accuracy

The first part shows what the optimization of the kernels gives on a large GPU. The second part
compares the integrators, and was measured on other devices before that optimization.

# Optimized kernels

Milliseconds per time step in float on an NVIDIA RTX 4070 Ti SUPER. The 2D examples have
1024 x 1024 cells here, `acaniso` 128^3 and `kobayashi` 192^3; all else is as in the files.

| Example | Integrator | Before | Before, with good work-groups | Now |
|---|---|---|---|---|
| `ch` | euler | 1.49 | 0.112 | 0.067 |
| `ac` | euler | 0.99 | 0.062 | 0.023 |
| `chaniso` | euler | 3.18 | 0.168 | 0.099 |
| `turing` | euler | 1.98 | 0.054 | 0.025 |
| `heat` | euler | 2.98 | 0.097 | 0.040 |
| `flow` | rk4 | 20.0 | 1.05 | 0.75 |
| `convection` | rk4 | 26.9 | 1.33 | 1.08 |
| `twophase` | rk2 | 16.0 | 0.76 | 0.54 |
| `acaniso`, 3D | euler | 1.52 | 1.47 | 0.77 |
| `kobayashi`, 3D | euler | 0.97 | 0.96 | 0.32 |

- **Work-groups.** Before, the driver chose their size, and on 2D meshes it chose badly. This
  is most of the gain in 2D. The third column has the old kernels with a group size set by hand,
  64 x 1 in 2D and 32 x 4 in 3D.
- **Kernels.** The rest comes from fewer operations, fused kernels and the fused Euler step.
  `flow` and `heat` also no longer compute a field that was only to look at.
- **Small meshes.** With 128 x 128 cells, the time is spent on starting the kernels, and the
  options in `KERNEL_OPTIMIZE` and `HPC_` change it by about 1 %.

## What the options gave

All of these are for this device only.

| Option | Result |
|---|---|
| `KERNEL_OPTIMIZE = least_registers` | about 4 % faster than `auto` for `acaniso` at order 4, where the driver spilled registers; else equal or slower, up to 2.1 times |
| `least_operations`, `least_memory` | the same as `auto` within 2 %: in these examples they fuse the same kernels |
| `HPC_FIELD_LAYOUT = apart` | 6 % faster for `flow` with 256 x 256 cells, 10 % slower for `acaniso`, else about equal |
| `HPC_WORKGROUP_SIZE = {1, 8, 32}` | about 6 % faster than `auto` for `kobayashi` with 256^3 cells |
| `HPC_MATH = strict` | up to 12 % slower |
| `HPC_MAX_REGISTERS = 64` | 2.3 times slower for `acaniso`, else about equal |
| temporary fields for the fluxes in `chaniso` | about 10 times slower with 1024 x 1024 cells: 28 more values per cell go through the memory |

## Full equations only at the interfaces

`KERNEL_INTERFACE_SOLVE = phi, 1e-6` (`c` for `chaniso`), milliseconds per step on the same GPU:

| Example | Without | With | Faster by |
|---|---|---|---|
| `kobayashi`, 192^3 | 0.30 | 0.26 | 1.15 |
| `kobayashi`, 256^3, as in the file | 0.67 | 0.58 | 1.16 |
| `kobayashi`, 192^3, order 4 | 0.96 | 0.55 | 1.75 |
| `ac`, `chaniso` | 0.023, 0.106 | 0.023, 0.107 | 1.0 |
| `acaniso`, 128^3 | 0.81 | 0.89 | 0.91 |
| `acaniso`, 128^3, order 4 | 5.12 | 5.32 | 0.96 |

In `kobayashi`, 99 % of the cells are away from the interface. The gain at order 2 is still small, because the
memory traffic takes most of the time: with no interface at all it would be about 1.2. In `acaniso`, the
interfaces of 60 precipitates, with their tails down to 1e-6, fill 98 % of the mesh. The two `acaniso`
rows thus show the cost of the test itself.

Largest difference to the normal run at the end of the full examples, in float. The row "rounding" is a
run with `KERNEL_OPTIMIZE = none` instead:

| Tolerance | `kobayashi`: `phi` | `T` | position of the tip, in cells | `acaniso`: `phi` | `u` |
|---|---|---|---|---|---|
| rounding | 1.5e-4 | 2.6e-5 | 106.4701 | 7.9e-4 | 9.2e-6 |
| 1e-3 | 3.4e-3 | 1.2e-3 | 106.4643 | 4.2e-3 | 1.9e-4 |
| 1e-4 | 6.0e-4 | 1.4e-4 | 106.4708 | 1.1e-3 | 7.2e-6 |
| 1e-6 | 1.6e-4 | 2.6e-5 | 106.4701 | 7.9e-4 | 2.3e-6 |

The normal run has the tip at 106.4701. Speed of a front in one dimension, in double, against the normal run:

| Tolerance | `phi * (1 - phi)` | `phi * (1 - phi) * (phi - 0.25)` |
|---|---|---|
| 1e-3 | -11.4 % | -0.08 % |
| 1e-4 | -6.6 % | -0.003 % |
| 1e-6 | -2.8 % | below 0.001 % |
| 1e-8 | -1.4 % | below 0.001 % |

The first is a front into an unstable state. Its slowdown is close to pi^2 / ln(tolerance)^2 of the speed 2,
the result of [Brunet and Derrida](https://doi.org/10.1103/PhysRevE.56.2597) for a cutoff. Do not use the setting for such fronts.

## How the kernels were compared

The rates of the old and the new kernels were compared for all examples in double. The largest
difference was 4e-14 of the largest rate. Times are medians of 5 runs of 30 steps; the first
two columns and the last one are from different sessions.

# Integrators

`examples/ch.code` (Cahn-Hilliard, 4 components) on a grid of 256 x 256 cells,
with each integrator, in float and in double. Everything else is as in the file:
time step 0.01, 20000 steps, so the end is at time 200.

## Run time on a CPU

Milliseconds per time step:

| | euler | rk2 | rk4 |
|---|---|---|---|
| float | 0.99 | 3.3 | 6.4 |
| double | 1.03 | 3.4 | 6.4 |

## Run time on an integrated GPU

Milliseconds per time step:

| | euler | rk2 | rk4 |
|---|---|---|---|
| float | 0.14 | 0.46 | 0.82 |
| double | 0.44 | 1.34 | 2.56 |

## Accuracy

Largest error of `c` at time 200, over all grid points and components:

| | euler | rk2 | rk4 |
|---|---|---|---|
| float | 2.2e-2 | 1.5e-2 | 1.6e-2 |
| double | 1.3e-2 | 3.7e-4 | 1.4e-6 |

Root mean square of the same error:

| | euler | rk2 | rk4 |
|---|---|---|---|
| float | 3.7e-4 | 2.4e-4 | 2.6e-4 |
| double | 2.5e-4 | 6.4e-6 | 2.8e-8 |

`c` itself is between about 0 and 1. The CPU and the GPU gave exactly the same
values in all six cases, so these tables are for both.

## What this shows

- **In float, rk2 and rk4 gain little here.** Rounding limits the accuracy, so
  euler is almost as good, and 3 to 6 times faster.
- **rk2 and rk4 pay off in double.** On the GPU, rk2 in double takes 3 times as
  long as rk2 in float, and its largest error is 40 times smaller.
- **On this CPU, double costs almost nothing extra.**

This holds for this problem and this time step. A larger step raises the error of
the integrators.

## How it was measured

- **Devices:** a laptop CPU with 6 cores and 12 threads, with Intel's OpenCL
  driver, and the AMD GPU integrated in it, which shares its memory. Other
  devices and drivers give other times.
- **Run time:** only the time loop, without compiling, checking and saving.
  Median of 5 runs of 1000 steps. The GPU times varied by 4 % or less from
  the median, the CPU times by up to 23 %, so the small differences between
  float and double on the CPU mean nothing.
- **Error:** the difference to a run in double with rk4 and half the time step.
  Runs with rk4 and the time steps 0.02 and 0.01 show an error that falls about
  as expected for order 4, so the reference is much more accurate than every
  run in the table.
- **Not included:** the error of the grid. It is the same for all integrators.
