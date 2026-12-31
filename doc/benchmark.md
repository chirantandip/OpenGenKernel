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

`chaniso` and `acaniso` got more terms later, such as a pair energy and reactions. They now need 0.102 and 0.77
milliseconds. All other numbers for these two on this page are from the earlier versions.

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

# Fields stored as integers

`NDFIELD_t<i32>` and `NDFIELD_t<ui32>` against `float`, on the same GPU. The kernels compute in `float` in all rows
but the last. Each number is the largest difference to a run in double, from the same initial values:

| Stored as | `ac`, 4000 steps | `ch` with rk2, 256 x 256, 20000 steps | `alloy`, 512 x 512, 40000 steps: `phi` | `U` | circle, dt = 2^-13 |
|---|---|---|---|---|---|
| `float` | 1.1e-6 | 1.5e-2 | 1.7e-3 | 2.0e-4 | 2.0e-3 |
| `i32` | 1.2e-8 | 7.0e-5 | 1.1e-5 | 2.0e-6 | 1.2e-5 |
| `ui32` | 5.6e-9 | | | | 6.8e-6 |
| `i32`, computed in `double` | 9.3e-9 | 5.4e-5 | 1.2e-5 | 2.0e-6 | 1.2e-5 |

- **Computing in `double` does not help.** The storage sets the error, because it rounds in every step.
- **The circle** is one phase in another, which shrinks from a radius of 100.07 to 98.85 cells in 10^6 small steps
  (`DDT(phi) = LAPLACIAN(phi) - 0.25 * phi * (1 - phi) * (1 - 2*phi)`). At the end, the radius is wrong by 1.9e-2 cells
  in `float` and by 1.7e-4 with `i32`. With the usual large step (dt = 0.1875), it is wrong by less than 1e-6 in
  both: there, `float` is enough.
- In `ac`, the largest difference in a single step is 64 units of 2^-30 in `float`, and 1.5 with `i32`.

Milliseconds per time step with 1024 x 1024 cells:

| Stored / computed | `ac`, euler | `alloy`, euler | `ch`, rk2 | `ch`, rk4 |
|---|---|---|---|---|
| `float` / `float` | 0.0224 | 0.071 | 0.404 | 0.897 |
| `i32` / `float` | 0.0252 | 0.082 | 0.429 | 0.942 |
| `double` / `double` | 0.181 | 0.470 | 1.42 | 2.98 |

So `i32` costs 5 to 16 % here. The times are medians of the intervals between the checks of one run. They varied by less
than 2 %.

## All number kinds

The nine kinds of `NDFIELD_t<...>` (rows) and `DDT<...>` (columns), in the `double` program. Each number is the
largest difference to `f64` / `f64`. A `ui` kind cannot read a field of an `i` kind, and an integer kind reads only
fields that are stored as integers. This is `ac` after 4000 steps:

| Stored \ computed | `i16` | `ui16` | `i32` | `ui32` | `i64` | `ui64` | `f16` | `f32` | `f64` |
|---|---|---|---|---|---|---|---|---|---|
| `i16` | 1.0e-3 |  | 6.1e-4 |  | 6.1e-4 |  | 1.1e-3 | 6.1e-4 | 6.1e-4 |
| `ui16` | 1.1e-3 | 9.8e-4 | 3.1e-4 | 3.1e-4 | 3.1e-4 | 3.1e-4 | 1.0e-3 | 3.1e-4 | 3.1e-4 |
| `i32` | 1.0e-3 |  | 1.6e-8 |  | 9.3e-9 |  | 9.7e-4 | 1.3e-8 | 9.3e-9 |
| `ui32` | 1.0e-3 | 9.9e-4 | 1.6e-8 | 1.5e-8 | 4.7e-9 | 4.7e-9 | 9.7e-4 | 6.5e-9 | 4.7e-9 |
| `i64` | 1.0e-3 |  | 1.6e-8 |  | 2.4e-15 |  | 9.7e-4 | 2.4e-15 | 2.4e-15 |
| `ui64` | 1.0e-3 | 9.9e-4 | 1.6e-8 | 1.5e-8 | 2.4e-15 | 2.4e-15 | 9.7e-4 | 2.4e-15 | 2.4e-15 |
| `f16` |  |  |  |  |  |  | 7.8e-3 | 7.8e-3 | 7.8e-3 |
| `f32` |  |  |  |  |  |  | 9.8e-4 | 1.1e-6 | 1.0e-6 |
| `f64` |  |  |  |  |  |  | 9.7e-4 | 1.7e-13 | 0 |

The circle from above, after 20000 large steps (dt = 0.1875):

| Stored \ computed | `i16` | `ui16` | `i32` | `ui32` | `i64` | `ui64` | `f16` | `f32` | `f64` |
|---|---|---|---|---|---|---|---|---|---|
| `i16` | 9.7e-1 |  | 4.4e-3 |  | 4.2e-3 |  | 3.7e-1 | 4.2e-3 | 4.2e-3 |
| `ui16` | 9.7e-1 | 8.9e-1 | 8.8e-4 | 8.8e-4 | 8.8e-4 | 8.8e-4 | 4.1e-1 | 8.8e-4 | 8.8e-4 |
| `i32` | 9.7e-1 |  | 1.2e-7 |  | 5.6e-9 |  | 4.1e-1 | 2.5e-8 | 5.6e-9 |
| `ui32` | 9.7e-1 | 8.9e-1 | 8.6e-8 | 9.3e-8 | 2.8e-9 | 2.8e-9 | 4.1e-1 | 3.0e-8 | 2.8e-9 |
| `i64` | 9.7e-1 |  | 1.5e-7 |  | 8.9e-16 |  | 4.1e-1 | 2.9e-8 | 8.9e-16 |
| `ui64` | 9.7e-1 | 8.9e-1 | 1.5e-7 | 9.3e-8 | 8.9e-16 | 8.9e-16 | 4.1e-1 | 3.0e-8 | 8.9e-16 |
| `f16` |  |  |  |  |  |  | 4.4e-1 | 2.3e-1 | 2.3e-1 |
| `f32` |  |  |  |  |  |  | 4.1e-1 | 2.8e-7 | 6.7e-7 |
| `f64` |  |  |  |  |  |  | 4.1e-1 | 3.1e-8 | 0 |

And after 100000 small steps (dt = 2^-10), in which the field changes by 0.12 at most:

| Stored \ computed | `i16` | `ui16` | `i32` | `ui32` | `i64` | `ui64` | `f16` | `f32` | `f64` |
|---|---|---|---|---|---|---|---|---|---|
| `i16` | 1.2e-1 |  | 1.2e-1 |  | 1.2e-1 |  | 1.2e-1 | 1.2e-1 | 1.2e-1 |
| `ui16` | 1.2e-1 | 1.2e-1 | 1.2e-1 | 1.2e-1 | 1.2e-1 | 1.2e-1 | 1.2e-1 | 1.2e-1 | 1.2e-1 |
| `i32` | 6.1e-2 |  | 1.4e-6 |  | 1.4e-6 |  | 1.5e-2 | 1.4e-6 | 1.4e-6 |
| `ui32` | 6.1e-2 | 5.7e-2 | 7.3e-7 | 7.1e-7 | 7.0e-7 | 7.0e-7 | 1.5e-2 | 7.0e-7 | 7.0e-7 |
| `i64` | 6.1e-2 |  | 5.0e-8 |  | 1.7e-13 |  | 1.5e-2 | 2.0e-8 | 1.7e-13 |
| `ui64` | 6.1e-2 | 5.7e-2 | 5.0e-8 | 4.6e-8 | 1.7e-13 | 1.7e-13 | 1.5e-2 | 2.0e-8 | 1.7e-13 |
| `f16` |  |  |  |  |  |  | 1.2e-1 | 1.2e-1 | 1.2e-1 |
| `f32` |  |  |  |  |  |  | 1.5e-2 | 3.0e-4 | 3.0e-4 |
| `f64` |  |  |  |  |  |  | 1.5e-2 | 2.0e-8 | 0 |

- **The less exact of the two sets the error**, storage or arithmetic. In small steps it is the storage: a circle that is
  stored in 16 bits does not move at all, in any arithmetic. `f32` has an error of 3e-4 there, `i32` of 1.4e-6.
- **16-bit arithmetic is not enough**: the radius of the circle is wrong by 3 to 16 cells after the large steps. 16-bit
  integers with `i32` or `f32` arithmetic give 0.01 to 0.05 cells there.
- **`i32` arithmetic is not better than `f32` arithmetic** on the same `i32` field. It has fewer digits for small rates.
- `ui32` storage has half the error of `i32`, because it has one more bit. `i64` and `ui64` are as good as `f64`.

Other equations, 400 steps, each field stored and computed in the kind. "None" is the `float` program without
a kind, and "`i32` / none" stores the fields as `i32` only. The difference is to `double`:

| Field | none | `i32` / none | `i16` | `i32` | `i64` | `f16` | `f32` | `f64` |
|---|---|---|---|---|---|---|---|---|
| `alloy`: `phi` | 2.0e-7 | 1.5e-7 | out of range | 4.6e-6 | 5e-16 | 0.34 | 7.8e-7 | 1.6e-15 |
| `alloy`: `U` | 7.5e-7 | 3.0e-7 | out of range | 4.4e-5 | 8e-15 | 0.075 | 1.9e-6 | 2.4e-15 |
| `ch` | 1.3e-6 | 1.3e-8 | 6.2e-3 | 1.3e-8 | 7e-16 | 6.4e-3 | 1.3e-6 | 5e-16 |
| `ch`, without the declaration of `mu` | 1.2e-6 | 1.6e-8 | 3.2e-2 | 9.6e-6 | 9e-16 | 6.1e-3 | 1.3e-6 | 4e-16 |

- In `alloy`, and in `ch` without a declared `mu`, `i32` arithmetic is **worse than `float`**: large terms almost cancel, and
  the scale must fit the largest sum. In `ch` with a declared `mu`, no term is left for `i32`.
- In a longer run at 1024 x 1024, `alloy` in `f16` gets values that are not finite.

Milliseconds per time step with 1024 x 1024 cells, stored and computed in the kind, and the ratio to `float`. The 64-bit kinds
run in the `double` program:

| | none, `float` | none, `double` | `i32` / none | `i16` | `ui16` | `i32` | `ui32` | `i64` | `ui64` | `f16` | `f32` | `f64` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `ac` | 0.0224 | 0.180 | 0.0252 | 0.0561 | 0.0699 | 0.0543 | 0.0545 | 0.211 | 0.210 | 0.0291 | 0.0272 | 0.361 |
| ratio | 1 | 8.0 | 1.13 | 2.50 | 3.12 | 2.42 | 2.43 | 9.4 | 9.4 | 1.30 | 1.21 | 16.1 |
| `alloy` | 0.0710 | 0.468 | 0.0823 | | | 0.101 | | 0.632 | | | 0.0761 | 0.602 |
| ratio | 1 | 6.6 | 1.16 | | | 1.42 | | 8.9 | | | 1.07 | 8.5 |

`i32` storage with `float` arithmetic is thus the best choice of these for the error at a given time. `f64` as a kind is slower
than the `double` program without one, which gives the same result up to rounding. The 16-bit kinds are not faster here than
`float`, although the fields need half the memory.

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
