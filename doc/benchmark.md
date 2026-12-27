# Run time and accuracy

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
