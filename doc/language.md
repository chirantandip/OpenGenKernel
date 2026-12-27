# The language of a .code file

A `.code` file has two kinds of statements:

- **the equations**: declarations, the `SOLVERLOOP` block, and the values of the
  constants. The kernels are generated from these.
- **the settings**: mesh, time loop, initial condition, device and paths. They
  are read when the program starts and never change the kernels.

Every statement ends with `;`, except the block `SOLVERLOOP { ... }`. Comments
start with `//` or `#` and go to the end of the line. Line breaks and spaces do
not matter. Keywords are in capitals; the names of your fields and constants are
free.

## A complete example

The heat equation on a 2D grid:

```
SOLVER heat;

SCALAR_t  Diffusivity;
NDFIELD_t T;

SOLVERLOOP
{
DDT(T) = Diffusivity * LAPLACIAN(T);
}

ASSIGN Diffusivity = 1.0;

MESH_CELLS      = {64, 64, 1};
MESH_SPACING    = {1, 1, 1};
MESH_BOUNDARIES = {periodic, no_flux, periodic};

SOLVERLOOP_INTEGRATOR = rk2;
SOLVERLOOP_DT         = 0.1;
SOLVERLOOP_NSTEPS     = 1000;
SOLVERLOOP_NSAVE      = 500;
SOLVERLOOP_NCHECK     = 500;

INITFIELD T = noise(0.5, 0.1, 1);

DEVICE_TYPE = any;
DATA_FORMAT = vti;
DATA_PATH   = ../output/heat/data;
CACHE_PATH  = ../output/heat/cache;
```

`examples/` has two larger ones, with several components.

## Declarations

| Declaration | Meaning |
|---|---|
| `SOLVER name;` | name of the solver, used in the names of the kernels |
| `SCALAR_t a;` | a constant number |
| `INDEX_t comp(n);` | an index space with the values 0 to n-1; `n` is a number or a `SCALAR_t` |
| `TENSOR_t K[comp, comp];` | a constant with indices |
| `NDFIELD_t T;` | a field with one value per grid point |
| `NDFIELD_t c[comp];` | a field with one value per grid point and index |
| `NDFIELD_t c[comp](SUM_TO_ONE);` | the same, for components that sum to 1 |

`SUM_TO_ONE` is for fields with one index and a `DDT` equation. The mean of all
rates at a point is subtracted from each of them, so the sum stays as it is at
the start. Noise in the initial condition keeps the sum too.

## Values of the constants

Every `SCALAR_t` and `TENSOR_t` needs one `ASSIGN`:

```
ASSIGN NumComps = 2;
ASSIGN Kappa    = [[1.0, 0.5], [0.5, 1.0]];     // or {{1.0, 0.5}, {0.5, 1.0}}
ASSIGN Mobility = IDENTITY(NumComps);           // or IDENTITY(2)
```

Values are plain numbers; `1/3` is not possible here. The size of an index space
must be a whole number. If `IDENTITY` uses a name, that name must be assigned
before it.

## Equations

`SOLVERLOOP { ... }` has two kinds of equations:

- `DDT(c[i]) = ...;` is the time derivative of a declared field. The time
  integrator advances the field with it.
- `mu[i] = ...;` gives a name to an expression. What happens with it depends on
  whether the name is declared:

| The name is | Then it is |
|---|---|
| declared as `NDFIELD_t` | **stored**: it gets its own kernel and memory, and is saved |
| not declared | **inlined**: written into every equation that uses it |

Both give the same result up to rounding. Storing costs memory. It pays off for
an expression that is differentiated again, such as `mu` in `ch.code`: inlined,
its kernel would read neighbours two cells away. A spatial vector cannot be
stored, only inlined.

The order of the equations does not matter. A name can be defined only once, and
names cannot depend on each other in a circle.

A declared field that has no equation stays constant in time. It can be used as
a coefficient that varies in space, with values from a file (`INITFIELD`).

### Indices

Index letters are not declared. A letter belongs to the index space of the place
where it is used: `c[i]` puts `i` in `comp`. All uses of a letter in one equation
must agree. An index can also be a number: `c[0]`.

- A letter on the left-hand side stands for one equation per value.
- A letter that is only on the right-hand side is **summed**.

The sum covers the smallest part of the expression that has all uses of the
letter. In sums and differences, each term is summed by itself:

| Written | Meaning |
|---|---|
| `K[i,j] * c[j]` | sum over j of K_ij c_j |
| `c[j] * c[j]` | sum over j of c_j squared |
| `1 - c[j]` | 1 minus the sum of all c_j |
| `c[i] * c[i] * K[i,i]`, with `i` on the left | no sum |

**A summed letter that is used only once inside a power, a function or a divisor
is an error**, because it is not clear whether the sum is inside or outside.
Write the one you mean:

| Not clear | Sum outside | Sum inside, with `total = c[j];` |
|---|---|---|
| `c[j]^2` | `c[j] * c[j]` | `total^2` |
| `exp(c[j])` | `e[j]`, with `e[i] = exp(c[i]);` | `exp(total)` |
| `1 / c[j]` | `r[j]`, with `r[i] = 1 / c[i];` | `1 / total` |

`total`, `e` and `r` are names of your choice; they need no declaration.

These are clear, because `j` is used twice: `K[i,j] * c[j]^2` is the sum of K_ij
times c_j squared, and `exp(K[i,j] * c[j])` is the function of the sum.

### Operators

| Written | Meaning |
|---|---|
| `+ - * /` | as usual |
| `a^b` | power; before `*` and `-`, so `-a^2` is -(a^2); `a^b^c` is a^(b^c) |
| `exp log sqrt sin cos tan atan tanh abs` | functions of a number at each point |
| `GRAD(f)` | gradient, a spatial vector |
| `DIV(v)` | divergence of a spatial vector |
| `LAPLACIAN(f)` | Laplacian |
| `BIHARMONIC(f)` | Laplacian of the Laplacian |
| `DIFF(f, x)` | derivative along `x`, `y` or `z` |
| `u DOT v` | scalar product of two spatial vectors |

`1/2` is one half, not 0. A spatial vector comes from `GRAD`. It can be
multiplied or divided by a number, added to another vector, and used in `DIV` and
`DOT`. Operators can be nested, for example `LAPLACIAN(c[i]^3 - LAPLACIAN(c[i]))`.

The coordinates `x`, `y`, `z` and the time cannot be used as values.

## What the generator derives

1. **Order.** Equations are sorted, so that each name is computed before it is
   used. Then all time derivatives are computed, from the same state.
2. **Indices.** Each letter gets its index space, and the sums are added.
3. **Expansion.** Every component becomes an expression of its own. Entries of
   constants that are zero disappear here.
4. **Finite differences**, all second order, with spacing h along each axis:

   | Written | Along one axis |
   |---|---|
   | `LAPLACIAN(f)` | (f[+1] - 2 f[0] + f[-1]) / h^2 |
   | `DIV(k * GRAD(f))` | difference of the fluxes through the two faces of the cell, with k averaged to the face |
   | `BIHARMONIC(f)` | the Laplacian applied twice |
   | `DIFF`, and `GRAD` in a `DOT` | (f[+1] - f[-1]) / (2 h) |

   The flux form of `DIV` conserves the total amount of the field with
   periodic and no-flux boundaries.
5. **`SUM_TO_ONE`.** The mean rate is subtracted.
6. **Halo.** Its width is the largest distance at which a kernel reads: 0, 1, 2
   or more cells.

## Settings

All of them are required unless a default is given. An unknown setting, or one
that is set twice, is an error.

### Mesh

| Setting | Meaning |
|---|---|
| `MESH_CELLS = {128, 128, 1};` | cells along x, y, z; an axis with 1 cell is switched off |
| `MESH_SPACING = {1, 1, 1};` | size of a cell |
| `MESH_SIZE = {128, 128, 1};` | size of the whole mesh |
| `MESH_BOUNDARIES = {periodic, no_flux, periodic};` | condition for each axis, at both ends |

Give exactly two of `MESH_CELLS`, `MESH_SPACING` and `MESH_SIZE`.

`no_flux` mirrors every field in the wall, so its gradient across the wall is
zero. An axis needs at least as many cells as the halo is wide.

### Time loop

| Setting | Meaning |
|---|---|
| `SOLVERLOOP_INTEGRATOR = euler;` | `euler` (order 1), `rk2` (midpoint, order 2) or `rk4` (order 4) |
| `SOLVERLOOP_DT = 0.01;` | time step |
| `SOLVERLOOP_NSTEPS = 20000;` | the run ends at this step |
| `SOLVERLOOP_NSAVE = 4000;` | steps between saving; default 0: only at the end |
| `SOLVERLOOP_NCHECK = 4000;` | steps between printing mean, minimum and maximum; default 0: only at the end |
| `SOLVERLOOP_STEADY = 1e-5;` | optional: end at a check where no rate is this large; needs `SOLVERLOOP_NCHECK` |

A check also stops the run if a field is no longer finite. This usually means
that the time step is too large.

### Initial condition

```
INITFIELD c = noise(0.25, 0.05, 1);             // mean, amplitude, seed
INITFIELD c = noise({0.3, 0.7}, 0.05, 1);       // one mean per component
INITFIELD c = SOLVERLOOP_STEP:4000;             // continue from a saved step in DATA_PATH
INITFIELD c = ../output/ch/data/c_4000.vti;     // continue from a file
```

`noise` adds uniform random numbers between -amplitude and +amplitude. For a
`SUM_TO_ONE` field, the means must sum to 1.

A run that continues also takes over the step and the time, so
`SOLVERLOOP_NSTEPS` counts from the very beginning. The mesh must be the same.

A field without `INITFIELD` starts at zero. A field that is computed by an
equation, such as `mu`, cannot have one.

### Device and files

| Setting | Meaning |
|---|---|
| `DEVICE_TYPE = any;` | `gpu`, `cpu` or `any` |
| `DATA_FORMAT = vti;` | files for ParaView, uncompressed |
| `DATA_FORMAT = vti : compressed : gzip : 4;` | the same, compressed with `gzip`, `lz4` or `lzma`, level 1 to 9 |
| `DATA_FORMAT = png;` | pictures; a run cannot continue from them |
| `DATA_PATH = ../output/ch/data;` | folder for the saved fields, as `c_4000.vti` |
| `CACHE_PATH = ../output/ch/cache;` | folder for the kernels and the program to edit |

Every declared field is saved. Paths are relative to where the program starts,
and cannot contain `;`, `#` or `//`.

A `.png` picture has one panel per component, side by side, and then one of
c0 + 2 c1 + 3 c2 + ..., which shows all components at once. A 3D mesh is shown
by its middle plane across the shortest axis.
