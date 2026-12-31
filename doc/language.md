# The language of a .code file

A `.code` file has two kinds of statements:

- **the equations**: declarations, the `SOLVERLOOP` block, and the values of the
  constants. The kernels are generated from these.
- **the settings**: mesh, time loop, initial condition, device and paths. They
  are read when the program starts. Only one thing in them changes the kernels:
  which axes of the mesh have more than one cell.

The equations are always written for 3D. The mesh alone decides whether a run is
1D, 2D or 3D: along an axis with 1 cell all derivatives are zero, and the
generator leaves them out.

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
MESH_BOUNDARIES = {periodic, reflection, periodic};

KERNEL_ORDER = 2;

SOLVERLOOP_INTEGRATOR = rk2;
SOLVERLOOP_DT         = 0.1;
SOLVERLOOP_NSTEPS     = 1000;
SOLVERLOOP_NSAVE      = 500;
SOLVERLOOP_NCHECK     = 500;

INITFIELD T = noise(0.5, 0.1, 1);

HPC_DEVICE_TYPE = any;
DATA_FORMAT = vti;
DATA_PATH   = ../output/heat/data;
CACHE_PATH  = ../output/heat/cache;
```

`examples/` has larger ones. With several components: `ch.code`, `ac.code`, and
`chaniso.code` with an anisotropic surface energy. With several fields that act on each other:
`acaniso.code`, `kobayashi.code`, `alloy.code`, `flow.code`, `heat.code`, `convection.code`, `turing.code` and
`twophase.code`.

## Declarations

| Declaration | Meaning |
|---|---|
| `SOLVER name;` | name of the solver, used in the names of the kernels |
| `SCALAR_t a;` | a constant number |
| `INDEX_t comp(n);` | an index space with the values 0 to n-1; `n` is a number or a `SCALAR_t` |
| `TENSOR_t K[comp, comp];` | a constant with indices |
| `TENSOR_t R[space, space];` | the same; `space` is built in and stands for the axes x, y, z |
| `NDFIELD_t T;` | a field with one value per grid point |
| `NDFIELD_t c[comp];` | a field with one value per grid point and index |
| `NDFIELD_t v[space];` | a stored spatial vector |
| `NDFIELD_t<SUM_TO_ONE> c[comp];` | the same, for components that sum to 1 |
| `NDFIELD_t<i32> T;` | a field that is stored in this number kind, see below |
| `NDFIELD_t<i32, SUM_TO_ONE> c[comp];` | both |

A name can be declared only once. A few names for constants are not possible,
because the kernels use them: `w`, `data`, `stride`, `ans` and some longer ones. The generator then asks for another name.

`SUM_TO_ONE` is for fields with one index and a `DDT` equation. The mean of all
rates at a point is subtracted from each of them, so the sum stays as it is at
the start. Noise in the initial condition keeps the sum too.

### Number kinds

There are nine number kinds: signed integers, unsigned integers and floating-point numbers of 16, 32 and 64 bits.
A field can be **stored** in one of them, and the kernel of a `DDT` equation can **compute** in one of them:

```
NDFIELD_t<i32, SUM_TO_ONE> phi[phase];       // how the field is stored
DDT<i64>(phi[a]) = -Mobility[a,b] * mu[b];   // how its kernel computes; mu is not declared here
```

Without a kind, both are the type of the program, `float` or `double`. [benchmark.md](benchmark.md) has the errors
and the run times of all of them.

| Kind | Range of a stored field | Distance between two values |
|---|---|---|
| `i16`, `i32`, `i64` | -2 to 2 | 6.1e-5, 9.3e-10, 2.2e-19 |
| `ui16`, `ui32`, `ui64` | 0 to 2 | 3.1e-5, 4.7e-10, 1.1e-19 |
| `f16`, `f32`, `f64`, just below 1 | | 4.9e-4, 6.0e-8, 1.1e-16 |

An integer needs no bits for an exponent. So for values around 1, it has more digits than a floating-point number of
the same size.

#### Stored in a kind: `NDFIELD_t<i32>`

If a step changes a field by less than the distance between two values, the change is lost. This sets the error of
most long runs. The kernels still compute in `float` or `double`. Differences between neighbours are subtracted as
integers, so they are exact, and only the change in a step is rounded.

- **You keep an integer field in its range.** Scale it if necessary. An initial value out of the range is an error. In
  a run, the field stops at the ends of the range, and the next check stops the run. The end 0 of the `ui` kinds does
  not stop it: such a field is cut off there.
- A kind is for fields with a `DDT` equation, and for those without any equation. Fields that an equation computes, and
  all rates, are always `float` or `double`, because their range is not known.
- The value of an integer field at neighbour points must differ by less than 2 (`i` kinds) or 1 (`ui` kinds).
- With `SUM_TO_ONE`, the sum of the integers stays exactly the same.
- A spatial vector cannot be stored in a `ui` kind, because it has negative values.
- `i32` is worth it if a step changes the field very little: small time steps, wide diffusion fields, slow interfaces,
  and `rk2` or `rk4` in `float`. Values much smaller than 1, such as a concentration of 1e-6, have fewer digits than in
  `float`: scale them up.
- The 16-bit kinds are for comparisons and for fast changes. A slow interface stops in them.
- A rate that is not a number changes nothing in an integer field, so a check does not see it.
- A `.vti` file holds the 53 bits of a `double`. So a continued run with `i64` or `ui64` can differ in the last bits.

#### Computed in a kind: `DDT<i32>`

The sums and products of fields in the equation are computed in the kind. All else is computed in `float` or `double`:
`SQRT`, `ABS`, `EXP` and other functions, a division by a field, with all that is in them, and the final rate. A comment
in `kernel.cl` gives the number of terms that are computed in the kind.

- **A product of field values must stay in the range of the kind.** It does for fields between 0 and 1. The constants,
  the grid spacing and the sums need no care: the generator scales them, so that no sum can overflow.
- An integer kind reads only fields that are stored as integers. It needs at least one of them. Other fields, such as a
  declared `mu`, are used as `float` or `double`. Without its declaration, `mu` is a part of the `DDT` kernel and is
  computed in the kind too, but a long expression loses digits there.
- A `ui` kind cannot read a field that is stored in an `i` kind, because that can be negative.
- A `ui` kind has no exact differences between neighbours. So it loses digits at a high `KERNEL_ORDER`, such as 6.
- The constants and the rate are `float` or `double`. Use the `double` program with `i64`, `ui64` and `f64`.
- `f16` needs a device that can compute in half precision. As storage, it works on every device.
- `KERNEL_OPTIMIZE` fuses only kernels of the same kind.

This is for comparisons of the kinds. For a good result at a good speed, store the field as `i32` and write `DDT`
without a kind: `i32` arithmetic is slower than `float` on a GPU, and not more exact.

## Values of the constants

Every `SCALAR_t` and `TENSOR_t` needs one `ASSIGN`:

```
ASSIGN NumComps = 2;
ASSIGN Kappa    = [[1.0, 0.5], [0.5, 1.0]];     // or {{1.0, 0.5}, {0.5, 1.0}}
ASSIGN Mobility = IDENTITY(NumComps);           // or IDENTITY(2)
```

Values are plain numbers; `1/3` is not possible here. The size of an index space
must be a whole number. Some keywords make common constants:

| Written | Meaning |
|---|---|
| `IDENTITY(n)` | n x n identity matrix |
| `ROTATION_MATRIX(ax, ay, az)` | 3 x 3 matrix that turns a vector about x, then about y, then about z, by angles in degrees |
| `LEVI_CIVITA` | 3 x 3 x 3; `w[k] = E[k,l,m] * u[l] * v[m];` is then the cross product of u and v |
| `SYMMETRIC([[a, b, c], [d, e], [f]])` | symmetric matrix from its rows, each from the diagonal on |

The arguments of the first two can be names of constants that were assigned
before. All of them can be entries of a list, for example one rotation per pair of
components, with `TENSOR_t Rotation[comp, comp, space, space];`:

```
ASSIGN Rotation = SYMMETRIC([[IDENTITY(3), ROTATION_MATRIX(0, 0, 45)],
                                          [IDENTITY(3)]]);
```

## Equations

`SOLVERLOOP { ... }` has two kinds of equations:

- `DDT(c[i]) = ...;` is the time derivative of a declared field. The time
  integrator advances the field with it. `DDT<i32>(c[i])` computes it in a number kind.
- `mu[i] = ...;` gives a name to an expression. What happens with it depends on
  whether the name is declared:

| The name is | Then it is |
|---|---|
| declared as `NDFIELD_t` | **stored**: it gets its own kernel and memory. It is not saved, because it can be computed from the saved fields |
| not declared | **inlined**: written into every equation that uses it |

Both give the same result up to rounding, with one exception for `reflection`
(see "Mesh"). Storing costs memory. It pays off for an expression that is
differentiated again, such as `mu` in `ch.code`: inlined, its kernel would read
neighbours two cells away, and would compute `mu` again at each of them. This is the
way to have temporary fields: the generator never adds one itself. A comment in
`kernel.cl` names an expensive inlined name that is computed at several points.

What no `DDT` equation needs is not computed, and a message says so. Compute fields
that are only to look at, such as a vorticity, from the saved fields. A spatial vector is stored by its components: `NDFIELD_t v[space];` with `v[k] = DIFF(f, k);`.

The order of the equations does not matter. A name can be defined only once, and
names cannot depend on each other in a circle.

A declared field that has no equation stays constant in time. It can be used as
a coefficient that varies in space, with values from a file (`INITFIELD`).

### Notation

There is one way to write each thing. Only `+ - * /` stand between their
arguments; everything else is an operator with its name in capitals and its
arguments in parentheses, such as `POW(a, 2)`. This is the whole grammar:

```
equation   = target "=" (expression | list) ";"
target     = name  |  name[letters]  |  DDT(name)  |  DDT(name[letters])  |  DDT<kind>(...)
expression = ["-"] term  { ("+" | "-") term }
term       = factor { "*" factor } [ "/" factor ]
factor     = number  |  name  |  name[indices]  |  OPERATOR(arguments)  |  "(" expression ")"
```

So products come before sums, and parentheses show all the rest:

| Not possible | Write |
|---|---|
| `a^2` | `POW(a, 2)` |
| `a / b * c` | `(a / b) * c` or `a / (b * c)` |
| `a * -b` | `a * (-b)` |

Each name has one meaning. `x`, `y`, `z` are the axes, and the names of operators
and keywords are taken; fields, constants and assigned names cannot be called like
that. An index letter cannot be the name of something else in the same file.

### Indices

Index letters are not declared. A letter belongs to the index space of the place
where it is used: `c[i]` puts `i` in `comp`. All uses of a letter in one equation
must agree. An index can also be a number: `c[0]`.

The letters follow Einstein's notation:

- A letter on the left-hand side stands for one equation per value.
- Any other letter that occurs at least twice in a term is **summed**.
- Any other letter that occurs only once in a term is an error.

The terms are the parts between `+` and `-`, also inside parentheses and
operators. The sum covers the smallest product that has all uses of the letter:

| Written | Meaning |
|---|---|
| `K[i,j] * c[j]` | sum over j of K_ij c_j |
| `c[j] * c[j]` | sum over j of c_j squared |
| `K[j,j]` | sum of the diagonal |
| `EXP(K[j] * c[j])` | the function of the sum |
| `x[j] * EXP(a[j] * b[j])` | sum over j of x_j exp(a_j b_j) |
| `c[i] * c[i] * K[i,i]`, with `i` on the left | no sum |

Einstein's notation has no form for the sum over a letter that occurs once, such
as the total of all components. Only then is `SUM(j, ...)` needed:

| Error | Write what you mean |
|---|---|
| `1 - c[j]` | `1 - SUM(j, c[j])` |
| `POW(c[j], 2)` | `c[j] * c[j]`, or `POW(SUM(j, c[j]), 2)` for the square of the total |
| `EXP(c[j])` | `SUM(j, EXP(c[j]))` or `EXP(SUM(j, c[j]))` |

The letter of a `SUM` belongs to it: it must be used inside, and cannot be used
outside. Another `SUM` in the same equation can use the same letter.

### Axes as indices

A letter can also stand for the axes `x`, `y`, `z`. It gets this meaning from
`DIFF(f, k)` or from the index space `space`:

| Written | Meaning |
|---|---|
| `g[k] = DIFF(f, k);` | component k of the gradient |
| `DIFF(v[k], k)` | divergence, summed over k |
| `w[k] = R[k,l] * v[l];` | matrix times vector |
| `v[z]` | component z; the numbers 0, 1, 2 also work |

A list as the whole right-hand side gives one expression per axis. Its levels
belong to the last letters on the left-hand side:

```
v[k]   = [f, 0, -f];
R[k,l] = [[COS(t), -SIN(t), 0], [SIN(t), COS(t), 0], [0, 0, 1]];
```

There are always three axes, also on a 2D mesh, where `DIFF(f, z)` is 0.

### Operators

| Written | Meaning |
|---|---|
| `+ - * /` | as usual |
| `POW(a, b)` | a to the power b |
| `EXP LOG SQRT SIN COS TAN ATAN TANH ABS` | functions of the value at each point, such as `EXP(f)` |
| `SUM(j, f)` | f added up over all values of the index letter j, see "Indices" |
| `GRAD(f)` | gradient, a spatial vector |
| `DIV(v)` | divergence of a spatial vector |
| `LAPLACIAN(f)` | Laplacian |
| `BIHARMONIC(f)` | Laplacian of the Laplacian |
| `DIFF(f, x)` | derivative along `x`, `y`, `z` or the axis of an index letter |
| `DOT(u, v)` | scalar product of two spatial vectors |
| `DERIVATIVE(f, X)` | partial derivative of `f` by the name `X`, see below |

`1/2` is one half, not 0. Operators can be nested, for example
`LAPLACIAN(POW(c[i], 3) - LAPLACIAN(c[i]))`. The coordinates and the time cannot be
used as values.

A spatial vector has two forms, which cannot be mixed:

| | Whole, without an index | By component |
|---|---|---|
| gradient | `GRAD(f)` | `DIFF(f, k)` |
| scalar product | `DOT(GRAD(f), GRAD(g))` | `DIFF(f, k) * DIFF(g, k)` |
| divergence of a flux | `DIV(M * GRAD(f))` | `DIFF(M * DIFF(f, k), k)` |
| can be | multiplied or divided by a scalar, added to another one | anything, also stored or given a name |

The two divergences are the same in mathematics, but not in numbers. `DIV` takes
the fluxes through the faces of a cell, from the nearest neighbours. `DIFF` of
`DIFF` is a central difference of a central difference: it reads two cells away,
and does not see a pattern that alternates from cell to cell. For diffusion, use
`DIV` or `LAPLACIAN`.

### DERIVATIVE

`DERIVATIVE(f, X)` differentiates by a field or by a name assigned in
`SOLVERLOOP`, with its indices. So only the function itself has to be written:

```
jump[k]  = DIFF(c, k);
ncap[k]  = jump[k] / SQRT(jump[l] * jump[l] + Small);
a        = 1 + Strength * (4 * SUM(k, POW(ncap[k], 4)) - 3);
well     = POW(c, 2) * POW(1 - c, 2);

bulk     = DERIVATIVE(well, c);             // 2 c (1 - c) (1 - 2 c)
slope[k] = DERIVATIVE(a, jump[k]);
```

Names between `f` and `X` are followed: `a` uses `ncap`, which uses `jump`.
Everything that does not go through `X` is held constant, and so are the other
components of `X`: they are independent variables, also with `SUM_TO_ONE`.

It is the derivative at one point. If `X` is also used inside `DIFF`, `GRAD` or
another spatial derivative in `f`, that is an error. Give the gradient a name,
as `jump` above, and differentiate by that name.

## What the generator derives

1. **Order.** Equations are sorted, so that each name is computed before it is
   used. Then all time derivatives are computed, from the same state.
2. **Indices.** Each letter gets its index space, and the sums are found.
3. **Expansion.** Every component becomes an expression of its own. Entries of
   constants that are 0 or 1 disappear here, and equal entries of one constant, as
   in a symmetric matrix, share one name. If other entries become 0, 1 or equal, the
   kernels are generated again.
4. **Finite differences** of the order that `KERNEL_ORDER` sets. Here with spacing h
   along an axis, and n = `KERNEL_ORDER` / 2:

   | Written | Along one axis | At order 2 | Reads up to |
   |---|---|---|---|
   | `DIFF(f, x)`, and `GRAD` in a `DOT` | central first difference | (f[+1] - f[-1]) / (2 h) | n |
   | `LAPLACIAN(f)` | central second difference | (f[+1] - 2 f[0] + f[-1]) / h^2 | n |
   | `DIV(k * GRAD(f))`, constant k | k times the Laplacian | the same | n |
   | `DIV(k * GRAD(f))`, k from fields | difference of the fluxes through the cell faces, with k interpolated to the faces | k is averaged | 2n - 1 |
   | `BIHARMONIC(f)` | the Laplacian applied twice | the same | 2n |

   Terms along an axis with 1 cell are left out. The flux form of `DIV` conserves
   the total amount of the field with periodic and reflecting boundaries.
5. **`SUM_TO_ONE`.** The mean rate is subtracted.
6. **Halo.** Its width follows from the operators and `KERNEL_ORDER`: it is the
   largest distance at which a kernel reads. Distances add up where operators are
   nested, also through inlined names. In `ch.code`, `mu` is stored, so each
   kernel has one second difference and the halo is n. With `mu` inlined, it is a
   difference of differences and the halo is 2n.
7. **Fewer operations.** Sums that are equal up to a factor or the sign are computed
   once, negative and half powers of one base come from one division or root, and
   common subexpressions are shared. For `euler`, a second version of the rate
   kernels also makes the step, so that no second pass over the grid is needed.

## Settings

All of them are required unless a default is given. An unknown setting, or one
that is set twice, is an error.

### Mesh

| Setting | Meaning |
|---|---|
| `MESH_CELLS = {128, 128, 1};` | cells along x, y, z; an axis with 1 cell is switched off |
| `MESH_SPACING = {1, 1, 1};` | size of a cell |
| `MESH_SIZE = {128, 128, 1};` | size of the whole mesh |
| `MESH_BOUNDARIES = {periodic, reflection, periodic};` | condition for each axis, at both ends |

Give exactly two of `MESH_CELLS`, `MESH_SPACING` and `MESH_SIZE`.

An axis needs at least as many cells as the halo is wide. The halo has no setting:
its width follows from the equations and `KERNEL_ORDER`.

`reflection` puts a mirror at both ends of the axis, half a cell outside the last
points. What it does to a field depends on the declaration:

| Declared as | In the mirror |
|---|---|
| `T`, `c[comp]` | the same, so the gradient across the mirror is zero and there is no flux |
| `v[space]`, `v[comp, space]` | the component across the mirror changes its sign |
| `S[space, space]` | the sign changes once for each index that is the axis across the mirror |

Some expressions do not behave like their declaration: a component of a gradient
stored as a scalar (`s = DIFF(f, x)`), a curl, or a vector in turned crystal axes.
With `reflection`, do not declare such a name if it is differentiated again. It is
then inlined, which is always right.

### Kernels

These settings say how the kernels are generated. Changing one generates them again.

| Setting | Meaning |
|---|---|
| `KERNEL_ORDER = 4;` | order of all finite differences: 2, 4, 6, ... |
| `KERNEL_OPTIMIZE = auto;` | what the kernels are optimized for; default `auto` |
| `KERNEL_OPTIMIZE[mu] = least_registers;` | the same for one field. If it has a `DDT`, this is the kernel of its rate |
| `KERNEL_INTERFACE_SOLVE = phi, 1e-6;` | optional: a field and a tolerance. The full equations are computed only at the interfaces of the field |

With order p, half the spacing makes the error of the derivatives about 2^p times
smaller, if the mesh resolves the solution well. A higher order costs more per
step, because the kernels read more points, and it needs a smaller time step.
Compared with order 2, the largest stable step of order 4 is about 1.33 times
smaller for diffusion and 1.78 times smaller for Cahn-Hilliard.

A kernel can be limited by its arithmetic, by the memory traffic or by the registers
of the device:

| `KERNEL_OPTIMIZE` | What it does | Try it for |
|---|---|---|
| `auto` | fuses the kernels of fields that read the same fields, if not too many values have to be kept at a time | everything first |
| `least_memory` | always fuses them, so that each value is loaded once | many coupled fields with short equations |
| `least_operations` | fuses them only if that saves operations | long equations |
| `least_registers` | never fuses, and splits a kernel by the components of its field if it keeps too many values | kernels for which the driver spills registers |
| `none` | only shares common subexpressions | comparing |

`least_registers` cannot split the rate of a `SUM_TO_ONE` field, because all its
components need the mean. Only fields with the same setting are fused. All settings give the
same result up to rounding. A comment above each kernel in `kernel.cl` has its number of
operations, loads, stores and values kept at a time. [benchmark.md](benchmark.md) has run times.

`KERNEL_INTERFACE_SOLVE` is for fields that are constant except in thin interfaces, such as a
phase field with long equations. Each kernel that reads `phi` at neighbor points then begins with

```c
if (!at_interface(phi)) {
    ...            // the same equations, with every neighbor value of phi equal to the one of the cell
    return;
}
```

- A cell is at an interface if the sum of the squared differences between `phi` and its nearest
  neighbors is larger than the square of the tolerance. All components count. The spacing does not.
- In the other cells, the derivatives of `phi` are 0. The rest of the equations is computed as always,
  so another field, such as a temperature, still diffuses there.
- It is an approximation. Changes of `phi` below the tolerance do not spread. This slows a front that
  grows from very small values into an unstable state (`phi * (1 - phi)`, a spreading species), and
  the slowdown falls only slowly with the tolerance. Compare with a run without the setting.
- If the rate of a conserved field has derivatives of `phi`, its total amount is no longer exactly constant.
- It helps only if the interfaces fill a small part of the mesh, and if the arithmetic, not the memory
  traffic, takes much of the time. Otherwise it can be slower: measure it.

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
INITFIELD c = sphere(1, 0, 40, 2.8);            // inside, outside, radius, width
INITFIELD c = sphere({0.9, 0.1}, {0.2, 0.8}, 40, 2.8);        // one value per component
INITFIELD c = nuclei(60, 7, 1.7, 1);            // count, radius, width, seed
INITFIELD c = SOLVERLOOP_STEP:4000;             // continue from a saved step in DATA_PATH
INITFIELD c = ../output/ch/data/c_4000.vti;     // continue from a file
```

`noise` adds uniform random numbers between -amplitude and +amplitude. For a
`SUM_TO_ONE` field, the means must sum to 1.

`sphere` puts a sphere in the middle of the mesh, which is a circle on a 2D mesh. The
radius and the width are lengths, not cells. At the distance r from the centre the value is
outside + (inside - outside) * (1 - tanh((r - radius) / width)) / 2. For a `SUM_TO_ONE`
field, the inside values must sum to 1, and so must the outside values.

`nuclei` is for a field with several components, the first of which is the matrix. It puts
round nuclei at random places in the matrix, which do not touch each other. They take turns
to be component 1, 2, ... up to the last, and their profile is the one of `sphere`.

A run that continues also takes over the step and the time, so
`SOLVERLOOP_NSTEPS` counts from the very beginning. The mesh must be the same.
Every field with a `DDT` equation needs its own `INITFIELD` to continue. If only some
of them have one, the program prints a warning.

A field without `INITFIELD` starts at zero. A field that is computed by an
equation, such as `mu`, cannot have one.

### Device

| Setting | Meaning |
|---|---|
| `HPC_DEVICE_TYPE = any;` | `gpu`, `cpu` or `any`: a GPU if there is one |
| `HPC_DEVICE_NUMBER = 0;` | which one, if there are several; default 0 |
| `HPC_WORKGROUP_SIZE = {1, 64, 1};` | points along x, y, z that are computed as one group; each must divide the cells of its axis. Default `auto`: up to 32 along the innermost axis with more than one cell (z before y before x), and 4 along the next one |
| `HPC_FIELD_LAYOUT = together;` | `together`: the components of a point are neighbours in memory; `apart`: each component has its own block. Default `together`. `apart` can be faster for fields with many components |
| `HPC_MATH = fast;` | `fast` or `strict`: whether the OpenCL compiler may change the rounding; default `fast` |
| `HPC_MAX_REGISTERS = 64;` | the most registers per point; default `auto`. Only for NVIDIA |

They change the speed, not the result, except for its rounding. The best values depend on the
device and the equations, so measure them.

### Files

| Setting | Meaning |
|---|---|
| `DATA_FORMAT = vti;` | files for ParaView, uncompressed |
| `DATA_FORMAT = vti : compressed : gzip : 4;` | the same, compressed with `gzip`, `lz4` or `lzma`, level 1 to 9 |
| `DATA_FORMAT = png;` | pictures; a run cannot continue from them |
| `DATA_PATH = ../output/ch/data;` | folder for the saved fields, as `c_4000.vti` |
| `CACHE_PATH = ../output/ch/cache;` | folder for the kernels and the program to edit |

Only what a run needs to continue is saved: the fields with a `DDT` equation, and the
declared fields without an equation. Fields stored as integers or as `f64` are saved as `Float64`,
and `f16` and `f32` as `Float32`. This is exact, except for `i64` and `ui64`, which have more digits.
Paths are relative to where the program starts, and cannot contain `;`, `#` or `//`.

A `.png` picture has one panel per component, side by side, and then one of
c0 + 2 c1 + 3 c2 + ..., which shows all components at once. A 3D mesh is shown
by its middle plane across the shortest axis.
