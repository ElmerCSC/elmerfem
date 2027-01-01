# Heat radiation in ElmerSolver

The heat equation (`HeatSolve`) can include heat radiation on boundaries in
three ways:

| Boundary condition | Meaning |
|---|---|
| `Radiation = Idealized` | Radiation to surroundings of known temperature. No view factors. |
| `Radiation = Diffuse Gray` | Radiation between surfaces that see each other. Needs view factors. |
| `Radiator BC = True` | Radiation from point or line sources of known power. Needs radiator factors. |

The last two can be used on the same boundary. The factors are computed by
ElmerSolver itself when needed: there is normally no reason to run any other
program first.

This document describes how to set up such cases, what the solver does, and how
to choose the options for large ones. All keywords are for the `Solver` section
of the heat equation, unless stated otherwise.


## Minimal setup

Radiation between surfaces needs the Stefan-Boltzmann constant, the radiation
type on the boundary, and an emissivity:

    Constants
      Stefan Boltzmann = 5.67e-8
    End

    Solver 1
      Equation = Heat Equation
      Procedure = "HeatSolve" "HeatSolver"
      Variable = Temperature

      Radiosity Model = Logical True
      Radiation: Linear System Solver = String "Iterative"

      Nonlinear System Max Iterations = 50
      Nonlinear System Convergence Tolerance = 1.0e-7
      Nonlinear System Newton After Iterations = 1
      Nonlinear System Newton After Tolerance = 1.0e-4

      Linear System Solver = Iterative
      Linear System Iterative Method = BiCGStab
      Linear System Preconditioning = ILU
      Linear System Convergence Tolerance = 1.0e-10
      Linear System Max Iterations = 500
    End

    Boundary Condition 1
      Target Boundaries = 1
      Radiation = Diffuse Gray
      Radiation Target Body = -1
      Emissivity = 0.6
    End

Radiation is nonlinear, so several nonlinear iterations are needed. The initial
temperature should be positive and of a reasonable size. Temperatures must be
absolute (K).

For idealized radiation this is enough:

    Boundary Condition 2
      Target Boundaries = 2
      Radiation = Idealized
      Emissivity = 0.6
      External Temperature = 300.0
    End

`Radiation External Temperature` may be given separately, if there is also a
convection condition with a different `External Temperature`.


## Boundary conditions and materials

| Keyword | Section | Description |
|---|---|---|
| `Radiation` | BC | `Idealized` or `Diffuse Gray`. |
| `Emissivity` | BC or Material | For diffuse gray radiation the value of the BC is used, if there is one, otherwise that of the material next to the boundary. For idealized radiation the order is the opposite. |
| `Absorptivity` | BC or Material | By default the same as emissivity. |
| `Transmissivity` | BC or Material | Default 0. Reflectivity is 1 - absorptivity - transmissivity. Only with Gebhart factors, the radiosity model ignores it with a warning. |
| `Radiation Target Body` | BC | The body on the side to which the surface radiates, -1 for the outside of the mesh. |
| `Radiation Boundary` | BC | Number of the enclosure, 1 by default. |
| `Radiation Boundary Open` | BC | The enclosure is not closed, see below. |
| `Radiative Body` | Body or Material | Is the body opaque and radiating? By default yes, if its material has an emissivity. |

Emissivity, absorptivity and transmissivity must be in the same section.

**Direction.** View factors depend on which side of the surface radiates. On an
outer boundary of the mesh the direction is clear. When there are bodies on both
sides, give `Radiation Target Body`, or let the solver decide from
`Radiative Body`. A wrong direction shows up as row sums far from one, see
[Checking the view factors](#checking-the-view-factors).

**Several enclosures.** Surfaces that do not see each other can be divided into
separate enclosures with `Radiation Boundary = 1`, `2`, ... Each has its own view
factors, so this saves both time and memory.

**Open enclosures.** By default the enclosure is assumed closed, and the view
factors are normalized so that each surface sees exactly the half space. If the
surfaces also see out, give `Radiation Boundary Open = Logical True`. The missing
part comes from `Radiation External Temperature`, or if not given, from
`External Temperature`. This is available with Gebhart factors, not with the
radiosity model.


## Gebhart factors or radiosity

There are two ways to account for the reflections.

**Gebhart factors** (the default) give the part of the radiation emitted by a
surface that is finally absorbed by another one, all reflections included. They
couple the temperatures of the surfaces directly in the matrix of the heat
equation. This matrix becomes nearly full for the radiating surfaces.

**Radiosity** (`Radiosity Model = Logical True`) solves the radiation leaving
each surface as a separate, linear problem at each nonlinear iteration. The matrix
of the heat equation remains sparse.

| | Gebhart factors | Radiosity |
|---|---|---|
| Heat equation matrix | nearly full on radiating surfaces | sparse |
| Emissivity depending on temperature, time or place | updated once for each call of the heat solver | always up to date |
| Open enclosures | yes | no |
| Transmissivity | yes | no |
| Spectral radiation | no | yes |
| Coarser mesh for radiation | no | yes |
| View factors distributed over MPI tasks | no | yes, with the iterative solver |

For large cases use radiosity with the iterative solver. Gebhart factors are
suitable for small and medium size cases, and needed for open enclosures.


## Radiosity

    Radiosity Model = Logical True
    Radiation: Linear System Solver = String "Iterative"

With the iterative solver the radiosity is solved with conjugate gradients
directly from the view factors, without creating any other matrix. Without the
second line a sparse direct solver is used (UMFPACK by default), which is slow and
needs much memory, as the matrix is nearly full.

**Tolerance.** The conjugate gradient iteration uses the keywords
`Radiation: Linear System Convergence Tolerance` and `Radiation: Linear System Max
Iterations`. If these are not given, the ones without the prefix are used, i.e. those
of the heat equation itself (defaults 1.0e-8 and 100). If the iteration does not
converge, there is a warning "Radiosity CG not converged".

**Newton iteration.** When Newton iteration is active
(`Nonlinear System Newton After Iterations` or `... Tolerance`), the dependence of
the radiosity on the temperature is linearized too.

| Keyword | Default | Description |
|---|---|---|
| `Radiosity Newton Rank One` | True | More accurate linearization that converges much faster. If False, or with discontinuous Galerkin, a simpler lumped one is used. |
| `Radiosity Newton Relaxation Factor` | | Relaxation for the linearization of the radiosity. |

**Output.** `Calculate Radiosity Fields = Logical True` adds the fields
`Radiation Flux`, `Absorptivity`, `Emissivity` and `Radiation Temperature` on the
radiating boundaries.


### Spectral radiation

If emissivity and absorptivity depend on the temperature of the *source* of the
radiation, use

    Spectral Model = Logical True
    Spectral dT = Real 10.0

This also turns on the radiosity model. The radiation is divided into temperature
intervals of size `Spectral dT` (required), and the radiosity is solved for each. The
emissivity is given as a function of temperature, `Emissivity = Variable Temperature`.

| Keyword | Default | Description |
|---|---|---|
| `Radiosity Simple Temperature Dependence` | False | Faster evaluation, if the emissivities depend on nothing but temperature. |
| `Accurate Spectral Newton` | False | More accurate linearization, at the cost of more radiosity solutions. |


### Coarser mesh for radiation

The cost of radiation grows with the square of the number of surfaces, while the
radiation often does not need as fine a mesh as conduction. With the radiosity model
the radiation may be computed on another mesh. There are two alternatives:

- `Radiation Relative Mesh Level = Integer -1`: use the mesh one level coarser in
  the hierarchy created by `Mesh Levels`.
- `Radiation Mesh = String "name"`: use an independent mesh, which need not match
  that of the heat equation. It must have the same boundary numbering, and may be
  a surface mesh. For surface elements without parents the direction of the normal
  decides the radiating side, `Radiation Normal Flip = Logical True` in the BC
  turns it.

The mapping between independent meshes may be adjusted with `Radiation Mesh Mapping
Tolerance` and `Radiation Mesh Mapping Normal Tolerance` (both 0.5 by default).


## Gebhart factors

**Changing emissivity.** If the emissivities, absorptivities and transmissivities are
constants, the factors are computed only once. If any of them is not a constant, the
factors are computed again each time the heat equation is solved, but not at each
nonlinear iteration. If the emissivity depends on temperature, several steady state
iterations are thus needed (`Steady State Max Iterations`), also when the heat
equation is the only one. In transient cases the emissivity otherwise lags behind by
one timestep.

This may be changed with `Update Gebhart Factors`. With `False` the factors are
computed only once, before the temperature is known, and *with emissivity 0.5 where
the emissivity is not a constant*. There is then a warning "Gebhart factors should be
updated for non-constant emissivities!". Another value instead of 0.5 may be given by
`Initial Emissivity` (in the same section as the emissivity) or `Constant Emissivity`
(in the solver section). If the emissivity depends only on coordinates, computing the
factors once with the real values is enough: give `Gebhart Factors Fixed After
Iterations = Integer 1`.

| Keyword | Default | Description |
|---|---|---|
| `Update Gebhart Factors` | True, if the emissivity is not a constant | Compute the factors again each time the heat equation is solved. |
| `Gebhart Factors Fixed After Iterations` | | Stop updating after so many calls of the solver. |
| `Gebhart Factors Fixed Tolerance` | | Stop updating when the steady state change is smaller. |
| `Minimum Gebhart Factor` | 1.0e-20 | Smaller factors are neglected. |
| `Implicit Gebhart Factor Fraction` | | Only the largest factors are included in the matrix, up to this fraction of the total. The rest is treated explicitly. Makes the matrix sparser. |
| `Neglected Gebhart Factor Fraction` | 1.0e-6 | With the previous one, the fraction of the total that is left out completely. |
| `Matrix Topology Fixed` | False | Do not recreate the matrix when the factors change. |
| `Save Gebhart Factors` | False | Write the factors to a file, `Gebhart Factors` in the `Simulation` section gives its name. |

The older spelling `Gebhardt` is a synonym in all these keywords.

**Solution method.** The factors are solved from a dense symmetric system with a
right-hand side for each surface. `Radiation: Linear System Direct Method` selects
the method:

| Value | Description |
|---|---|
| (not given) | `Cholesky`, if more than 10 % of the view factors are nonzero, otherwise `Umfpack`. |
| `Cholesky` | Dense Cholesky factorization (LAPACK), solving the rows in blocks. |
| `Inverse` | Dense Cholesky factorization, and then the inverse matrix. The fastest with one or two MPI tasks. |
| `Umfpack`, `MumpsLocal`, ... | Sparse direct solver, one row at a time. Only for sparse cases. |

If the view factors are not symmetric, e.g. those from some other program, the dense
methods use LU factorization instead.

As an example, the times for 4000 surfaces on a desktop computer (view factors
from a binary file):

| MPI tasks | `Cholesky` | `Inverse` |
|---|---|---|
| 1 | 3.9 s | 2.2 s |
| 2 | 2.8 s | 2.3 s |
| 4 | 2.6 s | 2.8 s |

With the sparse solvers already 2400 surfaces took over 20 s.

With `Radiation: Linear System Solver = Iterative` the factors are solved
iteratively one row at a time. This needs less memory but is much slower. Then the
other `Radiation: Linear System ...` keywords give the method (`CGS` by default),
preconditioning and tolerance.

**Memory.** Each MPI task has all the view factors (12 bytes for each) and the
dense matrix (8 bytes for each pair of surfaces). For 20 000 surfaces these are
about 4.8 GB and 3.2 GB in *each* task.


## Radiators

Radiators are point or line sources with a given power, e.g. lamps. They are given in
a `Body Force` section:

    Body Force 1
      Radiator Coordinates(2,3) = Real \
          0.15 0.15 0.3 \
          0.85 0.85 0.3
      Radiator Power 1 = Real 1.0e4
      Radiator Power 2 = Real 2.0e4
    End

    Boundary Condition 3
      Target Boundaries = 3
      Radiator BC = Logical True
    End

With six coordinates for each row the radiator is a line between the two points. The
powers may depend on e.g. time. Constant powers may also be given by one array,
`Radiator Power(2) = Real 1.0e4 2.0e4`. The surfaces shadow each other as in the
view factors.

- With `Radiator BC` alone, all the radiation that hits the surface is absorbed.
- With also `Radiation = Diffuse Gray`, the surface absorbs according to its
  emissivity, and the reflected part goes on to the other surfaces.
- In spectral radiation also `Radiator Temperature 1`, ... is needed. The absorptivity
  for the radiators may be given separately by `Radiator Absorptivity`.
- If the surfaces do not surround the radiators, give
  `Radiation Boundary Open = Logical True`. Otherwise all the power is assumed to hit
  the surfaces.
- For line radiators in an open enclosure the factors over all directions sum up to pi/4 and not
  to one. Multiply the power by 4/pi to compensate. In closed enclosures the normalization does this.
- Radiators are not available in axisymmetric cases.


## View factors

### When are they computed

The view factors are saved to the file `ViewFactors.dat` in the mesh directory
(radiator factors to `RadiatorFactors.dat`), and **read from there on the next run
if the file exists**. If it does not exist, there is a message (a warning, if the name
of the file was given), and the factors are computed. They are computed again also if the
number of surfaces in the file is not that of the mesh, or if the file is incomplete or in
another format. There is then a warning, and the old file is overwritten.

The files tell also how the factors were computed: the values of the keywords that affect
them, defaults included, and numbers identifying the radiation surfaces (and the radiators).
In the beginning of the run these are compared to the current ones. If there are any
differences, they are listed in warnings and the factors are computed again, for example:

    WARNING:: ViewFactors: The factors in the file are out of date: ./cavity/ViewFactors.dat
    WARNING:: ViewFactors:   Viewfactor Number of Rays: 4 in the file, now 5
    WARNING:: RadiationFactors: Computing the view factors again!

The coordinates are compared with the relative tolerance `View Factors Geometry Tolerance`.
**The old file is overwritten.** If its computation took long, and you do want to use it, give

    Check View Factors = Logical False

This applies to the radiator factors too. The number of surfaces is checked in any case.

What is not checked:

- Files from older versions do not have the information. They are used, with a message.
- The mesh, when it is mapped by `Viewfactor Rigid Mesh Mapping` or `Viewfactor Mapping
  Solver`, or if `Update Factors Geometry = False` is given. ElmerSolver does not have the
  geometry used for the factors then. The keywords are checked.
- The contents of a shadow mesh given with `Viewfactor Surface Shadow Mesh` or `Viewfactor
  Volume Shadow Mesh`. Only its name is.

In these cases, after any changes, remove the file or give

    Compute View Factors = Logical True

(and `Compute Radiator Factors = Logical True`) to compute the factors in any case.

| Keyword | Default | Description |
|---|---|---|
| `Compute View Factors` | False | Compute at the start of the run, even if the file exists. |
| `Check View Factors` | True | Check that the factors in the file were computed with the current keywords and geometry. |
| `Save View Factors` | True | Write the file. False has an effect only when the file is not needed, see [Running in parallel](#running-in-parallel). |
| `Viewfactor Binary Output` | False | Binary file. Much faster to write and read, recommended for large cases. |
| `Viewfactor Single Precision` | False | Halves the size of the values in a binary file. |
| `View Factors` (`Simulation`) | `ViewFactors.dat` | Name of the file. `Radiator Factors` for the radiators. |

If `Viewfactor Binary Output` or `Viewfactor Single Precision` is changed, the old file
cannot be read, and the factors are computed again.

The text file starts with the line `# n surfaces`, followed by lines `# name = value` telling
how the factors were computed. In a binary file these are in the end. For each surface there is then the
number of its nonzero factors, and a line `i j F` for each of them. Files without the first
line, from older versions, can be read too. Older versions cannot read the new text files:
remove the lines starting with `#`, if that is needed.

### Moving geometry

| Keyword | Default | Description |
|---|---|---|
| `Update View Factors` | False | Recompute when the geometry has changed. |
| `Update Radiator Factors` | False | The same for the radiators. |
| `View Factors Geometry Tolerance` | 1.0e-8 | Smallest relative displacement that counts as a change. |
| `View Factors Fixed After Iterations` | | Stop updating after so many calls of the solver. |
| `View Factors Fixed Tolerance` | | Stop updating when the steady state change is smaller. |

### Accuracy

The view factor between two surfaces is integrated numerically, dividing the
surfaces into smaller patches where needed. Shadowing is resolved by casting rays
between the patches. These options are for cartesian 2D and 3D:

| Keyword | Default | Description |
|---|---|---|
| `Viewfactor Area Tolerance` | 0.1 | Patches smaller than this are not divided. This is an *absolute* area. |
| `Viewfactor Relative Area Tolerance` | | Replaces the previous one by the ratio of the patch area to the distance squared. Does not depend on the length unit. |
| `Viewfactor Max Subdivision Levels` | 8 | Limit for the division with the relative tolerance. Each level halves the area. |
| `Viewfactor Factor Tolerance` | 0.01 | Pairs with a smaller view factor are not divided. |
| `Viewfactor Number of Rays` | 1 | Number of rays to test the shadowing between two patches. |
| `Viewfactor Raytrace Tolerance` | 1.0e-5 | Tolerance for the rays hitting a surface. |
| `Viewfactor Closed Form Integration` | False | Integrate over the other surface exactly. More accurate for surfaces close to each other. |
| `Viewfactor Shadowing` | `Ray Casting` | `Clipping` computes the shadows geometrically instead of sampling with rays. Uses the closed form integration, unless that is explicitly set False. |
| `Minimum View Factor` | 1.0e-20 | Smaller factors are neglected. |

Notice the absolute area tolerance: a mesh in meters with elements of some millimeters
is never divided with the default value. Use the relative tolerance, or a value
that fits the size of the elements.

In axisymmetric cases only `Viewfactor Divide` (default 1) controls the
accuracy: the number of divisions of each element.

### Speed

| Keyword | Default | Description |
|---|---|---|
| `Viewfactor Combine Elements` | True in 2D, False in 3D | Combine coplanar elements to larger ones for the shadowing. Useful in 3D cases with flat walls. |
| `Viewfactor Volume Shadow Mesh` | | Name of a coarser mesh used for the shadowing. |
| `Viewfactor Surface Shadow Mesh` | | The same with a surface mesh. |
| `Viewfactor BBox Shadow` | False | Elements on the outer planes of the geometry cannot shadow anything and are left out. True keeps them. |

### Symmetry

If only a part of a symmetric geometry is modelled, the surfaces on the other side of the
symmetry planes must be seen as well. Give the positions of the planes with
`Viewfactor Symmetry x min`, `x max`, `y min`, ..., `z max`, e.g.

    Viewfactor Symmetry x min = Real 0.0

`Viewfactor Symmetry x = Logical True` is the same as the above. The surfaces are
mirrored only for the computation of view factors. With one symmetry plane
`Viewfactor Use Symmetry = Logical True` avoids computing the same factors twice.

### Checking the view factors

In a closed enclosure the view factors of each surface sum up to one. The
log tells what they were before normalization:

    ViewFactors: Viewfactors before manipulation:
    ViewFactors: Minimum row sum:   9.998712E-01
    ViewFactors: Maximum row sum:   1.000094E+00

Always look at these, since normalization hides the errors: after it
the heat balance is right even when the view factors are not. There is a warning
if some sum differs from one by more than `Viewfactor Row Sum Tolerance` (default
0.025).

- Sums somewhat off, often near corners and in narrow gaps: tighten the
  area tolerance, or use `Viewfactor Closed Form Integration`.
- Sums close to zero, or much less than one: the enclosure is not closed, some boundary is
  missing, or the direction of some surface is wrong.


## Running in parallel

    mpirun -np 4 ElmerSolver_mpi case.sif

The view factors are computed with all the MPI tasks and OpenMP threads of
ElmerSolver, each pair of surfaces only once. The result does not depend on their
number. The exceptions are the radiator factors and axisymmetric view factors,
which are computed by one task.

The solver itself often runs best with MPI only. The view factor computation can then
have its own numbers:

| Keyword | Default | Description |
|---|---|---|
| `Viewfactor Number of Threads` | as ElmerSolver | OpenMP threads in each task. |
| `Viewfactor Number of Tasks` | all | MPI tasks that take part. The others wait without using the processor. |

E.g. in a run with 8 tasks on two nodes, 2 tasks with 16 threads would compute the view factors
with

    Viewfactor Number of Tasks = Integer 2
    Viewfactor Number of Threads = Integer 16

This helps only if a task may use that many cores. MPI often binds each task
to one core, in which case there is a warning. With Open MPI use e.g.
`mpirun --bind-to none`.

**Memory.** With iterative radiosity each task has only its own part of the
view factors, also while solving. Then the file is needed only for the next run, and
may be left out with `Save View Factors = Logical False`. This does not apply if
`Viewfactor Number of Tasks` is smaller than the number of tasks.
In the other cases each task finally has all the view factors.

**Convergence.** The iteration may go a bit differently with different numbers of
tasks. With Gebhart factors, the result of a single nonlinear iteration depends on the
number of tasks. The converged results are the same. To compare the norms
between runs, use `Nonlinear System Consistent Norm = Logical True`.


## The programs ViewFactors and Radiators

The factors may also be computed beforehand, e.g. to test the accuracy options:

    ViewFactors case.sif
    Radiators case.sif

They read the same sif file and save the factors where ElmerSolver finds them.
`ViewFactors` runs also in parallel, with any number of tasks and threads. The mesh need not
be partitioned:

    OMP_NUM_THREADS=4 mpirun -np 2 --bind-to none ViewFactors case.sif

ElmerSolver itself starts these programs in one case: if the geometry is mapped
separately for the view factors, i.e. with `Viewfactor Rigid Mesh Mapping = Logical True`
in the radiation solver, or `Viewfactor Mapping Solver = Logical True` in the solver
that moves the mesh.


## Choosing the options

| Case | Suggestion |
|---|---|
| Surfaces radiate only to the surroundings | `Radiation = Idealized` |
| Up to a few thousand surfaces, constant emissivity | Gebhart factors with the defaults, or radiosity |
| More surfaces, or varying emissivity | `Radiosity Model` with `Radiation: Linear System Solver = Iterative` |
| Open enclosure | Gebhart factors with `Radiation Boundary Open` |
| Very many surfaces | As above with MPI, `Viewfactor Binary Output`, and a coarser radiation mesh |


## Test cases

The directory `fem/tests` has examples of most features:

| Test | Shows |
|---|---|
| `radiation`, `radiation2d`, `radiation3d` | Gebhart factors in axisymmetric, 2D and 3D cases |
| `radiation_mixed_black`, `radiation_mixed_black_inverse` | Black and gray surfaces, solution methods |
| `radiation_box_in_box` | Radiosity with a moving geometry and radiators |
| `radiation_box_in_box_twomesh` | Independent mesh for radiation |
| `radiation2d_spectral`, `radiator3d_spectral` | Spectral radiation |
| `radiator3d_box`, `radiator3d_open` | Radiators, closed and open |
| `radiator3d_symm` | Symmetry planes |
| `radiation_varying_emissivity` | Gebhart factors with emissivity depending on coordinates |
| `radiation_viewfactor_relative_area` | Relative area tolerance |
| `radiation_viewfactor_methods` | Integration and shadowing options |
| `radiation_viewfactor_blocking` | Blocking of the view, independent of model size and ray direction |
| `radiation_viewfactor_distributed` | Distributed view factors |
| `radiation_viewfactor_tasks` | Number of tasks and threads |

