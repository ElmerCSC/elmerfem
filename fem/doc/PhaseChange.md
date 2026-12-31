# Phase change in ElmerSolver

Melting and solidification release or absorb latent heat at the interface between the
solid and the liquid. There are two ways to model this:

| | Fixed mesh (enthalpy) | Moving mesh (interface tracking) |
|---|---|---|
| Solver | `HeatSolve` alone | `HeatSolve`, `LagrangianPhaseChange` and `MeshSolve` |
| Interface | Somewhere inside the elements, spread over a temperature interval | A sharp internal boundary of the mesh |
| Latent heat | Effective heat capacity | Boundary condition at the interface |
| Shape of the interface | Free, may appear, split and vanish | One surface, that moves mostly in one coordinate direction |
| Good for | Melting and freezing of arbitrary shape, alloys with a melting interval | Crystal growth and other cases where the interface itself is the result |

This document describes how to set up both, the algorithms and all the keywords.


## Fixed mesh: the enthalpy method

### Minimal setup

The enthalpy as a function of temperature is given in the material, and the model in the
equation (or in the material):

    Equation 1
      Active Solvers(1) = 1
      Phase Change Model = String "Enthalpy Gradient"
    End

    Material 1
      Density = 1.0
      Heat Conductivity = 1.0
      Enthalpy = Variable Temperature
        Real
          0.0     0.0
          0.45  100.0
          0.55  900.0
          1.0  1000.0
        End
    End

    Solver 1
      Equation = Heat Equation
      Procedure = "HeatSolve" "HeatSolver"
      Variable = Temperature

      Nonlinear System Max Iterations = 100
      Nonlinear System Convergence Tolerance = 1.0e-6
      Nonlinear System Relaxation Factor = 0.5

      Linear System Solver = Direct
      Linear System Direct Method = umfpack
    End

Here the melting takes place between 0.45 and 0.55.

**Do not count the heat capacity twice.** The capacity from the enthalpy is *added* to
density times `Heat Capacity`. Either the enthalpy includes also the sensible heat and there
is no `Heat Capacity`, as above, or `Heat Capacity` is given and the enthalpy has only the
latent heat.

**The interval must be finite.** A pure material melts at one temperature, but here the
enthalpy must rise over some interval. A narrow interval is more accurate in principle,
but needs smaller elements and timesteps, and converges worse. The temperature should
not change much more than the width of the interval over one element at the interface.

### The models

`Phase Change Model` tells how the effective capacity is computed from the enthalpy H:

| Model | Old name | Added capacity |
|---|---|---|
| `Enthalpy Derivative` | `Spatial 1` | dH/dT at the nodes, from the enthalpy curve |
| `Enthalpy Gradient` | `Spatial 2` | \|grad H\| / \|grad T\| at the integration points |
| `Temporal` | | (H - H_prev) / (T - T_prev) at the nodes, from the change over the timestep |
| `None` | | nothing |

The old names still work.

- **`Enthalpy Gradient`** is the best first choice. It notices the interface inside an
  element even if none of the nodes is in the melting interval. If the temperature of
  the element is constant, dH/dT is used.
- **`Enthalpy Derivative`** misses latent heat when a node goes over the interval
  between two iterations. It is suitable for wide intervals and small timesteps.
- **`Temporal`** takes the heat of the timestep into account also when a node goes over the whole
  interval, but may have difficulties to converge. It is only for transient cases.

As an example, the error of the heat balance (%) in 1D melting that has an exact solution,
with 200 elements and 10 / 40 / 160 timesteps. `Check Latent Heat Release` was not used:

| Model | Interval 0.02 | Interval 0.1 |
|---|---|---|
| `Enthalpy Derivative` | 36 / 52 / 8 | 2.2 / 0.2 / -0.5 |
| `Enthalpy Gradient` | 6.2 / 3.7 / 3.4 | 1.8 / 0.6 / 0.2 |
| `Temporal` | -2.5 / -3.4 / -2.2 | -1.9 / -0.9 / -0.7 |

Only `Enthalpy Gradient` converged on all timesteps. These are results of one case and
only give an idea of the differences.

### Limiting the timestep

With `Check Latent Heat Release` the solver checks that no node jumps in one step
from below the melting interval to above it, or the other way. If that happens, the temperature
returns to the start of the step. Then the timestep is halved, and the rest is
computed with more substeps. In steady state the relaxation factor is halved instead.
The substeps are internal to the heat equation.

    Equation 1
      Phase Change Model = String "Enthalpy Gradient"
      Check Latent Heat Release = Logical True
    End

    Material 1
      Phase Change Intervals(2,1) = Real 0.45 0.55
    End

For the check the model must be in the equation, not only in the material. The rejected
iterations are included in `Nonlinear System Max Iterations`, so it should be large enough.

### Keywords

| Keyword | Section | Type | Description |
|---|---|---|---|
| `Phase Change Model` | Equation or Material | String | The model, see above. The equation has the priority. |
| `Enthalpy` | Material | Real | Enthalpy per volume as a function of temperature. |
| `Specific Enthalpy` | Material | Real | Enthalpy per mass. If given, used instead of the above, and multiplied by `Density`. |
| `Effective Heat Capacity` | Material | Real | Capacity per volume. Used instead of dH/dT by `Enthalpy Derivative`, and by `Temporal` where the temperature does not change. |
| `Enthalpy Temperature Differential` | Material | Real | Temperature difference for dH/dT when the enthalpy is a function, not a table. Default 0.001. |
| `Enthalpy Fraction` | Material | Real | Multiplies the added capacity. Not used by `Enthalpy Gradient`. |
| `Check Latent Heat Release` | Equation | Logical | Divide the timestep when needed. |
| `Phase Change Intervals` | Material | Real | Array (2,n) of the melting intervals, needed by the check. |


## Moving mesh: tracking the interface

The interface is an internal boundary of the mesh between a solid and a liquid body. Two
conditions hold there: the temperature is the melting point, and the jump of the heat
flux is consumed by the latent heat,

    rho L (v.n) = [k dT/dn]

One of them is a boundary condition of the heat equation. The other one is used
by `LagrangianPhaseChange` to find the position of the interface. `Interface Update` tells which:

| | `Isotherm` | `Flux` |
|---|---|---|
| At the interface the heat equation has | the latent heat flux | T = T_melt |
| The interface moves | to where T = T_melt | with the velocity given by the jump of the heat flux |
| Steady state | yes (default) | no |
| Transient | yes | yes (default) |
| Dimensions | 2D, axisymmetric, 3D | 2D, axisymmetric, 3D |

The solver computes only the displacement of the interface. `MeshSolve` then
deforms the rest of the mesh. There is no remeshing: if the interface moves
far, the elements get distorted.

### Common setup

Three solvers are needed, and a body for the interface:

    Body 1
      Name = "solid"
      Equation = 1
      Material = 1
      Initial Condition = 1
    End

    Body 2
      Name = "melt"
      Equation = 1
      Material = 2
      Initial Condition = 1
    End

    Body 3
      Name = "interface"
      Equation = 2
      Material = 1
    End

    Equation 1
      Active Solvers(2) = 1 2
      Convection = Constant
    End

    Equation 2
      Active Solvers(1) = 3
    End

    Material 1
      Solid = Logical True
      Density = 1.0
      Heat Capacity = 1.0
      Heat Conductivity = 1.0
      Melting Point = Real 0.0
      Latent Heat = Real 1.0
      Youngs Modulus = 1.0
      Poisson Ratio = 0.0
      Convection Velocity 2 = Real 0.0
    End

    Material 2
      Liquid = Logical True
      Density = 1.0
      Heat Capacity = 1.0
      Heat Conductivity = 0.5
      Youngs Modulus = 1.0
      Poisson Ratio = 0.0
      Convection Velocity 2 = Real 0.0
    End

    Solver 1
      Equation = Mesh Update
      Procedure = "MeshSolve" "MeshSolver"
      Variable = -dofs 2 Mesh Update
      Linear System Solver = Direct
      Linear System Direct Method = umfpack
      Steady State Convergence Tolerance = 1.0e-6
    End

    Solver 2
      Equation = Heat Equation
      Procedure = "HeatSolve" "HeatSolver"
      Variable = Temperature
      Nonlinear System Max Iterations = 1
      Linear System Solver = Direct
      Linear System Direct Method = umfpack
      Steady State Convergence Tolerance = 1.0e-6
    End

- **Material of the interface.** The body of the interface has the material of the solid. `Latent Heat`
  and the pull velocity are read from it.
- **`Solid` and `Liquid`** tell which side is which. The elastic parameters are only for the
  deformation of the mesh.
- **`Convection`** is needed in transient cases even when nothing flows. The heat equation
  accounts for the velocity of the mesh only with `Convection = Constant` or `Computed`.
  Without it the temperature is carried along with the mesh, and the result is wrong. The solver
  warns about this.
- **The mesh velocity** is computed by `MeshSolve` by default. Do not turn it off.
- **`Normal Target Body`** in the boundary condition of the interface should be the solid. It sets
  the sign of the latent heat flux.
- **On the other boundaries** set `Mesh Update` to zero, at least in the normal direction.

### Transient: isotherm

    Simulation
      Coordinate System = Cartesian 2D
      Simulation Type = Transient
      Timestepping Method = "bdf"
      BDF Order = 1
      Timestep Sizes = 0.01
      Timestep Intervals = 5
      Steady State Max Iterations = 10
    End

    Solver 3
      Equation = Phase Surface
      Procedure = "LagrangianPhaseChange" "LagrangianPhaseChange"
      Variable = PhaseSurface
      Interface Update = String "Isotherm"
      Steady State Convergence Tolerance = 1.0e-6
    End

    Boundary Condition 1
      Name = "interface"
      Target Boundaries = 1
      Body Id = 3
      Normal Target Body = Integer 1
      Mesh Update 1 = 0
      Mesh Update 2 = Equals PhaseSurface
    End

There is no temperature condition at the interface, and no keyword for the latent heat:
the solver adds it to the heat equation itself. Several iterations are needed in each
timestep (`Steady State Max Iterations`), typically 3 to 5.

### Transient: flux

Compared to the above, only the update and the temperature of the interface change. This
solver has a matrix, so it needs a linear solver:

    Solver 3
      Equation = Phase Surface
      Procedure = "LagrangianPhaseChange" "LagrangianPhaseChange"
      Variable = PhaseSurface
      Interface Update = String "Flux"
      Linear System Solver = Direct
      Linear System Direct Method = umfpack
      Steady State Convergence Tolerance = 1.0e-6
    End

    Boundary Condition 1
      Name = "interface"
      Target Boundaries = 1
      Body Id = 3
      Normal Target Body = Integer 1
      Temperature = 0.0
      Mesh Update 1 = 0
      Mesh Update 2 = Equals PhaseSurface
    End

The heat flux may be computed in two ways:

- **From the temperature gradients** of the elements at both sides, the default.
- **From the nodal loads** of the heat equation: `Use Nodal Loads = Logical True`
  and `Nodal Loads Negative = Logical True` here, and `Calculate Loads = Logical True`
  in the heat equation. The loads are consistent with the heat equation and more accurate
  than the gradients, see [Which one to choose](#which-one-to-choose). The iteration within the timestep
  often oscillates without relaxation: use e.g. `Velocity Relaxation Factor = Real 0.5`, or a smaller one for large timesteps, and check
  that the coupled iteration converges.

### Steady state

In steady state the interface stays in place while the material goes through it. This is the case in e.g.
Czochralski and Bridgman growth in the coordinates of the interface. The latent heat then comes
from the pulling, and it is given by the function `MeltingHeat`:

    Material 1
      Convection Velocity 2 = Real 0.5
    End

    Material 2
      Convection Velocity 2 = Real 0.5
    End

    Solver 3
      Equation = Phase Surface
      Procedure = "LagrangianPhaseChange" "LagrangianPhaseChange"
      Variable = PhaseSurface
      Interface Update = String "Isotherm"
      Nonlinear System Relaxation Factor = 1.0
      Steady State Convergence Tolerance = 1.0e-6
    End

    Boundary Condition 1
      Name = "interface"
      Target Boundaries = 1
      Body Id = 3
      Normal Target Body = Integer 1
      Heat Flux = Variable Coordinate 1
        Real Procedure "LagrangianPhaseChange" "MeltingHeat"
      Mesh Update 1 = 0
      Mesh Update 2 = Equals PhaseSurface
    End

`MeltingHeat` is rho L (v.n), where v is `Convection Velocity i` of the material of the
interface. If the values `res: Pull Velocity i` exist in the simulation section, they are used instead.
Pulling may be combined with a transient isotherm update: `MeltingHeat` accounts for the
pulling and the solver for the movement of the interface.

### How the isotherm update works

**Steady state.** The heat equation is solved with the current interface, and the interface
is moved to the melting point isotherm:

- **Contour**, the default in 2D and axisymmetric cases: the isotherm is searched from the elements as line segments.
- **Gradient**, always in 3D, elsewhere with `Isotherm From Gradient`: the distance is
  (T_melt - T) / (dT/ds) with the gradient on the side where the node moves. If a node would go
  further than the next element, the isotherm is searched along the normal coordinate.
- **Secant**: when close to the solution, the change of the temperature in the previous move
  tells how much to move next. It is activated by `Nonlinear System Newton After Iterations` or
  `Nonlinear System Newton After Tolerance`, and may greatly speed up the final convergence.

`Lumped Acceleration` keywords estimate one common factor for all nodes from the convergence
history.

If the iteration does not converge, use relaxation (`Nonlinear System Relaxation Factor`).
With very strong heating from the sides the steady state iteration may not converge with any
of these methods.

**Transient.** The latent heat of the moving interface must be included, but its velocity is known
only after the interface has moved. Just taking the velocity from the previous iteration would
be unstable with small timesteps. Therefore the solver sets a condition in which
the released heat depends on the temperature:

    -k dT/dn = C (T - T_ext),   C = rho L / (dt |g|),   T_ext = T_melt + g (s - s0)

where g = dT/ds is the slope of the temperature at the interface, s its position and s0 the position
at the start of the timestep. After solving the temperature the interface is moved by
(T_melt - T)/g. The released heat then always corresponds to the movement. When
converged T = T_melt, and the result does not depend on g.

For this the solver sets `Heat Transfer Coefficient` and `External Temperature` of
the interface, so they may not be given there by the user. The secant method and lumped acceleration are not
used. The method is of first order in time also when the heat equation is of the second order.

### How the flux update works

1. The heat equation is solved with T = T_melt at the interface.
2. The velocity of the interface in the normal coordinate is solved from rho L (v.n) = [k dT/dn].
3. The displacement is integrated over the timestep.

Both the velocity and the displacement may be smoothed. The smoothing factors have the dimension of
length squared, so the smoothing length is about their square root. Smoothing should be
clearly shorter than the details of the interface.

### Which one to choose

The movement of the interface in the test `PhaseChangeStefan`, i.e. freezing with an exact
solution, had the following errors when the mesh and timestep were refined together:

| Elements in solid + melt | Timestep | `Isotherm` | `Flux`, gradients | `Flux`, nodal loads |
|---|---|---|---|---|
| 10 + 20 | 0.02 | -2.1 % | 1.1 % | -2.1 % |
| 20 + 40 | 0.005 | -0.55 % | 1.0 % | -0.55 % |
| 40 + 80 | 0.00125 | -0.14 % | 0.6 % | -0.14 % |

The isotherm and the nodal loads give the same result, as both have the heat balance of the finite
element equation. The loads needed `Velocity Relaxation Factor` 0.3 with the largest timestep and 0.5 with the others.

- **Steady state**: `Isotherm` is the only possibility.
- **Transient**: `Isotherm` is accurate and converges in a few iterations also with large timesteps.
  `Flux` has the smoothing and pull rate control for transient crystal growth, and with the gradients
  works also with one iteration in a timestep.

### Solver keywords

Many of these are not known by the sif parser, so always give the type.

**General**

| Keyword | Type | Default | Description |
|---|---|---|---|
| `Interface Update` | String | see above | `Isotherm` or `Flux`. |
| `Variable` | | | Displacement of the interface in the normal coordinate. |
| `Surface Variable` | String | `Surface` | Name of the displacement, if the solver has no variable of its own. |
| `Phase Change Variable` | String | `Temperature` | The temperature. |
| `Normal Direction` | Integer | thinnest direction | The coordinate in which the interface moves. |
| `Passive Steps` | Integer | 0 | Keep the interface fixed on so many first visits of the solver. |
| `Triple Point Fixed` | Logical | False | 2D: keep the outer end of the interface in place. In `Isotherm` its temperature is then used as the melting point, in `Flux` the pull velocity is adjusted. |

**Isotherm**

| Keyword | Type | Default | Description |
|---|---|---|---|
| `Nonlinear System Relaxation Factor` | Real | 1 | Relaxation of the movement. |
| `Isotherm From Gradient` | Logical | False | Use the gradient also in 2D. |
| `Moving Interface Latent Heat` | Logical | True | Transient: include the latent heat of the moving interface. |
| `Nonlinear System Newton After Iterations` | Integer | | Steady state: use the secant method after so many visits. |
| `Nonlinear System Newton After Tolerance` | Real | | The same when the relative change is smaller than this. |
| `Lumped Acceleration After Iterations` | Integer | | Steady state: use the common acceleration factor. |
| `Lumped Acceleration Mode` | Integer | 0 | From the change of position (0), temperature difference (1), or their absolute values (2 and 3). |
| `Lumped Acceleration Limiter` | Real | 100 | The factor changes at most by this ratio at a time. |
| `Internal Mesh Movement` | Logical | False | Move also the mesh here, without `MeshSolve`. Only for simple 2D geometries where the interface moves in y. Not in parallel. |
| `Save Isotherm` | Logical | False | Save the contour to `isotherm.dat`. |

**Flux**

| Keyword | Type | Default | Description |
|---|---|---|---|
| `Use Nodal Loads` | Logical | False | Heat flux from the loads of the heat equation. |
| `Nodal Loads Negative` | Logical | False | Change the sign of the loads. Needed with the loads of `HeatSolve`. |
| `Loads Relaxation Factor` | Real | | Weight of the current loads, the rest is from the previous timestep. |
| `Use First Loads` | Logical | False | Take the rest from the first iteration of this timestep instead. |
| `Velocity Relaxation Factor` | Real | 1 | Relaxation of the velocity. |
| `Velocity Smoothing Factor` | Real | 0 | Smoothing of the velocity. |
| `Surface Smoothing Factor` | Real | 0 | Smoothing of the displacement. |
| `Normal Variable` | String | `Normals` | Field used for the normals, if it exists. |
| `Transient SpeedUp` | Real | 1 | Multiplies the movement, to reach the steady state faster. |
| `Pull Rate Control` | Logical | False | 2D: choose the pull velocity so that the outer end of the interface stays in place. |

`Pull Rate Control` makes the global variables `pull velocity` and `pull position`.

### Keywords in other sections

| Keyword | Section | Type | Description |
|---|---|---|---|
| `Melting Point` | Material | Real | The first one found is used. |
| `Latent Heat` | Material | Real | Per mass, in the material of the interface. |
| `Density` | Material | Real | That of the solid. |
| `Solid`, `Liquid` | Material | Logical | Which side is which. Exactly one side must be solid with `Flux`. |
| `Convection Velocity i` | Material | Real | The pull velocity. |
| `Convection` | Equation | String | `Constant` or `Computed`, see above. |
| `Normal Target Body` | BC | Integer | The solid body. |
| `Phase Change` | BC | Logical | With `Isotherm`: an alternative way to tell where the interface is. |
| `Phase Change Side` | BC | Logical | The edge of the interface, that is not smoothed. For 3D, in 2D it is known. |
| `Pull Boundary` | BC | Logical | With `Pull Rate Control`: boundary used to find the pulled length. Not in parallel. |

### Interface condition without the solver

`HeatSolve` has also a boundary condition for an interface that moves with a known velocity. It
adds the heat flux rho L (v.n):

    Boundary Condition 1
      Phase Change = Logical True
      Phase Velocity 1 = Real 0.0
      Phase Velocity 2 = Real 0.1
      Normal Target Body = Integer 1
    End


## Running in parallel

Both approaches work in parallel. In the moving mesh approach the interface may be divided
between the partitions in any way, also so that the solid and the liquid are in different partitions.

ElmerGrid keeps by default the elements at both sides of an internal boundary in the same partition. If
this is turned off by `-partnobcoptim`, halo elements are needed:

    ElmerGrid 2 2 mesh -partition 2 1 1 -partnobcoptim -halo

Otherwise the solver stops with a message that some elements are in two partitions.

To compare the norms between runs, use `Nonlinear System Consistent Norm = Logical True`.


## When something goes wrong

| Symptom | Likely reason |
|---|---|
| The front is too fast in a transient case | Latent heat is missing: `Latent Heat` in the material of the interface, or `Moving Interface Latent Heat` is off, as it is by default in the old `SteadyPhaseChange`. Too large timesteps in the enthalpy method. |
| The front is clearly off, and there is a warning on the velocity of the mesh | `Convection` is missing in the equation of the solid and the liquid |
| "Isotherm is empty" | The melting point is not between the temperatures. Check the boundary conditions, use relaxation or `Passive Steps`. |
| The isotherm update stops as the temperature is fixed | Remove the temperature condition of the interface, or use `Flux` |
| Steady state goes to the wrong direction | `Normal Target Body` is not the solid |
| The enthalpy method does not converge | Widen the melting interval, use relaxation, smaller timesteps or `Check Latent Heat Release` |
| Mesh tangles | The first moves are too large, use relaxation |


## Old solvers

| Old | Now |
|---|---|
| `SteadyPhaseChange` | Works, the same as `Interface Update = Isotherm`. In transient simulation it has by default only the latent heat of the pulling, as before. |
| `TransientPhaseChange` | Works, the same as `Interface Update = Flux`. |
| `PhaseChangeSolve` | Stops with an error message. The keywords `Lumped Newton` are now `Lumped Acceleration`. The averaging of temperature and velocity, and the automatic transition from steady to transient, no longer exist. |


## Test cases

The directory `fem/tests` has examples of most features:

| Test | Shows |
|---|---|
| `PhaseChange`, `PhaseChangeB` | Enthalpy method with `Check Latent Heat Release` |
| `PhaseChangeTemporal` | The model `Temporal` |
| `PhaseChangeParallel` | Enthalpy method in parallel |
| `PhaseChange2`, `PhaseChangeNewton` | Steady state with the isotherm, contour and secant |
| `PhaseChange3D`, `PhaseChangeIsothermParallel` | Steady state in 3D, and in parallel |
| `PhaseChangeStefan` | Transient isotherm update, freezing with an exact solution |
| `PhaseChange3`, `PhaseChangeFlux` | Flux update with the gradients |
| `PhaseChange4`, `PhaseChangeFluxParallel` | Flux update with the nodal loads, and in parallel |
