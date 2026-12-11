# Credits for the ElmerSolver library (`fem/src`)

Who has done what in the ElmerSolver library, and which third-party work is included. The list of all contributors is in [AUTHORS.md](AUTHORS.md).

## Main contributions

* Juha Ruokolainen — named as author in 110 source files
* Mika Malinen — named as author in 9 source files
* Juhani Kataja — named as author in 6 source files
* Mikko Byckling — named as author in 6 source files
* Peter Råback — named as author in 5 source files
* Mikko Lyly — named as author in 3 source files
* Largest numbers of commits to this part of the code: Peter Råback (2019 commits), Juha Ruokolainen (1185 commits), Mika Malinen (441 commits), Juhani Kataja (139 commits), Eelis Takala (126 commits)

## Where each contributor has worked

The four files with the most commits for each contributor (the 25 contributors with the most commits).

| Contributor | Most changed files |
|---|---|
| Peter Råback | `SolverUtils.F90`, `MeshUtils.F90`, `SOLVER.KEYWORDS`, `Lists.F90` |
| Juha Ruokolainen | `SolverUtils.F90`, `MeshUtils.F90`, `DefUtils.F90`, `Lists.F90` |
| Mika Malinen | `DefUtils.F90`, `SOLVER.KEYWORDS`, `ElementDescription.F90`, `SolverUtils.F90` |
| Juhani Kataja | `CMakeLists.txt`, `Lists.F90`, `DefUtils.F90`, `ElmerSolver.F90` |
| Eelis Takala | `CircuitUtils.F90`, `Types.F90`, `MagnetoDynamicsUtils.F90`, `CMakeLists.txt` |
| Joe Todd (joeatodd) | `MeshPartition.F90`, `MeshUtils.F90`, `MeshRemeshing.F90`, `Lists.F90` |
| Thomas Zwinger | `SolverUtils.F90`, `MeshUtils.F90`, `Lists.F90`, `MaterialModels.F90` |
| Mikko Byckling | `CMakeLists.txt`, `LoadMod.src`, `ElementDescription.F90`, `Types.F90` |
| Markus Mützel | `CMakeLists.txt`, `elmerf90-helper.in.h`, `elmerld.c`, `elmerf90.c` |
| Sami Ilvonen | `CMakeLists.txt`, `Load.c`, `IterSolve.src`, `mpif_stubs.src` |
| Fabien Gillet-Chaulet | `SolverUtils.F90`, `MainUtils.F90`, `SParIterComm.F90`, `SplitFEMUtils.F90` |
| iwheel | `MainUtils.F90`, `CutFEMUtils.F90`, `MeshPartition.F90`, `SplitFEMUtils.F90` |
| Rupert Gladstone | `MeshLoad.F90`, `ElmerSolver.F90`, `Messages.F90`, `ModelDescription.F90` |
| Cheng Gong | `MainUtils.F90`, `SolverUtils.F90`, `TimeIntegrate.F90`, `ElmerSolver.F90` |
| Daniel Reeves | `CMakeLists.txt`, `SolveHypre.c`, `MainUtils.F90`, `Types.F90` |
| Niko Savola | `ElemInfo.F90`, `CRSMatrix.F90`, `LinearAlgebra.F90`, `Walls.F90` |
| Fredrik Robertsen | `NavierStokes.F90` |
| Samuel Cook | `SParIterComm.F90`, `MeshLoad.F90`, `ElmerSolver.F90`, `ModelDescription.F90` |
| luz paz | `MeshUtils.F90`, `SolverUtils.F90`, `ElementDescription.F90`, `ElmerSolver.F90` |
| Sami Rannikko | `SOLVER.KEYWORDS`, `SOLVER_TRAFOTEK.KEYWORDS`, `DefUtils.F90` |
| richb2k (GitHub) | `MeshUtils.F90`, `Load.c`, `SolveHypre.c`, `amgx.c` |
| E. Albiter | `CMakeLists.txt` |
| Mondher Chekki | `Messages.F90`, `Types.F90`, `SParIterComm.F90`, `CMakeLists.txt` |
| Pavel Ponomarev | `MeshUtils.F90` |
| Maximilian Güttinger | `SOLVER.KEYWORDS`, `ElementUtils.F90`, `MatrixScaling.F90`, `ProjectorUtils.F90` |

## Source files and their authors

One row per source file in `fem/src` (not counting `modules/`). Many headers carry only the template author, so the first committer is given as a second source. "(import 2014)" means that the file was part of the first commit of this repository, which carries no information on the real author.

| File | Authors named in the file header | First committer in git |
|---|---|---|
| `ADIOS2Utils.F90` | Juhani Kataja | Juhani Kataja (2026) |
| `Adaptive.F90` | Juha Ruokolainen, Mikko Lyly | (import 2014) |
| `AddrFunc.F90` | — | Mikko Byckling (2014) |
| `BackwardError.F90` | — | (import 2014) |
| `BandMatrix.F90` | Juha Ruokolainen | (import 2014) |
| `BandwidthOptimize.F90` | Juha Ruokolainen | (import 2014) |
| `BlockSolve.F90` | — | (import 2014) |
| `BoundaryConditionUtils.F90` | Juha Ruokolainen, Peter Råback | (AI/build account) (2026) |
| `CPUTime.c` | Juha Ruokolainen | (import 2014) |
| `CRSMatrix.F90` | Juha Ruokolainen | (import 2014) |
| `CircuitUtils.F90` | Eelis Takala, Juha Ruokolainen | Sami Rannikko (2015) |
| `ClusteringMethods.F90` | — | (import 2014) |
| `Constitutive.F90` | — | Juha Ruokolainen (2026) |
| `ContactUtils.F90` | Juha Ruokolainen, Peter Råback | (AI/build account) (2026) |
| `CoordinateSystems.F90` | Juha Ruokolainen | (import 2014) |
| `DefUtils.F90` | Juha Ruokolainen | (import 2014) |
| `Differentials.F90` | Juha Ruokolainen | (import 2014) |
| `DiffuseConvectiveAnisotropic.F90` | Juha Ruokolainen | (import 2014) |
| `DiffuseConvectiveGeneralAnisotropic.F90` | Juha Ruokolainen | (import 2014) |
| `DirectSolve.F90` | Daniel Reeves, Juha Ruokolainen | (import 2014) |
| `EigenSolve.F90` | Juha Ruokolainen | (import 2014) |
| `ElemInfo.F90` | Juha Ruokolainen | (import 2014) |
| `ElementBasis.F90` | Juha Ruokolainen | (AI/build account) (2026) |
| `ElementDescription.F90` | Juha Ruokolainen | (import 2014) |
| `ElementGeometry.F90` | Juha Ruokolainen | (AI/build account) (2026) |
| `ElementUtils.F90` | Juha Ruokolainen | (import 2014) |
| `ElmerSolver.F90` | Juha Ruokolainen | (import 2014) |
| `ExchangeCorrelations.F90` | — | (import 2014) |
| `Feti.F90` | Juha Ruokolainen | (import 2014) |
| `FreeSurface.F90` | Juha Ruokolainen | (import 2014) |
| `GFortranLocaleFix.c` | — | Juha Ruokolainen (2026) |
| `GeneralUtils.F90` | Juha Ruokolainen | (import 2014) |
| `GeometryFitting.F90` | Juha Ruokolainen | Peter Råback (2026) |
| `H1Basis.F90` | Juha Ruokolainen, Mikko Byckling | Mikko Byckling (2016) |
| `HashTable.F90` | Juha Ruokolainen | (import 2014) |
| `Integration.F90` | Juha Ruokolainen | (import 2014) |
| `InterpVarToVar.F90` | Joe Todd (joeatodd) | Joe Todd (joeatodd) (2017) |
| `InterpolateMeshToMesh.F90` | Joe Todd (joeatodd), Juha Ruokolainen, Mika Malinen | (import 2014) |
| `Interpolation.F90` | Juha Ruokolainen, Ville Savolainen | (import 2014) |
| `IpFieldInterface.F90` | — | Juha Ruokolainen (2026) |
| `IterSolve.F90` | Juha Ruokolainen | (import 2014) |
| `IterativeMethods.F90` | Juha Ruokolainen, Mika Malinen | (import 2014) |
| `LinearAlgebra.F90` | Juha Ruokolainen | (import 2014) |
| `LinearForms.F90` | Mikko Byckling | Mikko Byckling (2016) |
| `ListMatrix.F90` | — | (import 2014) |
| `ListMatrixArray.F90` | Mikko Byckling | Mikko Byckling (2017) |
| `Lists.F90` | Juha Ruokolainen | (import 2014) |
| `Load.c` | Juha Ruokolainen | (import 2014) |
| `LoadMod.F90` | Mikko Byckling | (import 2014) |
| `Lua.F90` | Juhani Kataja | Juhani Kataja (2018) |
| `LumpingUtils.F90` | Juha Ruokolainen | Peter Råback (2023) |
| `MGPrec.F90` | — | (import 2014) |
| `MagnetoDynamicsUtils.F90` | — | Eelis Takala (2015) |
| `MainUtils.F90` | Juha Ruokolainen, Ville Savolainen | (import 2014) |
| `MaterialModels.F90` | Juha Ruokolainen, Thomas Zwinger | (import 2014) |
| `MatrixAssembly.F90` | Juha Ruokolainen | Peter Råback (2022) |
| `MatrixScaling.F90` | Juha Ruokolainen, Peter Råback | (AI/build account) (2026) |
| `MeshAllocations.F90` | Juha Ruokolainen | Peter Råback (2026) |
| `MeshBasics.F90` | Juha Ruokolainen | (AI/build account) (2026) |
| `MeshExtrusion.F90` | Juha Ruokolainen, Peter Råback | (AI/build account) (2026) |
| `MeshGenerate.F90` | Juha Ruokolainen, Mikko Lyly | Peter Råback (2023) |
| `MeshGraph.F90` | Juha Ruokolainen | (AI/build account) (2026) |
| `MeshIO.F90` | Juha Ruokolainen, Peter Råback | (AI/build account) (2026) |
| `MeshLoad.F90` | Juha Ruokolainen | (AI/build account) (2026) |
| `MeshPartition.F90` | Juha Ruokolainen | Joe Todd (joeatodd) (2018) |
| `MeshRemeshing.F90` | Joe Todd (joeatodd) | Joe Todd (joeatodd) (2018) |
| `MeshSplit.F90` | Juha Ruokolainen | (AI/build account) (2026) |
| `MeshTagging.F90` | Juha Ruokolainen | (AI/build account) (2026) |
| `MeshTransform.F90` | Juha Ruokolainen | (AI/build account) (2026) |
| `MeshUtils.F90` | — | (import 2014) |
| `Messages.F90` | Juha Ruokolainen | (import 2014) |
| `ModelDescription.F90` | Juha Ruokolainen | (import 2014) |
| `ModelLumping.F90` | — | Juha Ruokolainen (2026) |
| `MortarUtils.F90` | Juha Ruokolainen | Peter Råback (2026) |
| `Multigrid.F90` | Juha Ruokolainen | (import 2014) |
| `NavierStokes.F90` | Juha Ruokolainen | (import 2014) |
| `NavierStokesCylindrical.F90` | Juha Ruokolainen | (import 2014) |
| `NavierStokesGeneral.F90` | Juha Ruokolainen | (import 2014) |
| `OptimizationUtils.F90` | — | Peter Råback (2022) |
| `PElementBase.F90` | Juha Ruokolainen, Mikko Byckling | (import 2014) |
| `PElementMaps.F90` | Juha Ruokolainen, Mikko Byckling | (import 2014) |
| `PElementVisual.F90` | — | Juha Ruokolainen (2026) |
| `ParallelEigenSolve.F90` | Juha Ruokolainen | (import 2014) |
| `ParallelUtils.F90` | Juha Ruokolainen | (import 2014) |
| `ParticleUtils.F90` | Juha Ruokolainen | (import 2014) |
| `PermonInterface.F90` | — | Daniel Reeves (2026) |
| `PowellOptBobyqa.F90` | — | Peter Råback (2022) |
| `PowellOptNewuoa.F90` | — | Peter Råback (2022) |
| `ProjectorUtils.F90` | Juha Ruokolainen | (AI/build account) (2026) |
| `Radiation.F90` | Juha Ruokolainen | (import 2014) |
| `RadiationFactors.F90` | Juha Ruokolainen | (import 2014) |
| `Radiators.F90` | Juha Ruokolainen | (import 2014) |
| `ResultToPost.F90` | Juha Ruokolainen | (import 2014) |
| `ResultToResult.F90` | Juha Ruokolainen, Ville Savolainen | (import 2014) |
| `SParIterComm.F90` | Juha Ruokolainen, Mika Malinen | (import 2014) |
| `SParIterGlobals.F90` | Juha Ruokolainen, Mika Malinen | (import 2014) |
| `SParIterPrecond.F90` | Juha Ruokolainen, Mika Malinen | (import 2014) |
| `SParIterSolver.F90` | Juha Ruokolainen, Mika Malinen | (import 2014) |
| `SaveUtils.F90` | Juha Ruokolainen | Peter Råback (2020) |
| `Smoothers.F90` | Juha Ruokolainen | (import 2014) |
| `SolidMechanicsUtils.F90` | Mika Malinen, Mikko Lyly | Mika Malinen (2019) |
| `SolveBand.F90` | Juha Ruokolainen | (import 2014) |
| `SolveCUDSS.c` | — | Daniel Reeves (2026) |
| `SolveCore.F90` | Juha Ruokolainen | (AI/build account) (2026) |
| `SolveHypre.c` | Jonas Thies, Juha Ruokolainen, Mika Malinen, Thomas Zwinger | (import 2014) |
| `SolveSBand.F90` | Juha Ruokolainen | (import 2014) |
| `SolveSuperLU.c` | — | (import 2014) |
| `Solver.F90` | — | (import 2014) |
| `SolverActivate_x.F90` | — | (import 2014) |
| `SolverBasics.F90` | Juha Ruokolainen | (AI/build account) (2026) |
| `SolverUtils.F90` | — | (import 2014) |
| `SplitFEMUtils.F90` | Juha Ruokolainen | Peter Råback (2025) |
| `Stress.F90` | Juha Ruokolainen | (import 2014) |
| `StressGeneral.F90` | Juha Ruokolainen | (import 2014) |
| `TimeIntegrate.F90` | Juha Ruokolainen | (import 2014) |
| `Types.F90` | Juha Ruokolainen, Mika Malinen | (import 2014) |
| `VankaCreate.F90` | Juha Ruokolainen | (import 2014) |
| `VectorHelmholtzUtils.F90` | — | Peter Råback (2026) |
| `ViewFactors.F90` | Juha Ruokolainen | (import 2014) |
| `ViewUtils.F90` | Juha Ruokolainen | Peter Råback (2026) |
| `Walls.F90` | Juha Ruokolainen | (import 2014) |
| `ZirkaHysteresis.F90` | Juhani Kataja | Juhani Kataja (2018) |
| `amgx.c` | — | Juha Ruokolainen (2019) |
| `binio/binio.c` | — | (import 2014) |
| `binio/biniomod.f90` | — | (import 2014) |
| `cholmod.c` | — | (import 2014) |
| `elmer_lua_iface.c` | Juhani Kataja | Juhani Kataja (2018) |
| `elmer_lua_iface.h` | Juhani Kataja | (import 2014) |
| `elmerf90-helper.in.h` | — | Markus Mützel (2026) |
| `elmerf90.c` | — | Juha Ruokolainen (2026) |
| `elmerld.c` | — | Juha Ruokolainen (2026) |
| `f_stubs.c` | — | (import 2014) |
| `fft.c` | — | (import 2014) |
| `fft_test.c` | — | (AI/build account) (2026) |
| `lua-scripts/defaults.lua` | Juhani Kataja | Juhani Kataja (2018) |
| `minpack.F90` | — | Peter Råback (2022) |
| `minpack_kinds.F90` | — | Peter Råback (2022) |
| `mpif_stub.h` | — | (import 2014) |
| `mpif_stubs.F90` | — | Sami Ilvonen (2014) |
| `mprgp_permon.c` | — | Daniel Reeves (2026) |
| `rocalution.cpp` | — | Juha Ruokolainen (2024) |
| `solve_cmplx.F90` | — | (import 2014) |
| `solve_real.F90` | — | (import 2014) |
| `umf4_f77wrapper.c` | — | (import 2014) |
| `view3d/16node_quad.c` | Juha Ruokolainen | (import 2014) |
| `view3d/2d_4node.c` | Juha Ruokolainen | (import 2014) |
| `view3d/BiCubicUtil.c` | Juha Ruokolainen | (import 2014) |
| `view3d/BiLinearUtil.c` | Juha Ruokolainen | (import 2014) |
| `view3d/BiQuadraticUtil.c` | Juha Ruokolainen | (import 2014) |
| `view3d/ClipShadow.c` | Juha Ruokolainen | Juha Ruokolainen (2026) |
| `view3d/ContourInteg.c` | Juha Ruokolainen | Juha Ruokolainen (2026) |
| `view3d/Ipoints.h` | — | Peter Råback (2026) |
| `view3d/LUDecomp.c` | Juha Ruokolainen | (import 2014) |
| `view3d/LineUtil.c` | Juha Ruokolainen | (import 2014) |
| `view3d/LinearSolve.c` | Juha Ruokolainen | (import 2014) |
| `view3d/LinearSolveConjGrad.c` | Juha Ruokolainen | (import 2014) |
| `view3d/LinearSolveGaussSeidel.c` | Juha Ruokolainen | (import 2014) |
| `view3d/LinearSolveJacob.c` | Juha Ruokolainen | (import 2014) |
| `view3d/RayTrace.c` | Juha Ruokolainen | (import 2014) |
| `view3d/ShaftCull.c` | Juha Ruokolainen | Juha Ruokolainen (2026) |
| `view3d/TestModel.c` | Juha Ruokolainen | (import 2014) |
| `view3d/TriangleUtil.c` | Juha Ruokolainen | (import 2014) |
| `view3d/VectorUtil.c` | Juha Ruokolainen | (import 2014) |
| `view3d/ViewFactors.c` | Juha Ruokolainen | (import 2014) |
| `view3d/ViewFactors.h` | Juha Ruokolainen | (import 2014) |
| `view3d/second.c` | Juha Ruokolainen | (import 2014) |
| `viewaxis/viewfact.cpp` | — | (import 2014) |
| `viewaxis/viewfact.h` | — | (import 2014) |

## Third-party code and courtesy notes
* **BOBYQA and NEWUOA** (`PowellOptBobyqa.F90`, `PowellOptNewuoa.F90`) — derivative-free optimizers by M.J.D. Powell (2004/2009), refactored to modern Fortran by Jacob Williams (2015). Powell's note: "There are no restrictions on or charges for the use of the software."
* **MINPACK** (`minpack.F90`, `minpack_kinds.F90`) — Argonne National Laboratory, MINPACK project (1980): Burton S. Garbow, Kenneth E. Hillstrom, Jorge J. Moré; modernized by Jacob Williams (2021).
* **UMFPACK, CHOLMOD, SuiteSparseQR** — direct solver interfaces (`DirectSolve.F90`) to libraries that are, in the words of the source, "courtesy of University of Florida" (the SuiteSparse libraries).
* **`ParticleUtils.F90`** — a subroutine contributed by Emilie Marchandise.
* **`Walls.F90`** — wall boundary conditions of the k-epsilon model, with Jari Hämäläinen (VTT Energy) named as author.
* **`view3d/`** — view factor computation; the file headers name Juha Ruokolainen (CSC), 1995–1997.
* **`binio/`** — binary I/O library of Elmer (2006, CSC).
* **`elmer_lua_iface.h`, `lua-scripts/`** — Lua interface by Juhani Kataja; the Lua language itself is a third-party project.
