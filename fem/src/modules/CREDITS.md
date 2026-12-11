# Credits for the Elmer solver modules (`fem/src/modules`)

Who has done what in the solver modules, and which third-party work is included. The list of all contributors is in [AUTHORS.md](AUTHORS.md).

## Main contributions

* Juha Ruokolainen — named as author in 90 source files
* Mika Malinen — named as author in 25 source files
* Peter Råback — named as author in 9 source files
* Mikko Lyly — named as author in 9 source files
* Eelis Takala — named as author in 7 source files
* Antti Pursula — named as author in 7 source files

## Where each contributor has worked

The four modules (or module directories) with the most commits for each contributor (the 25 contributors with the most commits).

| Contributor | Most changed modules |
|---|---|
| Peter Råback | `MagnetoDynamics`, `SaveData`, `ResultOutputSolve`, `VectorHelmholtz.F90` |
| Juha Ruokolainen | `MagnetoDynamics`, `TurbulenceModels`, `IncompressibleNSVec.F90`, `ResultOutputSolve` |
| Mika Malinen | `MagnetoDynamics`, `ShellSolver.F90`, `VectorHelmholtz.F90`, `EMPort.F90` |
| Eelis Takala | `MagnetoDynamics2D.F90`, `CircuitsAndDynamics.F90`, `MagnetoDynamics`, `MagnetoDynamics.F90` |
| Juhani Kataja | `MagnetoDynamics.F90`, `VectorHelmholtz.src`, `MagnetoDynamics`, `CMakeLists.txt` |
| Thomas Zwinger | `MagnetoDynamics`, `IncompressibleNSVec.F90`, `SaveData`, `ResultOutputSolve` |
| Sami Rannikko | `matproputils.F90`, `phasecurrents.F90`, `functions.F90`, `MagnetoDynamics2D.F90` |
| Joe Todd (joeatodd) | `FlowSolve.F90`, `FreeSurfaceSolver.F90`, `SaveMesh.src`, `StructuredMeshMapper.F90` |
| Mikko Byckling | `HelmholtzBEM.src`, `MagnetoDynamics2D.F90`, `MagnetoDynamics`, `MagnetoDynamics.F90` |
| Niko Savola | `AdvectionDiffusion.F90`, `MagnetoDynamics`, `HelmholtzBEM.F90`, `ElasticSolve.F90` |
| luz paz | `ResultOutputSolve`, `MagnetoDynamics`, `SaveData`, `CoilSolver.F90` |
| Tommi Peussa | `matproputils.F90` |
| Rupert Gladstone | `StructuredProjectToPlane.F90`, `FlowSolve.F90`, `ResultOutputSolve`, `StructuredMeshMapper.F90` |
| Sami Ilvonen | `Makefile.am`, `Makefile.in`, `make.bin`, `ProjectToPlane.src` |
| Fabien Gillet-Chaulet | `SaveData`, `IncompressibleNSVec.F90`, `SaveGridData.F90`, `ParStokes.F90` |
| Juris Vencels | `MagnetoDynamics`, `MagnetoDynamics.F90`, `ReloadData.F90` |
| Pavel Ponomarev | `CircuitsAndDynamics.F90`, `MagnetoDynamics2D.F90` |
| iwheel | `FlowSolve.F90`, `Isosurface.F90`, `ParallelRemesh.F90`, `SaveMesh.F90` |
| Maximilian Güttinger | `MagnetoDynamics`, `MagnetoDynamics2D.F90`, `EliminateDirichlet.F90`, `EliminatePeriodic.F90` |
| Foad S. Farimani | `AdvectionDiffusion.F90` |
| Samuel Cook | `ResultOutputSolve`, `FlowSolve.F90` |
| Markus Mützel | `CMakeLists.txt`, `SaveGridData.F90` |
| Mondher Chekki | `CMakeLists.txt`, `SaveGridData.F90` |
| mrkearden | `UMATLib.F90` |
| Uros Platise | `MagnetoDynamics` |


## Third-party work and acknowledgements
* **`BatterySolver/`** — two-phase battery model by Peter Råback (CSC) and Timo Uimonen (University of Vaasa), following the models of Ashwin S. Borakhadikar (master's thesis, 2017) and Lu Xia et al. (IFAC Proceedings, 2017).
* **`MagnetoDynamics/PlatiseFerroModel.F90`** — written by Uros Platise (ISOTEL Research).
* **`LevelSet/LevelSetDistance.F90`** — modifications by Cruz Garcia Molina (IGE, Grenoble).
* **`CoordinateTransform.F90`, `DirectionSolver.F90`, `ScannedFieldSolver.F90`, `WPotentialSolver.F90`** — written at Trafotek (Turku) by Eelis Takala.
