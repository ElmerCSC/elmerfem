# Authors of Elmer FEM

Elmer is developed mainly by CSC - IT Center for Science Ltd., Finland, together with a community of contributors. Elmer FEM is not one program but a set of **modular components** that live in separate directories, have separate histories, and in part separate licenses. This file explains the structure; the names of the people are in the `AUTHORS.md` file of each component. Credits for third-party code and notes on who did what are in the matching `CREDITS.md` files, see [CREDITS.md](CREDITS.md).

## Structure and where to find the authors

| Component | Directory | What it is | Authors |
|---|---|---|---|
| ElmerSolver library | `fem/src` | The finite element solver library, linear algebra, mesh handling and the solver framework | [fem/src/AUTHORS.md](fem/src/AUTHORS.md) |
| Solver modules | `fem/src/modules` | Individual physical models (solvers) loaded at run time | [fem/src/modules/AUTHORS.md](fem/src/modules/AUTHORS.md) |
| MATC | `matc` | Library for evaluating mathematical expressions in input files | [matc/AUTHORS.md](matc/AUTHORS.md) |
| HUTIter | `fhutiter` | Library of iterative Krylov solvers | [fhutiter/AUTHORS.md](fhutiter/AUTHORS.md) |
| ElmerGrid | `elmergrid` | Mesh generation, conversion and partitioning utility | [elmergrid/AUTHORS.md](elmergrid/AUTHORS.md) |
| meshgen2d | `meshgen2d` | 2D Delaunay mesh generator | [meshgen2d/AUTHORS.md](meshgen2d/AUTHORS.md) |
| ElmerGUI | `ElmerGUI` | Graphical user interface | [ElmerGUI/AUTHORS.md](ElmerGUI/AUTHORS.md) |

The tests (`fem/tests`) and examples (`fem/examples`) are not listed separately; their contributors are the same people as for the solver modules and the library.

### Components without their own author files yet

These parts of the repository have no `AUTHORS.md` of their own. Their authors are named in the source file headers and in the git history:

* `elmerice` — Elmer/Ice, the glaciological solvers and user functions ([elmerice/README.adoc](elmerice/README.adoc)).
* `ElmerGUIlogger`, `ElmerGUItester` — helper programs of ElmerGUI.
* `ElmerWorkflows` — scripts for pre-processing (FreeCAD, Ansys, GiD).
* `misc` — miscellaneous tools (xdmf writer, tetgen plugin and others).
* `cmake`, `ci`, `docker`, `cpack`, `compilation_instructions` — build and packaging support.

### Bundled third-party code

`umfpack`, `mathlibs` (BLAS, LAPACK, ARPACK and PARPACK wrapped for the Elmer build), `contrib` (Zoltan, Lua, helper libraries for Windows builds) and the code inside `ElmerGUI/netgen`, `ElmerGUI/PythonQt` and `elmergrid/src/metis-5.1.0` are written by other projects and keep their own authors and licenses. See [CREDITS.md](CREDITS.md).

## How the names were collected

The author files are generated from the git history of this repository, which starts in February 2014, and from the `Authors:` lines in the source file headers, which also name people whose work predates the git history. Several user names and e-mail addresses of the same person have been merged by hand, so the lists may contain mistakes. Commits made with the help of AI tools are attributed to the human who committed them. Corrections are welcome, send them to elmeradm@csc.fi or open a pull request.

## Main developers

Across the components the main developers are, in alphabetical order, Juha Ruokolainen, Mika Malinen and Peter Råback, Juhani Kataja, Thomas Zwinger (all CSC) and Eelis Takala have also contributed over a long period. For each component the exact picture is in its `AUTHORS.md`.

## Contributing

Elmer is open source and contributions are welcome, see [CONTRIBUTING.md](CONTRIBUTING.md). Non-trivial contributions to the library and the modules are made under the Elmer Contributor License Agreement, see `license_texts/ElmerLicensePolicy.md`. Contributors are added to the author files from the git history; to be listed in `CREDITS.md` with a role, mention it in your pull request.
