# Credits of Elmer FEM

Elmer FEM consists of several components with their own histories, authors and licenses. This file gives the overview and the credits that apply to the repository as a whole. The names of the people who have written each component are in its `AUTHORS.md`; the details of who did what and the third-party code in each component are in its `CREDITS.md`. The overview of the components is in [AUTHORS.md](AUTHORS.md).

## Credits by component

| Component | Directory | Credits | Authors |
|---|---|---|---|
| ElmerSolver library | `fem/src` | [fem/src/CREDITS.md](fem/src/CREDITS.md) | [fem/src/AUTHORS.md](fem/src/AUTHORS.md) |
| Solver modules | `fem/src/modules` | [fem/src/modules/CREDITS.md](fem/src/modules/CREDITS.md) | [fem/src/modules/AUTHORS.md](fem/src/modules/AUTHORS.md) |
| MATC | `matc` | [matc/CREDITS.md](matc/CREDITS.md) | [matc/AUTHORS.md](matc/AUTHORS.md) |
| HUTIter | `fhutiter` | [fhutiter/CREDITS.md](fhutiter/CREDITS.md) | [fhutiter/AUTHORS.md](fhutiter/AUTHORS.md) |
| ElmerGrid | `elmergrid` | [elmergrid/CREDITS.md](elmergrid/CREDITS.md) | [elmergrid/AUTHORS.md](elmergrid/AUTHORS.md) |
| meshgen2d | `meshgen2d` | [meshgen2d/CREDITS.md](meshgen2d/CREDITS.md) | [meshgen2d/AUTHORS.md](meshgen2d/AUTHORS.md) |
| ElmerGUI | `ElmerGUI` | [ElmerGUI/CREDITS.md](ElmerGUI/CREDITS.md) | [ElmerGUI/AUTHORS.md](ElmerGUI/AUTHORS.md) |

## Organizations

* **CSC - IT Center for Science Ltd.**, Espoo, Finland, is the main developer of Elmer and holds the copyright of the code under the Elmer contributor agreements and the file headers (`SPDX-FileCopyrightText: 1995- CSC - IT Center for Science Ltd.`).
* Other organizations that appear in the source file headers or in the documents of the components include Helsinki University of Technology (HUTIter, meshgen2d), the University of Vaasa (battery models), Trafotek (several electromagnetics modules), VTT Energy, ISOTEL Research and IGE, Grenoble. The component credit files give the details.

## Third-party components in the repository

Bundled code that is not written by the Elmer developers keeps its own license and authors:

* **UMFPACK** (`umfpack`) — repackaged UMFPACK (derived from version 4.4), LGPL; see `umfpack/License`.
* **BLAS, LAPACK, ARPACK, PARPACK** (`mathlibs`) — wrapped for the Elmer build in 2005 by Juha Vierinen; each library has its own license.
* **Zoltan, Lua, pathtools and the MSYS2 helper libraries** (`contrib`) — third-party code with their own licenses.
* **METIS 5.1.0** (`elmergrid/src/metis-5.1.0`) — University of Minnesota, Apache License 2.0; see [elmergrid/CREDITS.md](elmergrid/CREDITS.md).
* **netgen, PythonQt, Qwt, Open CASCADE** (`ElmerGUI`) — see [ElmerGUI/CREDITS.md](ElmerGUI/CREDITS.md).
* **BOBYQA, NEWUOA and MINPACK** (`fem/src`) — see [fem/src/CREDITS.md](fem/src/CREDITS.md).

## Licenses

The license of every file is given in its header as an `SPDX-License-Identifier`. In short, the ElmerSolver library, MATC, HUTIter and ElmerGrid are under the LGPL, most solver modules and ElmerGUI under the GPL; see [LICENSE.md](LICENSE.md) and `license_texts/ElmerLicensePolicy.md`.

## Being listed

To have a role, a module or an affiliation recorded in a `CREDITS.md` file, say so in your pull request.
