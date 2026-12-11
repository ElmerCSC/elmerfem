# Licenses in Elmer FEM

This directory collects the license information of Elmer FEM. The license of every source file is given in its header by an `SPDX-License-Identifier` line; the full texts of the licenses that are referred to are in this directory, in files named after the SPDX identifier (`<identifier>.txt`), as in the [REUSE](https://reuse.software) specification. The per-component summaries are in the `LICENSE.md` files (top level, `matc`, `fhutiter`) and the policy is in [ElmerLicensePolicy.md](ElmerLicensePolicy.md).

## Components and their licenses

| Component | Directory | License |
|---|---|---|
| ElmerSolver library | `fem/src` | LGPL-2.1-or-later. A few library files are marked GPL-2.0-or-later in their headers. |
| Solver modules | `fem/src/modules` | Mostly LGPL-2.1-or-later; the modules marked GPL-2.0-or-later in their headers are GPL. |
| MATC | `matc` | LGPL-2.1-or-later, see [matc/LICENSE.md](../matc/LICENSE.md) |
| HUTIter | `fhutiter` | LGPL-2.1-or-later, see [fhutiter/LICENSE.md](../fhutiter/LICENSE.md) |
| ElmerGrid | `elmergrid` | LGPL-2.1-or-later |
| ElmerGUI | `ElmerGUI` | GPL-2.0-or-later, with the Open CASCADE exception below |
| Elmer/Ice | `elmerice` | GPL-2.0-or-later (as stated in the file headers) |
| meshgen2d | `meshgen2d` | The source files carry no license statement; the whole of Elmer used to be described in this file as GPL-2.0-or-later. |
| Tests, examples and other directories | `fem/tests`, `fem/examples`, `ElmerWorkflows`, `misc` and others | As stated in each file; files without a license header belong to the component they are in. |

The helper programs `ElmerGUIlogger` and `ElmerGUItester` and the build and packaging directories (`cmake`, `ci`, `docker`, `cpack`) follow the license stated in their files; `ElmerGUIlogger` is GPL-2.0-or-later.

## Licenses of Elmer itself

| SPDX identifier | Text | Used for |
|---|---|---|
| `LGPL-2.1-or-later` | [LGPL-2.1-or-later.txt](LGPL-2.1-or-later.txt) | ElmerSolver library (`fem/src`), many solver modules, `matc`, `fhutiter`, `elmergrid` |
| `GPL-2.0-or-later` | [GPL-2.0-or-later.txt](GPL-2.0-or-later.txt) | ElmerGUI, `elmerice` and the solver modules whose headers say GPL |
| `LGPL-2.1-only` | [LGPL-2.1-only.txt](LGPL-2.1-only.txt) | `fem/src/lua-scripts/defaults.lua` (its header names version 2.1 without "or later") |

The GPL text is the GNU General Public License version 2 (June 1991) and the LGPL text the GNU Lesser General Public License version 2.1 (February 1999), both as published by the Free Software Foundation. The `-or-later` and `-only` files of one license have the same text; the identifier in a file header tells whether the "any later version" option applies.


## Licenses of bundled third-party code

| Identifier | Text | Used for |
|---|---|---|
| `Apache-2.0` | [Apache-2.0.txt](Apache-2.0.txt) | METIS 5.1.0 in `elmergrid/src/metis-5.1.0` (the METIS notice is in `elmergrid/LICENSES`) |
| `FTL` | [FTL.txt](FTL.txt) | FreeType, bundled with the ElmerGUI Windows packages |
| `LicenseRef-Qwt-1.0` | [LicenseRef-Qwt-1.0.txt](LicenseRef-Qwt-1.0.txt) | Qwt, used by ElmerGUI |
| `LicenseRef-VTK` | [LicenseRef-VTK.txt](LicenseRef-VTK.txt) | VTK copyright notice, used by ElmerGUI |
| `LicenseRef-OCE` | [LicenseRef-OCE.txt](LicenseRef-OCE.txt) | Open CASCADE Community Edition notice |
| `LicenseRef-UMFPACK` | [LicenseRef-UMFPACK.txt](LicenseRef-UMFPACK.txt) | UMFPACK in `umfpack` |
| `LicenseRef-AMD` | [LicenseRef-AMD.txt](LicenseRef-AMD.txt) | AMD ordering code in `umfpack/src/amd` |
| `LicenseRef-LAPACK` | [LicenseRef-LAPACK.txt](LicenseRef-LAPACK.txt) | LAPACK in `mathlibs/src/lapack` |

The netgen (`ElmerGUI/netgen`) and PythonQt (`ElmerGUI/PythonQt`) code is under the LGPL; their license files are in those directories. The Scotch library, which ElmerGrid can optionally use, is under CeCILL-C; its text is not part of this repository.

## Exceptions

| Identifier | Text | Meaning |
|---|---|---|
| `LicenseRef-ElmerGUI-OpenCASCADE-exception` | [LicenseRef-ElmerGUI-OpenCASCADE-exception.txt](LicenseRef-ElmerGUI-OpenCASCADE-exception.txt) | The copyright holder allows linking ElmerGUI against Open CASCADE. Applies to ElmerGUI on top of `GPL-2.0-or-later`. |
| `LicenseRef-OCCT-LGPL-exception` | [LicenseRef-OCCT-LGPL-exception.txt](LicenseRef-OCCT-LGPL-exception.txt) | The Open CASCADE Technology LGPL exception, shipped with the Windows packages of ElmerGUI. |

### ElmerGUI GPL exception v. 1.0

#### Additional rights granted by the copyright holder, beyond GPL version 2.

As an exception to the conditions of Gnu Public Licence version 2 (GPL-2),
CSC - IT Center for Science Ltd., the copyright holder of ElmerGUI, hereby
grants you the right to link the source code within this directory against
the library of

"Open CASCADE" v. 6.3 by Open CASCADE S.A.S.

You may also link ElmerGUI against any later versions of Open CASCADE,
provided that the lincense of Open CASCADE permits such usage. The licence
terms for the Open CASCADE library can be found from

[http://www.opencascade.org](http://www.opencascade.org)

The ElmerGUI exception applies to the ElmerGUI module on top of the GPL; its text is also in [LicenseRef-ElmerGUI-OpenCASCADE-exception.txt](LicenseRef-ElmerGUI-OpenCASCADE-exception.txt).

## Contributor agreements and policy

* [ElmerLicensePolicy.md](ElmerLicensePolicy.md) — how Elmer is licensed and how to contribute.
* [ElmerIndividualCLA.pdf](ElmerIndividualCLA.pdf) and [ElmerCorporateCLA.pdf](ElmerCorporateCLA.pdf) — the contributor license agreements (based on the Apache CLA).

## Additionally distributed libraries

The distribution contains some libraries that are written by others and keep their own licenses:

* `mathlibs` — BLAS, LAPACK, ARPACK and PARPACK wrapped in build scripts (LAPACK notice: [LicenseRef-LAPACK.txt](LicenseRef-LAPACK.txt))
* `umfpack` — UMFPACK derived from version 4.4, with AMD (licenses: [LicenseRef-UMFPACK.txt](LicenseRef-UMFPACK.txt), [LicenseRef-AMD.txt](LicenseRef-AMD.txt))
* `elmergrid/src/metis-5.1.0` — METIS graph partitioning library, Copyright 1995-2013, Regents of the University of Minnesota, licensed under the Apache License 2.0 ([Apache-2.0.txt](Apache-2.0.txt))
* `contrib` — Zoltan, Lua and helper libraries, each with its own license
* `ElmerGUI/netgen`, `ElmerGUI/PythonQt` — LGPL, see the license files in the directories

The licenses of the libraries that are only used at build or run time, such as Qt, VTK, Open CASCADE, Qwt and FreeType, are listed in [README.md](README.md).

* The CMake notice (the BSD-style license of CMake, Copyright 2000-2011 Kitware, Inc. and the Insight Software Consortium) was part of the former `LICENSE.md` and is kept in [LicenseRef-CMake.txt](LicenseRef-CMake.txt); no file in `cmake/` names Kitware, so check whether it is still needed.

## Notes

* Third-party texts marked `LicenseRef-` are not on the SPDX license list or are notices rather than full texts; the files of bundled code are not yet tagged with these identifiers.
* Copies of the texts also exist in the component directories (`fem/GPL-2`, `matc/LGPL-2.1`, `ElmerGUI/license_texts` and others) because the components are built and distributed separately; this directory is the central reference.
* The REUSE tool expects only license texts in a `LICENSES` directory. The policy, the agreements, the notices and this file are additional documents here and may need to be moved if `reuse lint` is introduced.
