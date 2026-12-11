# Credits for ElmerGUI

Who has done what in the graphical user interface of Elmer, and which third-party work is included. The list of all contributors is in [AUTHORS.md](AUTHORS.md).

## Main contributions

* Mikko Lyly and Juha Ruokolainen — principal authors of ElmerGUI (named as authors in 105 and 126 files)
* Peter Råback — named as author in 39 files
* Takayuki Saeki — contributions to ElmerGUI and its manual (named in 4 files; also an author of the ElmerGUI manual)

## Where each contributor has worked

The three directories with the most changed files, from the git history.

| Contributor | Main areas |
|---|---|
| t7saeki | `ElmerGUI/Application`, `ElmerGUI`, `ElmerGUI/cmake` |
| Peter Råback | `ElmerGUI/Application`, `ElmerGUI/netgen`, `ElmerGUI/samples` |
| Markus Mützel | `ElmerGUI/Application`, `ElmerGUI/matc`, `ElmerGUI` |
| Juhani Kataja | `ElmerGUI/Application`, `ElmerGUI`, `ElmerGUI/license_texts` |
| Rich Bayless | `ElmerGUI/Application`, `ElmerGUI/matc`, `ElmerGUI/netgen` |
| Juha Ruokolainen | `ElmerGUI/matc`, `ElmerGUI/Application` |
| Foad S. Farimani | `ElmerGUI/Application`, `ElmerGUI/cmake`, `ElmerGUI` |
| luz paz | `ElmerGUI/Application`, `ElmerGUI/matc`, `ElmerGUI/samples` |
| E. Albiter | `ElmerGUI/Application`, `ElmerGUI` |
| mmcker | `ElmerGUI/Application` |
| sjsillan | `ElmerGUI/Application`, `ElmerGUI`, `ElmerGUI/PythonQt` |
| Sami Ilvonen | `ElmerGUI` |
| bartus | `ElmerGUI/Application`, `ElmerGUI` |
| bartoszek | `ElmerGUI/Application` |
| Sergey Alirzaev | `ElmerGUI/cmake`, `ElmerGUI/Application` |
| Evgeny2 | `ElmerGUI/Application` |
| Erik Edelmann | `ElmerGUI/Application` |
| 3x380V (GitHub) | `ElmerGUI/Application`, `ElmerGUI`, `ElmerGUI/PythonQt` |
| Kavin Teenakul | `ElmerGUI/Application` |
| Ladislav Michl | `ElmerGUI/Application`, `ElmerGUI/samples`, `ElmerGUI` |
| Evangelos Voyiatzis | `ElmerGUI/Application` |
| Saint Wesonga | `ElmerGUI/Application` |
| Andy Great | `ElmerGUI/Application` |

## Third-party components in this directory
* **netgen / nglib** (`netgen/`) — the Netgen mesh generator and its nglib interface, LGPL (see `netgen/LGPL` and `netgen/README`).
* **PythonQt** (`PythonQt/`) — Python scripting bindings for Qt, LGPL (see `PythonQt/COPYING`).
* **Qwt** — Qt widgets for technical applications (used as an external library; license text in `license_texts/Qwt.txt`).
* **Open CASCADE / OCE** — CAD kernel, used as an external library under LGPL with the exception in `license_texts/OCCT_LGPL_EXCEPTION.txt`; ElmerGUI has a separate linking exception, see `GPL_EXCEPTION`.
* **TetGen** and **Netgen** plugins in `Application/plugins` use the external libraries named there.
* **VTK** — visualization toolkit, external library.

## Sample files
The sample geometries in `samples/` come from several sources. See `samples/README` and `samples/step/README.txt`: for example the STEP models are provided courtesy of INPG at the AIM@SHAPE Shape Repository, and some TetGen sample files originate from the TetGen distribution.
