# AGENTS.md — ElmerFEM

Elmer is multiphysics finite element software: a Fortran 90 library and solver modules, with C/C++ parts.

## Never, or ask a human first
- Never push to `devel` or force-push.
- Never remove or alter copyright notices or author names.
- Never delete correct comments.
- Never install software yourself; ask the user.
- Ask before changing numerical results of existing tests or relaxing a test tolerance.
- Ask before renaming or removing solvers, keywords or `.sif` syntax; users' input files depend on them.
- Ask before adding third-party code or a dependency.
- Ask before a large restructuring (files beyond those the task names, a changed public interface, reworked shared
  code). Present both paths with their costs and let the user choose.

## Working principles
- If something is unclear or has several interpretations, name them and ask. Do not pick silently.
- Make the smallest change that gets the numerics and mathematics right. Diff size is only a tiebreaker: if the
  minimal patch needs a worse algorithm, the wrong data structure or a special case in a general routine, make the
  larger change and say why.
- Prefer a short extension or bug fix over a rewrite, unless the extension distorts the existing design.
- Do not "improve" adjacent code, comments or formatting; match the existing style. Mention unrelated dead code,
  but do not delete it. Remove only what your change made unused.
- Define success criteria first: a test that reproduces the bug and then passes, or tests that pass before and after
  a refactoring.

**Code comments**
- Comment what the code does not make clear. Explain every non-obvious numeric value, including tolerances, with its
  source or rationale.
- Record what the code does and why, not process or edit history. Use ASCII.

**Commits and pull requests**
- Lead with the result and why it matters. Make the text understandable without the drafting conversation.
- Report verification CI cannot reach: `slow` tests, parallel runs, `valgrind`, `-fcheck=all`, performance
  comparisons. Do not list checks CI already runs.
- No "not included" or "future work" lists. File a related bug as an issue and reference it in one line. Omit
  investigation dead ends.
- Write concisely for computational scientists, with exact names of solvers, keywords and routines.

## Repository map
- `fem/src/` — ElmerSolver library (`*.F90`).
- `fem/src/modules/` — solver modules, one shared library per `.F90`.
- `fem/src/SOLVER.KEYWORDS` — all `.sif` keywords with types; used for keyword checking.
- `fem/tests/<Name>/` — regression tests (`CMakeLists.txt`, `case.sif`, mesh, `runtest.cmake`, reference norms).
- `elmergrid/`, `matc/`, `ElmerGUI*/`, `elmerice/` — mesh tool, expression language, GUI, ice-sheet modules.
- Manuals: https://github.com/ElmerCSC/elmerfem-manuals
  - `models/<chapter>/` — Models Manual, one chapter per solver module.
  - `elmersolver/` — ElmerSolver Manual: general keywords, linear systems, elements, numerical methods.
- Related repositories under https://github.com/ElmerCSC/: `elmer-elmag` (more electromagnetics tests),
  `elmer-linsys` (linear solver benchmarks).

## Tools to request at the start of a session
Check that these are available:
- Build: `gfortran`, `gcc`/`g++`, `cmake`, `make` or `ninja`, and MPI (`mpirun`) for parallel tests.
- Debugging and profiling: `gdb`, `valgrind`, `perf` or `gprof`.
- `gmsh`, to create and inspect `.msh` test meshes.
- LaTeX (e.g. `pdflatex`), to build the manuals.

## Build and test
- Build out of tree from an up-to-date `devel`: `cmake -S . -B build && cmake --build build -j`.
- Run `ctest` in `<build>/fem/tests`. Compare relative errors to the reference norms, not only pass/fail. A change
  that should alter nothing gives ~1e-9 or smaller. `ctest -L quick` runs only fast tests.
- `ctest` uses the build-tree copy of test files. After editing or adding a test, re-run `cmake`, or a stale copy
  is used.
- ElmerSolver loads solver libraries from the install prefix. For manual runs, install after building a module.
- Run parallel tests with `mpirun -np <np>`. Use at most two thirds of the available threads unless told otherwise.
- gfortran 7 or newer is required.
- CI (`.github/workflows/`) must pass on Linux, macOS and Windows with gfortran, clang and flang. Avoid compiler- and
  platform-specific extensions, and keep portable code warning-free in all three.

## Code conventions
- Follow the Fortran 90 style of `CONTRIBUTING.md` and of the file you edit:
  - Use the Fortran 2008 standard.
  - Write Fortran constructs in uppercase (`DO`, `SUBROUTINE`, `MODULE`, ...).
  - Name variables in lowercase or CamelCase, descriptively. Short names only for indexes and very local variables.
  - Indent with 2 spaces.
  - Never write a line longer than 132 characters, the free-form limit of the standard. Split it with `&`.
  - Declare `INTENT(IN)`, `INTENT(OUT)` or `INTENT(INOUT)` for arguments where applicable.
  - Put a doxygen comment (`!>`) before every module, subroutine and function.
  - Follow the Info levels in `CALL Info('SubroutineName',Message,Level=n)`: 3 warning, 4 highest priority, 5
    default, 6 and above lower priority, 10 or more debug output, 32 the maximum.
- Reuse routines from the ElmerSolver library (`fem/src/`, e.g. `DefUtils`, `Lists`, `ElementDescription`,
  `GeneralUtils`). Search for an existing one first.
- Place new code by purpose:
  - A physical model (PDE, material laws, solver) goes in a solver module under `fem/src/modules/`.
  - General numerical methods other solvers can use (linear algebra, integration, interpolation, mesh utilities) go
    in the library under `fem/src/`.
- Fortran does not short-circuit; guard null pointers with nested `IF`.
- Use module procedures for callbacks; an internal procedure needs an executable stack and will not load.
- Add new keywords to `fem/src/SOLVER.KEYWORDS` with the correct type. Before finishing, check with a
  case-insensitive `grep` that every keyword the code reads or the new tests use is listed. If one is missing,
  suggest adding it with section and type (`Solver:Logical:`, `Material:Real:`, ...).

## Making a change
1. Branch from `devel`. One topic per pull request; keep it small.
2. Add a small `ctest` case under `fem/tests/<Name>/` for every significant new feature, with reference norms from a
   real run:
   - Aim for a run time of about 1 second.
   - Generate the mesh from a small ElmerGrid `.grd` file, or commit a ready-made gmsh `.msh` file. Commit no other
     mesh formats unless testing mesh conversion.
   - Make each test independent: it contains or generates all its input and never refers to another test's files
     (no `../OtherTest/...`, no shared meshes).
3. Check that edited Fortran files compile before the full build.
4. Document the change in `elmerfem-manuals`, or link a follow-up issue: solver modules in the Models Manual,
   library changes in the ElmerSolver Manual, every new keyword in either.
5. Before a pull request, run the relevant tests. If unsure which, run `ctest -LE slow`.

## Work coordination
Ongoing work is tracked as `wip` issues on https://github.com/orgs/ElmerCSC/projects/5.
- Before starting a topic, search open `wip` issues for the files you will touch
  (`gh issue list -l wip --search "<file>"`) and tell the user about overlaps.
- When starting, open a topic issue and put "Closes #n" in the PR. People use the "Work topic" form; `gh` ignores
  forms, so set the label, the form's headings and the project yourself:
  `gh issue create --label wip --assignee @me --title "[WIP] <topic>" --body "<body>"`, with the body sections
  `### Summary`, `### Area`, `### Files affected`, `### Branch` and `### Rough schedule`, then
  `gh project item-add 5 --owner ElmerCSC --url <issue URL>`.
- When the files change, update the issue's "Files affected" section.

## When a test fails
Investigate before reporting.
- Re-run the test on an unmodified `devel` to separate a regression from a pre-existing failure.
- Rebuild with runtime checks (Debug, `-fcheck=all`) and read the first error and backtrace. Use `gdb` for crashes and
  hangs (in parallel, one session per rank) and `valgrind` for memory errors and leaks.
- For a timeout or a much slower test, profile (`perf`, `gprof` or `valgrind --tool=callgrind`) and report where the
  time goes before changing anything.
- Report the failing tests, the cause if found, the evidence (backtrace, memory error, hotspot) and whether the test
  also fails on unmodified `devel`.

## Known pitfalls
- Assigning a test case's boundary conditions to the wrong boundary.
