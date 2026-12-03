# PFLOTRAN

Free-form Fortran (`.F90`) on PETSc, MPI, and HDF5. Edit this file only. `CLAUDE.md`, `GEMINI.md`, and `.github/copilot-instructions.md` are symlinks to it.

`.agents/rules/` and `.agents/skills/` add detail; Claude Code reads them through `.claude/rules` and `.claude/skills`.

## Style

2-space indent. No tabs or trailing whitespace. `module`, `contains`, `subroutine`, `function`, and `#include` start in column 1. Wrap at 80. 132 is the CI hard limit on code before `!`. Names are at most 32 characters.

Lowercase keywords. `elseif`, `endif`, and `enddo` are one word. `end subroutine`, `select case`, and `end select` keep the space.

`Camel_Case_module` / `_class`, `CamelCase` routines, `lower_case` variables and `*_type`, `ALL_CAPS` parameters, `_p` on `Vec` pointers. `use` case must match the `module` line.

`implicit none`. Module `private` plus `public ::`. No `optional`, `goto`, `stop`, or `dimension(...)`.

`PetscInt`, `PetscReal`, `PetscBool`, `PetscMPIInt`, `PETSC_TRUE`. HDF5 `integer(HID_T)` and HDF5 `logical` arguments are allowed. Numbers use `==` and `/=`. Test a flag as `if (flag)` / `if (.not.flag)`. Use `.eqv.` / `.neqv.` only between two logicals. Literals are `0.d0`. Integer powers stay integers (`x**3`).

`VecGetArray` / `VecGetArrayRead`, `PetscObjectNullify` / `PetscObjectIsNull`, `PU*Destroy`, `;CHKERRQ(ierr)`. No `*F90`. No `PetscCall`.

`nullify` pointers in `*Create` / `*Init`. Pair each with `*Strip` / `*Destroy`.

New Python is 4-space. Do not reindent existing scripts. Do not reformat `.in`, `.cfg`, `.dat`, or `.gold` whitespace.

Model new physics on `zflow` and `sco2`. `! precheck: ok` only for a deliberate exception.

## Layers (0–6; never `use` upward)

0 constants. 1 `util_obj`. 2 `eos_obj`, `relations_obj`, `shared_mode_aux_obj`, `chem_obj`. `pflotran_rxn` links only those last three groups with `util_obj`. 3 `*_aux`, grid, patch, realization. 4 kernels: no `pmc_`, `simulation_`, or `factory_`. 5 `pm_*`: same. 6 `pmc_` then `simulation_` then `factory_`.

`geomech_obj` and `geophysics_obj` are vertical slices. Keep their PM, PMC, and factory files in those groups. Do not add edges like the legacy ones in `code-hierarchy.md`.

## Runtime

`option%mycomm` and `option%group_prefix`. MPI counts are `PetscMPIInt`. `PetscInt` buffers use `MPIU_INTEGER`.

No new mutable `save`. `:: n = 0` is an implicit `save`. Read-only EOS tables may stay. Do not copy the mutable `ntrdc_*` state in `convergence.F90`.

Kernels loop `1:grid%nlmax` and connection sets. No `(i,j,k)`. PMC exchange goes through `sim_aux`.

Update both checkpoint formats. Bump `CHECKPOINT_REVISION_NUMBER` when the binary header changes. A new plot variable needs `variables.F90`, `OutputVariableToID`, `PatchGetVariable1`, and `PatchGetVariableValueAtCell`. Geomechanics uses `GeomechGetVariableAtNode`. Put `h5pset_*_mpio_f` inside `#ifndef SERIAL_HDF5`.

Parse cards that set DOF, species counts, grid size, or decomposition in `SIMULATION` or pass 1 (`FactorySubsurfReadRequiredCards`). Balance `InputPushBlock` / `InputPopBlock`. Use `InputRewind`, `InputReadAndConvertUnits`, and `InputKeywordDeprecated`.

Target the PETSc version in `.gitlab/petsc-git-version.txt`. Read it there; do not hardcode a version. Keep `$(SRC_DIR)`. Do not remove `!geh:` workarounds.

## Tests and protected files

Feature branches only. Do not edit files or commit in a checkout on `master` or `maint/v*`. Create a feature branch, or a worktree on one, before the first edit. Commit or push only when asked. Commit messages are concise: a short summary of what changed. Do not explain the diff; the diff shows the details.

`regression_tests/*` and `src/pflotran/unittests/*` are gitignored. Stage new tests with `git add -f`.

Only `STANDARD_CFG` (`make rtest`) is maintained. `make check` runs one calcite deck.

For now, agents must not create, update, or delete `.regression.gold` files on any host. Only the user updates gold. Gold comes from Ubuntu 22.04 GNU PETSc `-O0` (the CI image `pflotran/petsc:<.gitlab/petsc-git-version.txt>`). To check whether a change alters results, diff two local `.regression` files.

Do not hand-edit `pflotran_dependencies.txt`, `pflotran_provenance.F90`, or `database/*.dat`. Do not delete tracked `.h5` inputs, and do not `rm *.h5` under `regression_tests/`.

Keyword changes: update `regression_tests/` and `shortcourse/exercises/`, and name the external user-guide card.

## Commands

`PETSC_DIR` and `PETSC_ARCH` must be set. Pass `utest` the same flags as the build (`ci=1` objects need `make ci=1 utest`, or the link fails on `__gcov_*`). Do not pass `-j` to `utest`. `make rtest` hides failures because the recipe starts with `-`. Read the regression summary.

```sh
python3 .agents/scripts/precheck.py
python3 .agents/scripts/precheck.py --base master
python3 src/python/util/check_stale_use.py --root src/pflotran --branch master
PFLOTRAN_DIR=$(pwd) ./.gitlab/pre-check-pflotran.sh
cd src/pflotran
make -j4 ci=1 pflotran pflotran_rxn
make ci=1 utest
make RUNTIME_ERROR_CHECKING=1 rtest
```

Before a pull request, run `cd tools && ./run_before_pull_request.sh`. It starts with `cd ..`.
