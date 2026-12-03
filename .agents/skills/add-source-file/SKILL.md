---
name: add-source-file
description: Add, rename, or remove a PFLOTRAN .F90 module or pFUnit .pf test.
---

# Add or remove a source file

1. Add `${common_src}<name>.o` to `src/pflotran/pflotran_object_files.txt`, alphabetically, in the group from AGENTS.md. `eos_water`, `co2*`, and `parameter` stay in `shared_mode_aux_obj`. `general_derivative.o` is `deriv_obj`. Do not list `pflotran_provenance.F90`; it is generated.
2. `cd src/pflotran && PFLOTRAN_DIR=$(git rev-parse --show-toplevel) python3 ../python/pflotran_dependencies.py`. It must print `done!`.
3. A new file under `src/clm-pflotran/` also goes in `get_clm_pflotran_source_file_roots()` in `src/python/util/source_files.py`.
4. Unit test `src/pflotran/unittests/test_<topic>.pf`: `git add -f` it, add `ADD_TEST_SUITE(<Module>_suite)` using the `.pf` module name, add the path to `get_unit_test_files()` in `src/python/util/source_files.py`, and add any missing `$(EXE_DIR)/<dep>.o` to `src/pflotran/unittests/makefile`.
5. `python3 .agents/scripts/precheck.py --all`, then build and `utest` as in AGENTS.md.
