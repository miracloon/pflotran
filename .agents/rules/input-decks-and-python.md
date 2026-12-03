---
trigger: glob
globs: "*.in, regression_tests/**/*.txt, shortcourse/**/*.txt, *.cfg, *.py"
paths:
  - "**/*.in"
  - "regression_tests/**/*.txt"
  - "shortcourse/**/*.txt"
  - "**/*.cfg"
  - "**/*.py"
description: "Input decks, HDF5 datasets, and Python."
---

# Decks and Python

Decks use `SIMULATION` / `PROCESS_MODELS` / `SUBSURFACE`. Solvers live under `NUMERICAL_METHODS`. Capillary curves live under `CHARACTERISTIC_CURVES`. Put units on dimensional values.

HDF5: transient groups use a dataset named `Times` plus a `Time Units` attribute. `Cell Ids` means a flat, static, cell-indexed file. Anything else is gridded. Do not wrap cell-indexed data in a group.

New Python is stdlib-only (`h5py` is optional in `regression_tests.py`). `X | None` needs `from __future__ import annotations` for Python 3.9. No hardcoded home directories.
