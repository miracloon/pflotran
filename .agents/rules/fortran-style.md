---
trigger: glob
globs: "*.F90, *.pf"
paths:
  - "**/*.F90"
  - "**/*.pf"
description: "Extra Fortran style beyond AGENTS.md."
---

# Fortran extras

- `PUCast` passes a relational expression to a `PetscBool` dummy.
- `Equal(a,b)` for computed reals. `==` against a literal (`area <= 0.d0`) is fine.
- `*Create` allocates and calls `*Init`. `*Strip` frees members and does not deallocate `this`. `*Destroy` checks `associated`, calls `*Strip`, deallocates, and nullifies.
- Errors go through `option%io_buffer` and `PrintErrMsg`, not `print *`.
- `.pf` unit tests should not pull in grid or realization state.
