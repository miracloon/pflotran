---
trigger: model_decision
paths:
  - "src/pflotran/{zflow,sco2,richards,general,th,thc,wipp,hydrate,mphase,immiscible,pnf}*.F90"
  - "src/pflotran/{reactive_transport,nw_transport,reaction,transport,secondary_continuum,convergence}*.F90"
  - "src/pflotran/{pm_,timestepper_,matrix_zeroing,auxiliary}*.F90"
description: "Flow and reactive-transport patterns beyond AGENTS.md."
---

# Flow and RT extras

- Zero inactive rows with `Matrix_Zeroing`.
- Flow tells RT only through `patch%aux%Global` (`sat`, `den`, `den_kg`, `temp`, `istate`), mapped BC auxvars, and velocity / flux vectors. RT can write `global_auxvar%reaction_rate` and mineral porosity.

Traps nothing else catches:

- `PetUtilMatSVBL` / `PetUtilVecSVBL` (`zflow`) take 1-based ids. `PUMSetValuesBlockedLocal` (`sco2`) is 0-based: pass `ghosted_id-1`.
- Internal connection `id_up` / `id_dn` are ghosted. Get the local id with `grid%nG2L` and skip rows where it is 0. Boundary and source/sink `id_dn` is local. Use `grid%nL2G`.
- Modes that branch on `option%iflag` (`general`, `sco2`): set `*_UPDATE_FOR_DERIVATIVE` in `*AuxVarPerturb` so `AuxVarCompute` does not write perturbed porosity into `material_auxvar%porosity`.
- Kernels use `effective_porosity` (from `MaterialCompressSoil`), not `porosity_base`.
- `changed`, `dX_changed`, and `X1_changed` in `CheckUpdatePre` / `CheckUpdatePost` must match on every rank (debug PETSc aborts otherwise). If one depends on local cells, reduce it with `MPI_LOR` over `option%mycomm`.
- Sandbox `Evaluate` adds into shared arrays. Never zero `Residual` (mol/s) or `Jacobian` (kg water/s). Subtract `stoich*rate` from `Residual`. Chain-rule `total` through `dtotal`.
- `LOG_FORMULATION`: `RTJacobian` applies `MatDiagonalScaleLocal` once. Do not multiply by molality in a reaction kernel. `reaction*` and `reactive_transport` edits must work for both `GIRT` and `OSRT`.

New mode: define `<MODE>_MODE`, then `grep -l ZFLOW_MODE src/pflotran/*.F90` and add a branch at each hit.
Copy `zflow`: insert `Res` and `J` in one routine with the same coefficient (`+accum^{k+1}`, `-q`, `-F_bc`, `+F` upstream, `-F` downstream). Kernels return the positive term and `d(term)/dX`. A split like `sco2` must repeat that coefficient at the Jacobian insert, including the sandbox.

Debug: `NUMERICAL_JACOBIAN`, `-snes_test_jacobian` on a term whose derivative is nonzero (a constant source hides a Jacobian sign error; gold will still match), `DEBUG_CELL`, `make pflotran_derivative`.
