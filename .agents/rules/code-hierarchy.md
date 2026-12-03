---
trigger: model_decision
paths:
  - "src/pflotran/pflotran_object_files.txt"
  - "src/pflotran/{richards,th,hydrate,sco2,wipp,general,zflow,mphase,immiscible,pnf}*.F90"
  - "src/pflotran/*well*.F90"
  - "src/pflotran/output*.F90"
description: "Legacy cross-layer use edges that precheck does not catch."
---

# Hierarchy extras

Do not add edges like these. Passing precheck does not make a new one acceptable.

- Flow kernels `use PM_Well_class` (`richards`, `th`, `hydrate`, `sco2`, `wipp_flow`, and the well files).
- `output_*` uses `Realization_*`. `richards_aux` uses `Richards_Aniso_module`.
