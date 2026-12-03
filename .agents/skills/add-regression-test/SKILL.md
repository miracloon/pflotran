---
name: add-regression-test
description: Add a PFLOTRAN regression test under regression_tests/.
---

# Add a regression test

Prefer an existing `.cfg` listed in `STANDARD_CFG` in `regression_tests/makefile`.

1. `<name>.in` matches the `[<name>]` section. `[<name>-np4]` needs its own `<name>-np4.in` and `np=4`. The runner does not strip `-np4`.
2. Keep it under a couple of seconds. Include `REGRESSION` with `CELLS_PER_PROCESS` or natural `CELL_IDS`.
3. List the name under `[suites]` `standard` (and `standard_parallel` for the `-np4` case). Override `[default-test-criteria]` only when needed.
   - Input-error test (the deck must fail through `PrintErrMsg`): put it in a normal suite `.cfg` with `planned_error = true` and `input_arguments = -pflotranin <deck>.in`. `PrintErrMsg` exits 87. The runner fails the test on success (86) or internal failure (88), and compares no gold. Example: `geomech/coupling_order/coupling_order.cfg`.
4. If the test writes an output `.h5`, add an explicit `rm -f` under `clean-tests`.
5. `git add -f` the `.in`, `.cfg`, and any input `.h5`.
6. Write gold with `--new-tests` for this test only, under the rules in AGENTS.md. Otherwise confirm the deck runs and diff two local `.regression` files.
