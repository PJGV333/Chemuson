# Tasks — Fix MOL export stereochemistry (Y-axis orientation & V2000 header)

- [x] Create branch `fix/mol-export-stereo-y-axis` from `main` (`94d1364589119e08964e1c8d341d3d8283fa2025`).
- [x] Capture baseline (`compileall`, focused MOL/stereo tests) and reproduce both defects on double-chiral molecules.
- [x] Audit `chemio`, `cml_io`, `persistence`, and test expectations with local Qwen4 35B instances.
- [x] Draft OpenSpec proposal, design, baseline, tasks, and spec.
- [x] Apply minimal surgical changes in `src/chemuson/chemio/rdkit_safe.py` and `src/chemuson/chemio/rdkit_io.py`.
- [x] Update `tests/test_mol_interoperability_p0.py` orientation contract and add regression tests for double-chiral hand-drawn export, SMILES/MOL Y-axis round-trip, and isolated-worker V2000 header integrity.
- [x] Update `tests/test_geometry3d_stereochemistry.py` Qt Y-down expectation for manual wedge test.
- [x] Run targeted verification (`compileall`, MOL/stereo/ChemName/geometry3d/Clean2D-wedge/identity/architecture tests, Ruff scoped, `git diff --check`).
- [x] Re-run `repro_mol_stereo.py` (default isolated worker and direct RDKit modes) and verify all cases PASS.
- [x] Summarize findings, verification, and open items for the owner (ready to test the owner's specific failing molecule).
