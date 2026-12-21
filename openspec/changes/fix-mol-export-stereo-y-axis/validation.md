# Validation — fix-mol-export-stereo-y-axis

- Date: 2026-12-21
- Branch: `fix/mol-export-stereo-y-axis` (base HEAD `94d1364589119e08964e1c8d341d3d8283fa2025`; changes committed as `4dc68b58` and validated by independent review — the earlier "uncommitted changes awaiting owner review" note is obsolete)
- Environment: `chem/bin/python` — Python 3.14.10, RDKit 2026.03.6, Qt 6.11.0, PyQt 6.11.0

## Modified & Added Files
- `src/chemuson/chemio/rdkit_io.py`: added `_flip_y_coord`; applied Y inversion symmetrically on export (`molgraph_to_rdkit_with_map`, `_molgraph_to_molfile_fallback`) and import (`_molfile_to_molgraph_fallback`, `rdkit_to_molgraph`); applied `normalize_molblock_header` to isolated-worker MOL export output.
- `src/chemuson/chemio/rdkit_safe.py`: added `flip_y: bool = False` to `_graph_request_payload` and enabled `flip_y=True` for MOL/SMILES/InChI/stereo-chain/3D perception isolated calls (leaving `clean2d_isolated` and `molecular_descriptors_isolated` unchanged); preserved the leading blank title line in `molgraph_to_molblock_isolated` (`raw_molblock.rstrip("\r\n")`).
- `tests/test_mol_interoperability_p0.py`: updated `exported_area < 0` orientation contract (Qt `+Y` down → MOL V2000 `+Y` up) and added 3 regression tests (`test_hand_drawn_double_chiral_mol_export_preserves_visual_cip` for `(2R,3R)-2,3-dichlorobutane` and `(2S,3S)-tartaric acid`, `test_isolated_worker_mol_export_preserves_v2000_header`, `test_smiles_import_flips_y_to_match_qt_canvas_and_roundtrips`).
- `tests/test_geometry3d_stereochemistry.py`: updated `test_manual_wedge_without_cip_metadata_is_interpreted_from_2d_graph` expectation from `"S"` to `"R"` (verified with RDKit: in Qt `+Y` down, `I(0,-1.5)` top, `Br(0,1.5)` bottom, `Cl(-1.5,0)` left, `F(1.5,0)` dashed-back is `(R)`).
- `openspec/changes/fix-mol-export-stereo-y-axis/{proposal,design,baseline,tasks,validation}.md` and `specs/mol-export-stereo-y-axis/spec.md`.

## Verification Results
- `repro_mol_stereo.py` (default isolated worker and `CHEMUSON_ENABLE_DIRECT_RDKIT=1`):
  - Hand-drawn `(2R,3R)-2,3-dichlorobutane`: exported MOL parsed by RDKit → `[(1, 'R'), (2, 'R')]`; fallback → `[(1, 'R'), (2, 'R')]`; `molgraph_to_smiles` → `C[C@@H](Cl)[C@@H](C)Cl`; `ChemName.iupac_name` → `(2R,3R)-2,3-dichlorobutane`; re-import preserves exact Qt Y-down coords and `('R', 'R')`.
  - Hand-drawn `(2S,3S)-tartaric acid`: exported MOL parsed by RDKit → `[(3, 'S'), (5, 'S')]`.
  - SMILES `C[C@H](Cl)[C@H](C)Cl` → ChemUSON (Y-down flipped to match RDKit visual orientation) → exported MOL (valid 3-line V2000 header, no `Cannot convert ' 1.'` error) → RDKit parses `[(1, 'S'), (3, 'S')]`.
- `chem/bin/python -m compileall -q src tests tools packaging`: PASS (exit 0)
- `chem/bin/ruff check src/chemuson/chemio/rdkit_io.py src/chemuson/chemio/rdkit_safe.py tests/test_mol_interoperability_p0.py tests/test_geometry3d_stereochemistry.py --select F401,F811,F821,E722,E741`: PASS (`All checks passed!`)
- `git diff --check`: PASS (exit 0)
- `chem/bin/python -m pytest tests/architecture -q`: `283 passed in 14.99s`
- `chem/bin/python -m pytest tests/test_mol_interoperability_p0.py tests/test_smiles_stereo_import.py tests/test_rdkit_roundtrip.py tests/test_molblock_normalization.py tests/test_rdkit_io_stereo_import.py tests/test_rdkit_strict_validation.py tests/test_stereo_advanced.py tests/test_chemname_pr28.py tests/test_projection_stereochemistry_contract.py -q`: `75 passed, 9 skipped in 30.60s`
- `chem/bin/python -m pytest tests/test_geometry3d_stereochemistry.py tests/test_rdkit_live_stream.py tests/test_rdkit_descriptors.py tests/test_geometry3d_commands.py tests/test_geometry3d_editing.py tests/test_chemname_pr28.py tests/test_chemname_acceptance.py tests/test_mol_interoperability_p0.py -q`: `139 passed, 5 skipped in 47.19s`
- `QT_QPA_PLATFORM=offscreen chem/bin/python -m pytest tests/test_molecular_identity_verification.py -q`: `10 passed in 5.19s`
- `XDG_CONFIG_HOME=/tmp/chemuson-test-config QT_QPA_PLATFORM=offscreen chem/bin/python -m pytest tests/test_clean2d_wedge_stereo.py -q`: `35 passed in 25.43s`
- Local note: Full `pytest -q` was NOT run (per `AGENT_TESTING_POLICY.md`). `tests/ci/expected_pytest_nodeids.txt` was NOT modified at that time (3 new test node IDs from `test_mol_interoperability_p0.py` plus the pre-existing 22-ID discrepancy documented in `AGENT_REPORT.md`); the manifest was later reconciled on branch `fix/stereo-consistency-followup` (75 insertions, 0 deletions) with the additions justified there.
