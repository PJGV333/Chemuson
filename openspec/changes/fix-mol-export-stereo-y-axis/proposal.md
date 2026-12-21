# Proposal — Fix MOL export stereochemistry (Y-axis orientation & V2000 header)

## Context
During pre-stable stabilization of ChemUSON (`0.3.0-beta.4`), users observed that exported `.mol` files appeared vertically reflected and inverted stereochemistry. Reproduction with double-chiral molecules (`(2R,3R)-2,3-dichlorobutane` and `(2S,3S)-tartaric acid`) drawn directly in Qt canvas coordinates (`+Y` downward) confirmed two concrete defects:

1. **Missing Y-axis inversion at the ChemIO boundary:** ChemUSON's Qt `QGraphicsScene` uses `+Y` downward (only uniform zoom scaling is applied in `canvas_view.py`). MOL V2000, SDF, and RDKit 2D conformers use `+Y` upward. Because neither ChemIO export nor ChemIO import negated `y`, hand-drawn chiral molecules exported inverted enantiomers (`(2R,3R)` -> `(2S,3S)`), `molgraph_to_smiles` and `ChemName.iupac_name` returned the opposite enantiomer, and SMILES/MOL-imported molecules rendered vertically mirrored on the Qt canvas.
2. **Stripped V2000 header line on the isolated worker MOL export path:** `molgraph_to_molblock_isolated()` in `src/chemuson/chemio/rdkit_safe.py:145` called `.strip()` on RDKit's `MolToMolBlock` output, removing the leading blank title line so the counts line shifted from line 4 to line 3. Strict V2000 parsers (including RDKit `Chem.MolFromMolBlock`) fail with `Cannot convert ' 1.' to unsigned int on line 4`.

## Scope
- In scope:
  - `src/chemuson/chemio/rdkit_io.py`
  - `src/chemuson/chemio/rdkit_safe.py`
  - `tests/test_mol_interoperability_p0.py` (update the mistaken orientation assertion + add regression tests for double-chiral hand-drawn export, Y-axis round-trip, and isolated-worker V2000 header integrity)
  - This OpenSpec directory (`openspec/changes/fix-mol-export-stereo-y-axis/`)
- Out of scope:
  - `src/chemuson/clean2d/` heuristics or `clean2d_isolated`
  - `src/chemuson/chemname/` naming rules (ChemName only benefits automatically if `stereo_descriptors_for_chain` receives Y-up coordinates, verified via targeted tests)
  - `src/chemuson/chemio/persistence.py` (`.cmsn` format unchanged)
  - `src/chemuson/chemio/cml_io.py` (pass-through Y-agnostic)
  - `src/chemuson/gui/` rendering/mixins (Qt stays `+Y` downward)
  - `src/chemuson/geometry3d/` (keep `flip_y=False` for 3D worker requests in this change)
  - External dependencies or `architecture/modules.yml`
