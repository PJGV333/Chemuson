# Design — ChemIO Y-axis boundary convention & V2000 header preservation

## Coordinate Convention
- **Internal `MolGraph` (Qt canvas, `.cmsn`, `.cml`, SVG/PNG/PDF rendering):** `+Y` points **downward** (screen coordinates).
- **External chemical formats (MOL V2000 / SDF / RDKit 2D conformers):** `+Y` points **upward** (standard Cartesian chemistry convention).
- **Wedge/hash direction:** Unchanged (`a1` is narrow tip / stereocenter, `a2` is wide end; matches `compute_wedge_points`, `BondDir.BEGINWEDGE`/`BEGINDASH`, and CTAB stereo codes `1`/`6`).

## Exact Transformation Points (zero double-flip)
1. **Export (`MolGraph` Y-down → chemical Y-up):**
   - `_normalized_molgraph_for_mol_export`: keeps **positive uniform scaling only** (no Y flip) so no downstream path can double-flip.
   - `molgraph_to_rdkit_with_map` (`rdkit_io.py`): writes `(atom.x, -atom.y, 0.0)` into the RDKit conformer.
   - `_molgraph_to_molfile_fallback` (`rdkit_io.py`): writes `_flip_y_coord(atom.y)` (avoiding `-0.0`).
   - `_graph_request_payload` (`rdkit_safe.py`): adds `flip_y: bool = False` keyword argument.
     - Enabled (`flip_y=True`) for: `molgraph_to_molblock_isolated`, `molgraph_to_smiles_isolated`, `molgraph_to_inchi_isolated`, `stereo_descriptors_for_chain`, `advanced_stereo_descriptors_for_chain`, `conformer_3d_isolated`, `conformer_3d_stream_isolated`, `optimize_3d_isolated`, `optimize_3d_stream_isolated` (so 3D stereochemistry perception matches canvas orientation and imported `stereo_cip`; explicit 3D `coordinates` payloads are untouched).
     - Remains `False` for: `molecular_descriptors_isolated`, `clean2d_isolated` (out of scope for this change).
2. **Import (chemical Y-up → `MolGraph` Y-down):**
   - `_molfile_to_molgraph_fallback` (`rdkit_io.py`): stores `(x, -y)`.
   - `rdkit_to_molgraph` (`rdkit_io.py`): stores `(pos.x, -pos.y)`.
   - Note: `_molfile_to_molgraph_with_stereo_metadata` still runs `run_rdkit_stereo_extract` on the **original unflipped Y-up `normalized` molblock**, so extracted `stereo_cip` / `stereo_ez` metadata match standard MOL V2000 stereochemistry directly.
3. **V2000 header preservation:**
   - `molgraph_to_molblock_isolated` (`rdkit_safe.py`): checks `if not raw_molblock.strip()` and returns `raw_molblock.rstrip("\r\n")` so the leading blank title line is never removed.
   - `molgraph_to_molfile` (`rdkit_io.py`): passes the isolated-worker result through `normalize_molblock_header(molblock)` before returning.

## Compatibility Notes
- `tests/test_mol_interoperability_p0.py::test_mol_export_uses_same_uniform_scale_in_rdkit_and_fallback` previously asserted `exported_area > 0` ("uniform positive scaling must not reflect the drawing"). Because Qt canvas is Y-down and MOL V2000 is Y-up, the correct invariant is opposite signed area (`exported_area < 0` when `original_area > 0`), uniform positive bond-length scaling, and identical output orientation across RDKit and fallback backends.
- `.cmsn` persistence format and existing saved drawings are untouched.
