# Specification — MOL export stereochemistry & Y-axis boundary

## Purpose
Ensure that ChemUSON's ChemIO boundary consistently translates between Qt screen coordinates (`+Y` downward) and standard chemical 2D coordinates (`+Y` upward in MOL V2000, SDF, and RDKit), and emits valid V2000 CTAB headers on all export paths.

## Requirements

### Requirement: Y-axis orientation consistency between Qt canvas and MOL V2000
- **Export:** When exporting a `MolGraph` (in Qt `+Y` downward coordinates) to MOL V2000 via any backend (direct RDKit, isolated RDKit worker, or internal fallback), atom Y coordinates SHALL be negated relative to canvas coordinates while preserving bond lengths under positive uniform scaling and preserving wedge/hash endpoint order.
- **Import:** When importing MOL V2000 or RDKit 2D conformer coordinates (`+Y` upward) into a `MolGraph`, atom Y coordinates SHALL be negated so the displayed structure on the Qt canvas matches standard 2D chemical orientation without vertical reflection.
- **CIP consistency:** A hand-drawn chiral molecule on the Qt canvas (including double-chiral molecules such as `(2R,3R)-2,3-dichlorobutane` and `(2S,3S)-tartaric acid`) SHALL retain its visually drawn `(R/S)` configuration when parsed by RDKit directly from the exported `.mol` file, when re-imported into ChemUSON, and when converted via `molgraph_to_smiles` or `stereo_descriptors_for_chain`.

### Requirement: Valid V2000 CTAB header on isolated-worker export
- `molgraph_to_molblock_isolated` SHALL NOT strip leading blank lines from RDKit's V2000 MolBlock output.
- Exported MOL V2000 strings from `molgraph_to_molfile` SHALL always contain 3 header lines before the counts line (counts line at 0-based index 3) and SHALL parse cleanly with `Chem.MolFromMolBlock`.
