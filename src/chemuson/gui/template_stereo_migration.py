"""Revisión estereoquímica de bibliotecas de plantillas heredadas (beta.4).

Investigación de procedencia (OpenSpec fix-stereo-consistency-followup, punto 2):

- **Encabezado:** las plantillas guardadas desde el lienzo en beta.4 llevan el
  encabezado del worker RDKit desplazado por el bug de `strip()` de
  `94d13645`, que `normalize_molblock_header` rellena dejando la línea
  «RDKit          2D» como *título* (línea 0). Las plantillas externas
  conservan su encabezado original (título propio o vacío + línea de programa).
  Esta firma identifica plantillas generadas por ChemUSON beta.4.
- **SMILES guardado:** NO es evidencia fiable de correcta Y: pudo generarse con
  el mismo error (plantillas dibujadas a mano con cuñas: molblock y SMILES
  quedan reflejados de forma consistente). Un molblock reflejado-consistente es
  indistinguible de uno correcto mirando sólo los datos.
- **Escala:** ambas procedencias se exportan a la misma escala química; no
  discrimina.

Conclusión: **no existe migración automática inequívoca**. Las plantillas de
usuario con estereo y firma beta.4 (y las internamente inconsistentes) se marcan
`stereo_review` para revisión con vista previa y opción de reflejar; la
decisión final es del usuario. `flip_template_molblock_y` invierte la Y sin
tocar las cuñas y el SMILES se recalcula al aplicar la opción «reflejar».

La migración es idempotente: sólo corre mientras la biblioteca tenga
`version < STEREO_REVIEW_VERSION` y al correr actualiza la versión.
"""

from __future__ import annotations

from typing import Any, Callable, Dict, Optional

from chemuson.chemio import stereo_sync
from chemuson.chemio.rdkit_io import molfile_to_molgraph, smiles_to_molgraph
from chemuson.gui.template_builtins import builtin_template_specs
from chemuson.gui.template_conversion import safe_smiles

STEREO_REVIEW_VERSION = 2
# Marcador de raíz: el pase de revisión corre una sola vez por biblioteca.
# Las bibliotecas en versión 2 que esta rama pasó sin marcar (huérfanas) no
# tienen el marcador y se reconsideran; las ya paseadas no se reevalúan.
STEREO_REVIEW_PASS = 2


def _clean_key(value: str) -> str:
    return " ".join(str(value).strip().split()).lower()


def _review_pass_number(value: Any) -> int:
    try:
        return int(value or 0)
    except (TypeError, ValueError):
        return 0


def _builtin_keys(clean_name_fn: Callable[[str, str], str]) -> set:
    keys = set()
    for name, category, _graph in builtin_template_specs():
        keys.add((
            _clean_key(clean_name_fn(name, name)),
            _clean_key(clean_name_fn(category, category)),
        ))
    return keys


def is_beta4_canvas_molblock(molblock: str) -> bool:
    """¿El molblock lleva una de las firmas de exportación del lienzo beta.4?

    Firmas reconocidas (verificadas con plantillas reales de `94d13645`):
    - `Chemuson`/`Chemuson` como título y programa (writer de respaldo sin
      RDKit en el proceso padre, el camino habitual de beta.4).
    - Título «RDKit…2D» desplazado (bug de `strip()` del worker + relleno de
      `normalize_molblock_header`).

    Un MOL externo legítimo conserva su propio encabezado y no casa con
    ninguna de las dos firmas.
    """
    lines = str(molblock or "").splitlines()
    if len(lines) < 2:
        return False
    title = lines[0].strip()
    program = lines[1].strip()
    if title == "Chemuson" and program == "Chemuson":
        return True
    if title.startswith("RDKit") and title.endswith("2D"):
        return True
    return False


def _molblock_text_has_stereo(molblock: str) -> bool:
    """Chequeo textual barato del estereo V2000 (columnas correctas).

    Línea de enlace: código de estereo en `[9:12]` (1=cuña/up, 4=wavy/either,
    6=rayado/down). Línea de átomo: paridad en el carácter `[39]` (1/2).
    """
    try:
        from chemuson.chemio.rdkit_io import (
            _find_counts_line_index,
            _parse_counts,
        )

        lines = str(molblock or "").splitlines()
        counts_idx = _find_counts_line_index(lines)
        counts = _parse_counts(lines[counts_idx]) if counts_idx is not None else None
        if counts is None:
            return False
        atom_count, bond_count = counts
        atom_lines = lines[counts_idx + 1 : counts_idx + 1 + atom_count]
        bond_lines = lines[
            counts_idx + 1 + atom_count : counts_idx + 1 + atom_count + bond_count
        ]
        for line in bond_lines:
            try:
                if int(line[9:12].strip() or "0") in {1, 4, 6}:
                    return True
            except (TypeError, ValueError, IndexError):
                continue
        for line in atom_lines:
            try:
                if int(line[39:40].strip() or "0") in {1, 2}:
                    return True
            except (TypeError, ValueError, IndexError):
                continue
    except Exception:
        return False
    return False


def _smiles_text_has_stereo(smiles: str) -> bool:
    text = str(smiles or "")
    return any(token in text for token in ("@", "/", "\\"))


def _derived_vs_saved_stereo(molblock: str, smiles: str) -> Optional[bool]:
    """True si el dibujo del molblock y el SMILES guardado se contradicen.

    Devuelve None cuando la comparación no es computable (falta una parte o
    RDKit falla). Sólo se llama con plantillas que ya tienen estereo textual.
    """
    if not molblock or not smiles:
        return None
    try:
        graph = molfile_to_molgraph(molblock)
        cip, ez, error = stereo_sync.derive_drawing_descriptors(graph)
        if error:
            return None
        saved_graph = smiles_to_molgraph(smiles)
    except Exception:
        return None
    drawn_cip = sorted(cip.values())
    drawn_ez = sorted(ez.values())
    saved_cip = sorted(
        str(a.stereo_cip).strip().upper()
        for a in saved_graph.atoms.values()
        if str(getattr(a, "stereo_cip", None) or "").strip()
    )
    saved_ez = sorted(
        str(b.stereo_ez).strip().upper()
        for b in saved_graph.bonds.values()
        if str(getattr(b, "stereo_ez", None) or "").strip()
    )
    return (drawn_cip, drawn_ez) != (saved_cip, saved_ez)


def flag_legacy_stereo_templates(
    data: Dict[str, Any],
    *,
    clean_name_fn: Callable[[str, str], str] = lambda value, fallback: value,
) -> Dict[str, Any]:
    """Marca las plantillas heredadas con estereo para revisión humana.

    No se presume que un MOL externo sea correcto sólo por su encabezado: sin
    sello de convención actual toda entrada con estereo requiere revisión.
    Las entradas ya revisadas o creadas con la convención actual no se marcan.
    """
    report: Dict[str, Any] = {
        "changed": False,
        "flagged": [],
        "version_before": data.get("version"),
    }
    try:
        passed = int(data.get("stereo_review_pass", 0))
    except (TypeError, ValueError):
        passed = 0
    if passed >= STEREO_REVIEW_PASS and not any(
        template.get("stereo_inherited")
        and not template.get("stereo_clean")
        and not template.get("stereo_review")
        and not template.get("stereo_reviewed")
        and _review_pass_number(template.get("stereo_review_pass")) < STEREO_REVIEW_PASS
        for template in data.get("templates", [])
        if isinstance(template, dict)
    ):
        return report

    builtin_keys = _builtin_keys(clean_name_fn)
    for template in data.get("templates", []):
        if not isinstance(template, dict):
            continue
        if template.get("stereo_review"):
            continue
        if passed >= STEREO_REVIEW_PASS and _review_pass_number(
            template.get("stereo_review_pass")
        ) >= STEREO_REVIEW_PASS:
            continue
        if template.get("stereo_reviewed") and not template.get("stereo_clean"):
            # «Conservar» cierra la revisión sin convertirla en sello actual.
            continue
        if template.get("stereo_clean"):
            # Sello explícito de creación/reflejo con la convención actual.
            continue
        key = (
            _clean_key(clean_name_fn(str(template.get("name", "")), "")),
            _clean_key(clean_name_fn(str(template.get("category", "")), "")),
        )
        if key in builtin_keys:
            continue
        molblock = str(template.get("molblock") or "")
        smiles = str(template.get("smiles") or "")
        if not molblock:
            # Sin molblock no hay dibujo que reflejar; sólo SMILES no se marca.
            continue
        textual_stereo = (
            _molblock_text_has_stereo(molblock) or _smiles_text_has_stereo(smiles)
        )
        inconsistent = _derived_vs_saved_stereo(molblock, smiles)
        # La firma ayuda a documentar beta.4, pero no decide la procedencia.
        # Una molécula plana sin estereo no cambia al reflejarla y no se marca.
        if not (textual_stereo or inconsistent is True):
            continue
        template["stereo_review"] = True
        template["stereo_inherited"] = True
        template["stereo_review_pass"] = STEREO_REVIEW_PASS
        report["flagged"].append(str(template.get("id", "")))

    data["version"] = STEREO_REVIEW_VERSION
    data["stereo_review_pass"] = STEREO_REVIEW_PASS
    report["changed"] = bool(report["flagged"])
    return report


def flip_template_molblock_y(molblock: str) -> str:
    """Invierte la Y de las líneas de átomo de un MOL V2000, sin tocar cuñas.

    Las líneas de enlace (códigos de cuña/rayado) y el encabezado se conservan
    byte a byte; sólo se niega el campo Y de cada línea de átomo. Si la línea
    de conteo o las líneas de átomo no tienen el formato V2000 esperado, se
    devuelve el molblock sin cambios.
    """
    text = str(molblock or "").replace("\r\n", "\n").replace("\r", "\n")
    lines = text.split("\n")
    try:
        from chemuson.chemio.rdkit_io import _find_counts_line_index, _parse_counts

        counts_idx = _find_counts_line_index(lines)
        counts = _parse_counts(lines[counts_idx]) if counts_idx is not None else None
        if counts is None:
            return molblock
        atom_count, _bond_count = counts
        for i in range(counts_idx + 1, counts_idx + 1 + atom_count):
            line = lines[i]
            if len(line) < 34:
                return molblock
            y_field = line[10:20]
            try:
                y_value = -float(y_field)
            except ValueError:
                return molblock
            lines[i] = line[:10] + f"{y_value:>10.4f}" + line[20:]
    except Exception:
        return molblock
    return "\n".join(lines)


def template_flipped_smiles(molblock: str) -> str:
    """SMILES recalculado desde un molblock ya reflejado (tolerante a fallos)."""
    try:
        graph = molfile_to_molgraph(molblock)
        return safe_smiles(graph, molgraph_to_smiles_fn=_molgraph_to_smiles)
    except Exception:
        return ""


def _molgraph_to_smiles(graph) -> str:
    from chemuson.chemio.rdkit_io import molgraph_to_smiles

    return molgraph_to_smiles(graph)
