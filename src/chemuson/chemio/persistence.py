"""Persistencia del estado del editor en archivos `.cmsn`.

Este módulo serializa y deserializa el modelo químico y los elementos
de la interfaz para reconstruir el lienzo al abrir un archivo.
"""

from __future__ import annotations
import json
import os
from copy import deepcopy
from typing import Any, Dict, List, Protocol
from chemuson.core.model import MolGraph, BondStyle, BondStereo
from chemuson.chemio import stereo_sync


class PersistenceDocument(Protocol):
    """Structural document surface required to serialize and restore CMSN files."""

    model: MolGraph

    def get_persistence_data(self) -> Dict[str, Any]: ...

    def load_persistence_data(self, data: Dict[str, Any]) -> None: ...

    def rebuild_persistence_view(self) -> None: ...

class PersistenceManager:
    """Gestiona el guardado y carga de archivos `.cmsn` de Chemuson."""
    
    VERSION = "0.1.0"

    @staticmethod
    def _parse_bond_style(bond_data: Dict[str, Any]) -> BondStyle:
        """Resuelve el estilo de enlace aceptando llaves nuevas y legadas."""
        raw_style = bond_data.get("style")
        if raw_style is None:
            raw_style = bond_data.get("type", BondStyle.PLAIN.value)
        try:
            return BondStyle(raw_style)
        except Exception:
            return BondStyle.PLAIN

    @staticmethod
    def _parse_bond_stereo(bond_data: Dict[str, Any]) -> BondStereo:
        """Resuelve estereoquímica de enlace con fallback seguro."""
        raw_stereo = bond_data.get("stereo", BondStereo.NONE.value)
        try:
            return BondStereo(raw_stereo)
        except Exception:
            return BondStereo.NONE

    @staticmethod
    def _parse_pi_offset_sign(bond_data: Dict[str, Any]) -> int | None:
        """Normaliza orientación manual de dobles enlaces (+1/-1)."""
        raw_sign = bond_data.get("pi_offset_sign")
        try:
            parsed = int(raw_sign)
        except Exception:
            return None
        return parsed if parsed in {-1, 1} else None

    @staticmethod
    def _infer_coordination_donor(
        graph: MolGraph,
        a1_id: int,
        a2_id: int,
        preferred: Any = None,
    ) -> int:
        """Infere donador para enlaces coordinativos cuando no está serializado."""
        try:
            preferred_id = int(preferred) if preferred is not None else None
        except Exception:
            preferred_id = None
        if preferred_id in {a1_id, a2_id}:
            return preferred_id
        atom1 = graph.atoms.get(a1_id)
        atom2 = graph.atoms.get(a2_id)
        a1_is_center = bool(getattr(atom1, "is_coordination_center", False))
        a2_is_center = bool(getattr(atom2, "is_coordination_center", False))
        if a1_is_center and not a2_is_center:
            return a2_id
        if a2_is_center and not a1_is_center:
            return a1_id
        return a1_id

    @staticmethod
    def save_to_dict(document: PersistenceDocument) -> Dict[str, Any]:
        """Serializa el estado del canvas y su modelo en un diccionario.

        Args:
            document: Documento activo de Chemuson.

        Returns:
            Diccionario serializable con información de modelo y GUI.

        Side Effects:
            No tiene efectos laterales; solo lee el estado del canvas.
        """
        graph = document.model
        
        # 1. Serializar MolGraph (átomos y enlaces)
        atoms_data = []
        for atom in graph.atoms.values():
            atoms_data.append({
                "id": atom.id,
                "element": atom.element,
                "x": atom.x,
                "y": atom.y,
                "charge": atom.charge,
                "formal_charge": int(getattr(atom, "formal_charge", atom.charge)),
                "isotope": atom.isotope,
                "radical_electrons": int(getattr(atom, "radical_electrons", 0) or 0),
                "oxidation_state": getattr(atom, "oxidation_state", None),
                "stereo_cip": getattr(atom, "stereo_cip", None),
                "stereo_axial": getattr(atom, "stereo_axial", None),
                "stereo_helical": getattr(atom, "stereo_helical", None),
                "stereo_si_re": getattr(atom, "stereo_si_re", None),
                "explicit_h": atom.explicit_h,
                "group_h_cap": getattr(atom, "group_h_cap", None),
                "mapping": atom.mapping,
                "is_query": atom.is_query,
                "is_explicit": atom.is_explicit,
                "no_implicit": bool(getattr(atom, "no_implicit", False)),
                "label_scale": getattr(atom, "label_scale", None),
                "r_group_substituents": list(getattr(atom, "r_group_substituents", ()) or ()),
                "is_coordination_center": getattr(atom, "is_coordination_center", False),
                "sphere_radius": getattr(atom, "sphere_radius", None),
                "sphere_color": getattr(atom, "sphere_color", None),
                "sphere_filled": bool(getattr(atom, "sphere_filled", True)),
                "sphere_transparent": bool(getattr(atom, "sphere_transparent", False)),
                "opacity": getattr(atom, "opacity", None),
            })
            
        bonds_data = []
        for bond in graph.bonds.values():
            bonds_data.append({
                "id": bond.id,
                "a1_id": bond.a1_id,
                "a2_id": bond.a2_id,
                "order": bond.order,
                "style": bond.style.value,
                "type": bond.style.value,
                "stereo": bond.stereo.value,
                "stereo_ez": getattr(bond, "stereo_ez", None),
                "stereo_axial": getattr(bond, "stereo_axial", None),
                "stereo_endo_exo": getattr(bond, "stereo_endo_exo", None),
                "stereo_helical": getattr(bond, "stereo_helical", None),
                "is_aromatic": bond.is_aromatic,
                "display_order": bond.display_order,
                "is_query": bond.is_query,
                "ring_id": bond.ring_id,
                "length_px": bond.length_px,
                "stroke_px": bond.stroke_px,
                "color": bond.color,
                "donor_atom_id": getattr(bond, "donor_atom_id", None),
                "flex_curve_1": getattr(bond, "flex_curve_1", None),
                "flex_curve_2": getattr(bond, "flex_curve_2", None),
                "pi_offset_sign": getattr(bond, "pi_offset_sign", None),
                "opacity": getattr(bond, "opacity", None),
                # Clave opcional: ausente equivale a no declarado.
                **({"ez_from_drawing": True} if getattr(bond, "ez_from_drawing", False) else {}),
            })
            
        # 2. Serializar elementos del canvas (flechas, brackets, texto)
        canvas_data = document.get_persistence_data()
        
        # 3. Combinar todo en un único documento. El marcador describe la
        # convención, no cambia VERSION: una versión antigua sigue siendo 0.1.0.
        data = {
            "application": "Chemuson",
            "version": PersistenceManager.VERSION,
            "model": {
                "atoms": atoms_data,
                "bonds": bonds_data,
                "_next_atom_id": graph._next_atom_id,
                "_next_bond_id": graph._next_bond_id
            },
            "canvas": canvas_data
        }
        pending_reviews = list(getattr(document, "stereo_pending_reviews", []) or [])
        pending_contradictions = list(
            getattr(document, "stereo_pending_contradictions", []) or []
        )
        convention = getattr(document, "stereo_convention", None)
        if (
            not pending_reviews
            and not pending_contradictions
            and convention == stereo_sync.CURRENT_STEREO_CONVENTION
        ):
            data[stereo_sync.STEREO_CONVENTION_KEY] = convention
        if pending_reviews:
            data[stereo_sync.STEREO_PENDING_KEY] = deepcopy(pending_reviews)
        if pending_contradictions:
            data[stereo_sync.STEREO_PENDING_CONTRADICTIONS_KEY] = deepcopy(
                pending_contradictions
            )
        # Sin registrar aún los pendientes, el documento sigue siendo ambiguo.
        if not getattr(document, "stereo_needs_ez_scan", False):
            data[stereo_sync.EZ_CONVENTION_KEY] = stereo_sync.CURRENT_EZ_CONVENTION
            pending_ez = list(getattr(document, "stereo_pending_ez", []) or [])
            if pending_ez:
                data[stereo_sync.EZ_PENDING_KEY] = pending_ez
        return data

    @staticmethod
    def load_from_dict(data: Dict[str, Any], document: PersistenceDocument) -> List[Dict[str, Any]]:
        """Restaura el estado del canvas y el modelo desde un diccionario.

        Args:
            data: Diccionario de estado (resultado de `save_to_dict`).
            document: Documento donde se cargará la información.

        Returns:
            Lista de contradicciones estereoquímicas detectadas al abrir
            (`stereo_sync.contradictions_on_load`), vacía si no hay ninguna.
            La detección es no destructiva: el archivo y el modelo se quedan
            tal cual; la resolución la aplica el llamador (GUI) con comandos
            deshacibles.

        Raises:
            ValueError: Si el archivo no corresponde a Chemuson.

        Side Effects:
            Modifica el modelo y reconstruye la vista del canvas.
        """
        if data.get("application") != "Chemuson":
            raise ValueError("Not a valid Chemuson file")

        # La decisión es por molécula. Si el archivo trae una lista de
        # pendientes, esa lista manda: lo que no está en ella ya se resolvió o
        # se dibujó con la convención actual. Sólo un archivo sin marcador y
        # sin lista es ambiguo entero.
        has_pending_list = (
            stereo_sync.STEREO_PENDING_KEY in data
            or stereo_sync.STEREO_PENDING_CONTRADICTIONS_KEY in data
        )
        pending_reviews = deepcopy(data.get(stereo_sync.STEREO_PENDING_KEY, []) or [])
        pending_contradictions = deepcopy(
            data.get(stereo_sync.STEREO_PENDING_CONTRADICTIONS_KEY, []) or []
        )
        convention = data.get(stereo_sync.STEREO_CONVENTION_KEY)
        document.stereo_convention = (
            convention
            if convention == stereo_sync.CURRENT_STEREO_CONVENTION and not pending_reviews
            else None
        )
        document.stereo_pending_reviews = pending_reviews
        document.stereo_pending_contradictions = pending_contradictions
            
        # 1. Restaurar MolGraph
        document.model.clear()
        model_data = data.get("model", {})
        
        for atom_d in model_data.get("atoms", []):
            document.model.add_atom(
                element=atom_d["element"],
                x=atom_d["x"],
                y=atom_d["y"],
                atom_id=atom_d["id"],
                charge=atom_d.get("formal_charge", atom_d.get("charge", 0)),
                isotope=atom_d.get("isotope"),
                radical_electrons=int(atom_d.get("radical_electrons", 0) or 0),
                oxidation_state=atom_d.get("oxidation_state"),
                stereo_cip=atom_d.get("stereo_cip"),
                stereo_axial=atom_d.get("stereo_axial"),
                stereo_helical=atom_d.get("stereo_helical"),
                stereo_si_re=atom_d.get("stereo_si_re"),
                explicit_h=atom_d.get("explicit_h"),
                group_h_cap=atom_d.get("group_h_cap"),
                mapping=atom_d.get("mapping"),
                is_query=atom_d.get("is_query", False),
                is_explicit=atom_d.get("is_explicit", False),
                no_implicit=bool(atom_d.get("no_implicit", False)),
                label_scale=atom_d.get("label_scale"),
                r_group_substituents=atom_d.get("r_group_substituents") or (),
                is_coordination_center=atom_d.get("is_coordination_center", False),
                sphere_radius=atom_d.get("sphere_radius"),
                sphere_color=atom_d.get("sphere_color"),
                sphere_filled=bool(atom_d.get("sphere_filled", True)),
                sphere_transparent=bool(atom_d.get("sphere_transparent", False)),
                opacity=atom_d.get("opacity"),
            )
            
        for bond_d in model_data.get("bonds", []):
            a1_id = bond_d["a1_id"]
            a2_id = bond_d["a2_id"]
            style = PersistenceManager._parse_bond_style(bond_d)
            stereo = PersistenceManager._parse_bond_stereo(bond_d)
            donor = bond_d.get("donor_atom_id")
            if style == BondStyle.COORDINATION:
                donor = PersistenceManager._infer_coordination_donor(
                    document.model,
                    a1_id,
                    a2_id,
                    preferred=donor,
                )
            else:
                donor = None
            document.model.add_bond(
                a1_id=a1_id,
                a2_id=a2_id,
                order=bond_d.get("order", 1),
                bond_id=bond_d["id"],
                style=style,
                stereo=stereo,
                stereo_ez=bond_d.get("stereo_ez"),
                stereo_axial=bond_d.get("stereo_axial"),
                stereo_endo_exo=bond_d.get("stereo_endo_exo"),
                stereo_helical=bond_d.get("stereo_helical"),
                is_aromatic=bond_d.get("is_aromatic", False),
                display_order=bond_d.get("display_order"),
                is_query=bond_d.get("is_query", False),
                ring_id=bond_d.get("ring_id"),
                length_px=bond_d.get("length_px"),
                stroke_px=bond_d.get("stroke_px"),
                color=bond_d.get("color"),
                donor_atom_id=donor,
                flex_curve_1=bond_d.get("flex_curve_1"),
                flex_curve_2=bond_d.get("flex_curve_2"),
                pi_offset_sign=PersistenceManager._parse_pi_offset_sign(bond_d),
                ez_from_drawing=bond_d.get("ez_from_drawing") is True,
                opacity=bond_d.get("opacity"),
            )
            
        document.model._next_atom_id = model_data.get("_next_atom_id", document.model._next_atom_id)
        document.model._next_bond_id = model_data.get("_next_bond_id", document.model._next_bond_id)
        
        # 2. Restaurar elementos del canvas y preferencias visuales. Los
        # metadatos estereoquímicos están en la raíz, no en `canvas`; se
        # reinserta el estado después de la normalización del payload visual.
        document.load_persistence_data(data.get("canvas", {}))
        document.stereo_convention = (
            convention
            if convention == stereo_sync.CURRENT_STEREO_CONVENTION and not pending_reviews
            else None
        )
        document.stereo_pending_reviews = pending_reviews
        document.stereo_pending_contradictions = pending_contradictions
        document.stereo_needs_legacy_scan = not has_pending_list and (
            convention != stereo_sync.CURRENT_STEREO_CONVENTION
        )
        
        document.stereo_needs_ez_scan = (
            data.get(stereo_sync.EZ_CONVENTION_KEY) != stereo_sync.CURRENT_EZ_CONVENTION
        )
        document.stereo_pending_ez = stereo_sync.undeclared_double_bonds(
            document.model, set(data.get(stereo_sync.EZ_PENDING_KEY) or [])
        )

        # 3. Reconstrucción visual de moléculas en el lienzo
        document.rebuild_persistence_view()

        # 4. Verificación no destructiva de contradicciones CIP/E/Z heredadas
        # (documentos de beta.4 y anteriores: dibujo reflejado + CIP original).
        # Se comprueba el documento entero, también con lista de pendientes: esa
        # lista sólo decide por qué moléculas se pregunta el origen.
        # Una edición guardada mientras RDKit fallaba tampoco se corrige aquí: si
        # sus descriptores no coinciden con el dibujo, se pregunta.
        document.stereo_pending_contradictions = stereo_sync.current_contradictions(
            document.model, pending_contradictions
        )
        return list(document.stereo_pending_contradictions)

    @staticmethod
    def save_to_file(filepath: str, document: PersistenceDocument) -> None:
        """Guarda el estado del canvas en un archivo `.cmsn`.

        Args:
            filepath: Ruta de destino.
            document: Documento a serializar.

        Side Effects:
            Escribe en disco el archivo indicado.
        """
        data = PersistenceManager.save_to_dict(document)
        temp_path = f"{filepath}.tmp"
        with open(temp_path, 'w', encoding='utf-8') as f:
            json.dump(data, f, indent=2)
        os.replace(temp_path, filepath)

    @staticmethod
    def load_from_file(filepath: str, document: PersistenceDocument) -> List[Dict[str, Any]]:
        """Carga un archivo `.cmsn` y restaura el lienzo.

        Args:
            filepath: Ruta del archivo de entrada.
            document: Documento donde se cargará el estado.

        Returns:
            Contradicciones estereoquímicas detectadas al abrir (ver
            `load_from_dict`); el archivo nunca se reescribe.

        Side Effects:
            Lee desde disco y modifica el canvas.
        """
        with open(filepath, 'r', encoding='utf-8') as f:
            data = json.load(f)
        return PersistenceManager.load_from_dict(data, document)
