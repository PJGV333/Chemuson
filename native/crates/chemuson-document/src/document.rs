//! Documento: contenido, historial transaccional y revisiones.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::atomic::{AtomicU64, Ordering};

use serde_json::{Map, Value};

use crate::annotation::{Annotation, AnnotationId, AnnotationKind, Point};
use crate::graph::{Atom, AtomId, Bond, BondId, MolGraph};
use crate::numbering::Numbers;
use crate::settings::Settings;

/// Conjunto de objetos de un documento, por ejemplo una selección.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Selection {
    pub atoms: BTreeSet<AtomId>,
    pub bonds: BTreeSet<BondId>,
    pub annotations: BTreeSet<AnnotationId>,
}

impl Selection {
    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty() && self.bonds.is_empty() && self.annotations.is_empty()
    }
    pub fn len(&self) -> usize {
        self.atoms.len() + self.bonds.len() + self.annotations.len()
    }
    pub fn all(document: &Document) -> Self {
        Selection {
            atoms: document.graph().atoms().map(|a| a.id).collect(),
            bonds: document.graph().bonds().map(|b| b.id).collect(),
            annotations: document.annotations().map(|a| a.id).collect(),
        }
    }
    /// Descarta lo que ya no existe en el documento.
    pub fn retain_existing(&mut self, document: &Document) {
        self.atoms.retain(|id| document.graph().atom(*id).is_some());
        self.bonds.retain(|id| document.graph().bond(*id).is_some());
        self.annotations.retain(|id| document.annotation(*id).is_some());
    }
    /// Átomos seleccionados y extremos de los enlaces seleccionados.
    pub fn covered_atoms(&self, graph: &MolGraph) -> BTreeSet<AtomId> {
        let mut atoms = self.atoms.clone();
        for bond in self.bonds.iter().filter_map(|id| graph.bond(*id)) {
            atoms.extend([bond.a1_id, bond.a2_id]);
        }
        atoms
    }
    /// Añade los enlaces cuyos dos extremos están seleccionados.
    pub fn close_bonds(&mut self, graph: &MolGraph) {
        for atom in &self.atoms {
            for bond in graph.bonds_of(*atom) {
                if self.atoms.contains(&bond.other(*atom)) {
                    self.bonds.insert(bond.id);
                }
            }
        }
    }
}

/// Estado de revisión estereoquímica guardado con el documento.
#[derive(Clone, Debug, PartialEq)]
pub struct StereoState {
    /// El dibujo entero sigue la convención actual de cuñas.
    pub convention_current: bool,
    /// Moléculas heredadas cuya convención falta por decidir.
    pub pending_reviews: Vec<Value>,
    /// Descriptores guardados que no coinciden con el dibujo.
    pub contradictions: Vec<Value>,
    /// Dobles enlaces cuya geometría E/Z no se sabe si es intencionada.
    pub pending_ez: BTreeSet<BondId>,
    pub needs_ez_scan: bool,
}

impl Default for StereoState {
    fn default() -> Self {
        StereoState {
            convention_current: true,
            pending_reviews: Vec::new(),
            contradictions: Vec::new(),
            pending_ez: BTreeSet::new(),
            needs_ez_scan: false,
        }
    }
}

impl StereoState {
    pub fn needs_attention(&self) -> bool {
        !self.pending_reviews.is_empty() || !self.contradictions.is_empty()
    }
}

/// Contadores que sólo crecen; sirven para invalidar resultados derivados.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub struct Revisions {
    /// Elementos, cargas, órdenes de enlace y conectividad.
    pub topology: u64,
    /// Posiciones.
    pub geometry: u64,
    /// Cuñas y descriptores.
    pub stereo: u64,
    /// Colores, grosores, etiquetas y ajustes visuales.
    pub appearance: u64,
    /// Cualquier cambio.
    pub content: u64,
}

type Change<T> = (Option<Box<T>>, Option<Box<T>>);

/// Partes del documento que no son colecciones de objetos.
#[derive(Clone, Debug, PartialEq)]
struct Shared {
    settings: Settings,
    label_anchors: BTreeMap<AtomId, String>,
    stereo: StereoState,
    geometry3d: Option<Value>,
}

#[derive(Clone, Debug, Default)]
struct Step {
    id: u64,
    name: String,
    merge_key: Option<String>,
    atoms: BTreeMap<AtomId, Change<Atom>>,
    bonds: BTreeMap<BondId, Change<Bond>>,
    annotations: BTreeMap<AnnotationId, Change<Annotation>>,
    shared: Option<Change<Shared>>,
}

impl Step {
    fn is_empty(&self) -> bool {
        self.atoms.is_empty() && self.bonds.is_empty() && self.annotations.is_empty() && self.shared.is_none()
    }

    fn drop_unchanged(&mut self) {
        self.atoms.retain(|_, (before, after)| before != after);
        self.bonds.retain(|_, (before, after)| before != after);
        self.annotations.retain(|_, (before, after)| before != after);
        if self.shared.as_ref().is_some_and(|(before, after)| before == after) {
            self.shared = None;
        }
    }

    /// Memoria aproximada; las imágenes cuentan porque el paso las retiene.
    fn cost(&self) -> usize {
        let image = |change: &Change<Annotation>| {
            [&change.0, &change.1]
                .into_iter()
                .flatten()
                .map(|a| match &a.kind {
                    AnnotationKind::Image(image) => image.data.len() + 256,
                    _ => 1024,
                })
                .max()
                .unwrap_or(0)
        };
        self.atoms.len() * 700
            + self.bonds.len() * 700
            + self.annotations.values().map(image).sum::<usize>()
            + usize::from(self.shared.is_some()) * 4096
    }

    fn touched(&self) -> Selection {
        Selection {
            atoms: self.atoms.keys().copied().collect(),
            bonds: self.bonds.keys().copied().collect(),
            annotations: self.annotations.keys().copied().collect(),
        }
    }

    fn absorb(&mut self, next: Step) {
        fn merge<K: Ord, T>(into: &mut BTreeMap<K, Change<T>>, from: BTreeMap<K, Change<T>>) {
            for (key, (before, after)) in from {
                into.entry(key).or_insert((before, None)).1 = after;
            }
        }
        merge(&mut self.atoms, next.atoms);
        merge(&mut self.bonds, next.bonds);
        merge(&mut self.annotations, next.annotations);
        if let Some((before, after)) = next.shared {
            self.shared.get_or_insert((before, None)).1 = after;
        }
    }
}

const MAX_STEPS: usize = 500;
const MAX_HISTORY_BYTES: usize = 256 << 20;

static NEXT_UID: AtomicU64 = AtomicU64::new(1);

#[derive(Clone, Debug)]
pub struct Document {
    uid: u64,
    graph: MolGraph,
    /// Números traídos del documento del que se copió.
    numbers: Option<Numbers>,
    annotations: BTreeMap<AnnotationId, Annotation>,
    next_annotation_id: AnnotationId,
    shared: Shared,
    pub(crate) extra_root: Map<String, Value>,
    pub(crate) extra_model: Map<String, Value>,
    pub(crate) extra_canvas: Map<String, Value>,
    pub(crate) extra_annotations: Map<String, Value>,
    revisions: Revisions,
    open: Option<Step>,
    depth: usize,
    undo: Vec<Step>,
    redo: Vec<Step>,
    next_step: u64,
    saved_step: Option<u64>,
}

impl Default for Document {
    fn default() -> Self {
        Self::new()
    }
}

impl Document {
    pub fn new() -> Self {
        Document {
            uid: NEXT_UID.fetch_add(1, Ordering::Relaxed),
            graph: MolGraph::new(),
            numbers: None,
            annotations: BTreeMap::new(),
            next_annotation_id: 1,
            shared: Shared {
                settings: Settings::default(),
                label_anchors: BTreeMap::new(),
                stereo: StereoState::default(),
                geometry3d: None,
            },
            extra_root: Map::new(),
            extra_model: Map::new(),
            extra_canvas: Map::new(),
            extra_annotations: Map::new(),
            revisions: Revisions::default(),
            open: None,
            depth: 0,
            undo: Vec::new(),
            redo: Vec::new(),
            next_step: 1,
            saved_step: Some(0),
        }
    }

    /// Identificador del documento en este proceso: un resultado asíncrono
    /// sólo puede aplicarse al documento que lo pidió.
    pub fn uid(&self) -> u64 {
        self.uid
    }
    pub fn graph(&self) -> &MolGraph {
        &self.graph
    }
    pub fn annotations(&self) -> impl ExactSizeIterator<Item = &Annotation> + DoubleEndedIterator + Clone {
        self.annotations.values()
    }
    pub fn annotation(&self, id: AnnotationId) -> Option<&Annotation> {
        self.annotations.get(&id)
    }
    /// Números de átomos y estructuras.
    pub fn numbers(&self) -> Numbers {
        self.numbers.clone().unwrap_or_else(|| crate::numbering::numbers(&self.graph))
    }

    pub(crate) fn keep_numbers(&mut self, numbers: Numbers) {
        self.numbers = Some(numbers);
    }

    pub fn settings(&self) -> &Settings {
        &self.shared.settings
    }
    pub fn label_anchors(&self) -> &BTreeMap<AtomId, String> {
        &self.shared.label_anchors
    }
    pub fn stereo(&self) -> &StereoState {
        &self.shared.stereo
    }
    pub fn geometry3d(&self) -> Option<&Value> {
        self.shared.geometry3d.as_ref()
    }
    pub fn revisions(&self) -> Revisions {
        self.revisions
    }
    pub fn is_empty(&self) -> bool {
        self.graph.is_empty() && self.annotations.is_empty()
    }

    // --- Transacciones -------------------------------------------------

    /// Abre un paso del historial. Los pasos anidados se unen al exterior.
    pub fn begin(&mut self, name: &str) {
        self.depth += 1;
        if self.open.is_none() {
            self.open = Some(Step { name: name.to_owned(), ..Step::default() });
        }
    }

    pub fn commit(&mut self) -> bool {
        self.commit_with(None)
    }

    /// Como `commit`, pero se une al paso anterior si tiene la misma clave.
    pub fn commit_merging(&mut self, key: &str) -> bool {
        self.commit_with(Some(key.to_owned()))
    }

    fn commit_with(&mut self, merge_key: Option<String>) -> bool {
        self.depth = self.depth.saturating_sub(1);
        if self.depth > 0 {
            return self.open.as_ref().is_some_and(|step| !step.is_empty());
        }
        let Some(mut step) = self.open.take() else {
            return false;
        };
        for (id, change) in &mut step.atoms {
            change.1 = self.graph.atom(*id).cloned().map(Box::new);
        }
        for (id, change) in &mut step.bonds {
            change.1 = self.graph.bond(*id).cloned().map(Box::new);
        }
        for (id, change) in &mut step.annotations {
            change.1 = self.annotations.get(id).cloned().map(Box::new);
        }
        if let Some(change) = &mut step.shared {
            change.1 = Some(Box::new(self.shared.clone()));
        }
        step.drop_unchanged();
        if step.is_empty() {
            return false;
        }
        self.redo.clear();
        step.id = self.next_step;
        self.next_step += 1;
        step.merge_key = merge_key;
        let saved_here = self.saved_step == Some(self.current_step());
        match self.undo.last_mut() {
            Some(last) if step.merge_key.is_some() && last.merge_key == step.merge_key && !saved_here => {
                last.id = step.id;
                last.absorb(step);
            }
            _ => self.undo.push(step),
        }
        let mut cost = 0;
        let keep = self
            .undo
            .iter()
            .rev()
            .take(MAX_STEPS)
            .take_while(|step| {
                cost += step.cost();
                cost <= MAX_HISTORY_BYTES
            })
            .count()
            .max(1);
        if keep < self.undo.len() {
            let dropped = self.undo.len() - keep;
            // El estado guardado puede haber quedado fuera del historial.
            if self.saved_step.is_some_and(|saved| saved < self.undo[dropped - 1].id) {
                self.saved_step = None;
            }
            self.undo.drain(..dropped);
        }
        true
    }

    /// Completa el último paso con un cambio derivado de él, como un R/S que
    /// se recalcula al terminar de editar: se deshacen juntos.
    pub fn amend(&mut self, change: impl FnOnce(&mut Document)) {
        const KEY: &str = "ajuste derivado";
        if self.is_open() {
            return change(self);
        }
        let redo = std::mem::take(&mut self.redo);
        let joins = !self.undo.is_empty() && self.is_modified();
        let previous = match self.undo.last_mut() {
            Some(last) if joins => last.merge_key.replace(KEY.to_owned()),
            _ => None,
        };
        self.begin("Actualizar R/S y E/Z");
        change(self);
        self.commit_with(joins.then(|| KEY.to_owned()));
        if let Some(last) = self.undo.last_mut().filter(|_| joins) {
            last.merge_key = previous;
        }
        self.redo = redo;
    }

    /// Anota el resultado de una comprobación. No es una edición: no se puede
    /// deshacer ni obliga a guardar.
    pub fn set_review(&mut self, stereo: StereoState) {
        if self.shared.stereo != stereo {
            self.shared.stereo = stereo;
            self.revisions.stereo += 1;
        }
    }

    /// Descarta el paso abierto y restaura el estado anterior.
    pub fn rollback(&mut self) {
        self.depth = 0;
        if let Some(step) = self.open.take() {
            self.apply(&step, false);
        }
    }

    pub fn is_open(&self) -> bool {
        self.open.is_some()
    }

    /// Ejecuta una operación como un solo paso; si falla, no deja rastro.
    pub fn transact<T, E>(
        &mut self,
        name: &str,
        operation: impl FnOnce(&mut Document) -> Result<T, E>,
    ) -> Result<T, E> {
        self.begin(name);
        match operation(self) {
            Ok(value) => {
                self.commit();
                Ok(value)
            }
            Err(error) => {
                self.rollback();
                Err(error)
            }
        }
    }

    fn apply(&mut self, step: &Step, forward: bool) {
        fn pick<T>(change: &Change<T>, forward: bool) -> &Option<Box<T>> {
            if forward {
                &change.1
            } else {
                &change.0
            }
        }
        // Enlaces fuera, átomos dentro, átomos fuera, enlaces dentro.
        for id in step.bonds.keys() {
            self.graph.take_bond(*id);
        }
        for change in step.atoms.values() {
            if let Some(atom) = pick(change, forward) {
                self.graph.put_atom((**atom).clone());
            }
        }
        for (id, change) in &step.atoms {
            if pick(change, forward).is_none() {
                self.graph.take_atom(*id);
            }
        }
        for change in step.bonds.values() {
            if let Some(bond) = pick(change, forward) {
                self.graph.put_bond((**bond).clone());
            }
        }
        for (id, change) in &step.annotations {
            match pick(change, forward) {
                Some(annotation) => self.annotations.insert(*id, (**annotation).clone()),
                None => self.annotations.remove(id),
            };
        }
        if let Some(shared) = step.shared.as_ref().and_then(|change| pick(change, forward).as_ref()) {
            self.shared = (**shared).clone();
        }
        let r = &mut self.revisions;
        r.topology += 1;
        r.geometry += 1;
        r.stereo += 1;
        r.appearance += 1;
        r.content += 1;
    }

    pub fn can_undo(&self) -> bool {
        !self.undo.is_empty()
    }
    pub fn can_redo(&self) -> bool {
        !self.redo.is_empty()
    }
    pub fn undo_name(&self) -> Option<&str> {
        self.undo.last().map(|step| step.name.as_str())
    }
    pub fn redo_name(&self) -> Option<&str> {
        self.redo.last().map(|step| step.name.as_str())
    }

    /// Deshace un paso y devuelve los objetos afectados.
    pub fn undo(&mut self) -> Option<Selection> {
        if self.open.is_some() {
            self.rollback();
        }
        let step = self.undo.pop()?;
        self.apply(&step, false);
        let touched = step.touched();
        self.redo.push(step);
        Some(touched)
    }

    pub fn redo(&mut self) -> Option<Selection> {
        if self.open.is_some() {
            return None;
        }
        let step = self.redo.pop()?;
        self.apply(&step, true);
        let touched = step.touched();
        self.undo.push(step);
        Some(touched)
    }

    fn current_step(&self) -> u64 {
        self.undo.last().map_or(0, |step| step.id)
    }

    pub fn is_modified(&self) -> bool {
        self.saved_step != Some(self.current_step())
    }
    pub fn mark_saved(&mut self) {
        self.saved_step = Some(self.current_step());
    }
    /// Documento recuperado o importado: hay contenido sin guardar.
    pub fn mark_unsaved(&mut self) {
        self.saved_step = None;
    }
    pub fn clear_history(&mut self) {
        self.undo.clear();
        self.redo.clear();
        self.open = None;
        self.depth = 0;
        self.saved_step = Some(0);
    }

    // --- Cambios elementales -------------------------------------------

    /// Un cambio suelto, sin paso abierto, es un paso completo.
    fn standalone<T>(&mut self, name: &str, change: impl FnOnce(&mut Self) -> T) -> T {
        self.begin(name);
        let value = change(self);
        self.commit();
        value
    }

    fn remember_atom(&mut self, id: AtomId) {
        let step = self.open.as_mut().expect("dentro de un paso");
        step.atoms.entry(id).or_insert_with(|| (self.graph.atom(id).cloned().map(Box::new), None));
    }
    fn remember_bond(&mut self, id: BondId) {
        let step = self.open.as_mut().expect("dentro de un paso");
        step.bonds.entry(id).or_insert_with(|| (self.graph.bond(id).cloned().map(Box::new), None));
    }
    fn remember_annotation(&mut self, id: AnnotationId) {
        let step = self.open.as_mut().expect("dentro de un paso");
        step.annotations
            .entry(id)
            .or_insert_with(|| (self.annotations.get(&id).cloned().map(Box::new), None));
    }

    pub fn add_atom(&mut self, mut atom: Atom) -> AtomId {
        atom.normalize();
        atom.id = 0;
        self.standalone("Añadir átomo", |doc| {
            let id = doc.graph.next_atom_id.max(1);
            doc.remember_atom(id);
            doc.graph.put_atom(atom);
            doc.revisions.topology += 1;
            doc.revisions.geometry += 1;
            doc.revisions.content += 1;
            id
        })
    }

    /// Añade un enlace; `None` si falta un extremo o ya estaban unidos.
    pub fn add_bond(&mut self, mut bond: Bond) -> Option<BondId> {
        bond.normalize();
        bond.id = 0;
        if bond.a1_id == bond.a2_id
            || self.graph.atom(bond.a1_id).is_none()
            || self.graph.atom(bond.a2_id).is_none()
            || self.graph.bond_between(bond.a1_id, bond.a2_id).is_some()
        {
            return None;
        }
        self.standalone("Añadir enlace", |doc| {
            doc.remember_bond(doc.graph.next_bond_id.max(1));
            doc.revisions.topology += 1;
            doc.revisions.stereo += 1;
            doc.revisions.content += 1;
            doc.graph.put_bond(bond)
        })
    }

    pub fn edit_atom(&mut self, id: AtomId, change: impl FnOnce(&mut Atom)) {
        if self.graph.atom(id).is_none() {
            return;
        }
        self.standalone("Editar átomo", |doc| {
            doc.remember_atom(id);
            let atom = doc.graph.atom_mut(id).expect("comprobado");
            let old = atom.clone();
            change(atom);
            atom.normalize();
            atom.id = id;
            let (moved, same) = (
                atom.x != old.x || atom.y != old.y,
                atom.stereo_cip == old.stereo_cip && atom.stereo_axial == old.stereo_axial,
            );
            let probe = Atom {
                x: atom.x,
                y: atom.y,
                stereo_cip: atom.stereo_cip.clone(),
                stereo_axial: atom.stereo_axial.clone(),
                label_scale: atom.label_scale,
                opacity: atom.opacity,
                sphere_color: atom.sphere_color.clone(),
                sphere_radius: atom.sphere_radius,
                is_explicit: atom.is_explicit,
                ..old
            };
            let chemical = probe != *atom;
            let r = &mut doc.revisions;
            r.geometry += u64::from(moved);
            r.stereo += u64::from(!same);
            r.topology += u64::from(chemical);
            r.appearance += u64::from(!moved || chemical);
            r.content += 1;
        });
    }

    pub fn move_atom(&mut self, id: AtomId, x: f64, y: f64) {
        if self.graph.atom(id).is_none_or(|atom| atom.x == x && atom.y == y) {
            return;
        }
        self.standalone("Mover", |doc| {
            doc.remember_atom(id);
            let atom = doc.graph.atom_mut(id).expect("comprobado");
            atom.x = x;
            atom.y = y;
            doc.revisions.geometry += 1;
            doc.revisions.content += 1;
        });
    }

    pub fn edit_bond(&mut self, id: BondId, change: impl FnOnce(&mut Bond)) {
        let Some(old) = self.graph.bond(id).cloned() else {
            return;
        };
        self.standalone("Editar enlace", |doc| {
            doc.remember_bond(id);
            let mut bond = old.clone();
            change(&mut bond);
            bond.id = id;
            bond.normalize();
            // Invertir el sentido está permitido; cambiar de átomos, no.
            if (bond.a1_id.min(bond.a2_id), bond.a1_id.max(bond.a2_id))
                != (old.a1_id.min(old.a2_id), old.a1_id.max(old.a2_id))
            {
                (bond.a1_id, bond.a2_id) = (old.a1_id, old.a2_id);
            }
            let r = &mut doc.revisions;
            let topology = bond.order != old.order
                || bond.is_aromatic != old.is_aromatic
                || bond.style.affects_valence() != old.style.affects_valence();
            let stereo = bond.style != old.style
                || bond.stereo != old.stereo
                || bond.a1_id != old.a1_id
                || bond.stereo_ez != old.stereo_ez;
            r.topology += u64::from(topology);
            r.stereo += u64::from(stereo || topology);
            r.appearance += 1;
            r.content += 1;
            if (bond.a1_id, bond.a2_id) == (old.a1_id, old.a2_id) {
                *doc.graph.bond_mut(id).expect("comprobado") = bond;
            } else {
                doc.graph.put_bond(bond);
            }
        });
    }

    pub fn remove_bond(&mut self, id: BondId) -> bool {
        if self.graph.bond(id).is_none() {
            return false;
        }
        self.standalone("Borrar enlace", |doc| {
            doc.remember_bond(id);
            doc.graph.take_bond(id);
            let detached: Vec<AnnotationId> = doc
                .annotations
                .values()
                .filter(|a| matches!(&a.kind, AnnotationKind::Wavy(w) if w.bond == Some(id)))
                .map(|a| a.id)
                .collect();
            for annotation in detached {
                doc.remove_annotation(annotation);
            }
            doc.revisions.topology += 1;
            doc.revisions.stereo += 1;
            doc.revisions.content += 1;
        });
        true
    }

    /// Quita un átomo con sus enlaces y todo lo que depende de él.
    pub fn remove_atom(&mut self, id: AtomId) -> bool {
        if self.graph.atom(id).is_none() {
            return false;
        }
        self.standalone("Borrar átomo", |doc| {
            for bond in doc.graph.incident(id).to_vec() {
                doc.remove_bond(bond);
            }
            let attached: Vec<AnnotationId> = doc
                .annotations
                .values()
                .filter(|a| matches!(&a.kind, AnnotationKind::Wavy(w) if w.atom == id))
                .map(|a| a.id)
                .collect();
            for annotation in attached {
                doc.remove_annotation(annotation);
            }
            if doc.shared.label_anchors.contains_key(&id) {
                doc.set_label_anchor(id, None);
            }
            doc.remember_atom(id);
            doc.graph.take_atom(id);
            doc.revisions.topology += 1;
            doc.revisions.content += 1;
        });
        true
    }

    pub fn add_annotation(&mut self, mut annotation: Annotation) -> AnnotationId {
        self.standalone("Añadir objeto", |doc| {
            let id = doc.next_annotation_id;
            doc.next_annotation_id += 1;
            annotation.id = id;
            doc.remember_annotation(id);
            doc.annotations.insert(id, annotation);
            doc.revisions.appearance += 1;
            doc.revisions.content += 1;
            id
        })
    }

    pub fn edit_annotation(&mut self, id: AnnotationId, change: impl FnOnce(&mut Annotation)) {
        if !self.annotations.contains_key(&id) {
            return;
        }
        self.standalone("Editar objeto", |doc| {
            doc.remember_annotation(id);
            let annotation = doc.annotations.get_mut(&id).expect("comprobado");
            change(annotation);
            annotation.id = id;
            doc.revisions.appearance += 1;
            doc.revisions.content += 1;
        });
    }

    pub fn remove_annotation(&mut self, id: AnnotationId) -> bool {
        if !self.annotations.contains_key(&id) {
            return false;
        }
        self.standalone("Borrar objeto", |doc| {
            doc.remember_annotation(id);
            doc.annotations.remove(&id);
            doc.revisions.appearance += 1;
            doc.revisions.content += 1;
        });
        true
    }

    fn edit_shared(&mut self, name: &str, change: impl FnOnce(&mut Shared)) {
        self.standalone(name, |doc| {
            let step = doc.open.as_mut().expect("dentro de un paso");
            step.shared.get_or_insert_with(|| (Some(Box::new(doc.shared.clone())), None));
            change(&mut doc.shared);
            doc.revisions.content += 1;
        });
    }

    pub fn edit_settings(&mut self, change: impl FnOnce(&mut Settings)) {
        self.edit_shared("Cambiar ajustes", |shared| change(&mut shared.settings));
        self.revisions.appearance += 1;
    }

    pub fn edit_stereo(&mut self, change: impl FnOnce(&mut StereoState)) {
        self.edit_shared("Revisar estereoquímica", |shared| change(&mut shared.stereo));
        self.revisions.stereo += 1;
    }

    pub fn set_geometry3d(&mut self, geometry: Option<Value>) {
        if self.shared.geometry3d != geometry {
            self.edit_shared("Geometría 3D", |shared| shared.geometry3d = geometry);
        }
    }

    pub fn set_label_anchor(&mut self, atom: AtomId, anchor: Option<String>) {
        if self.shared.label_anchors.get(&atom) != anchor.as_ref() {
            self.edit_shared("Cambiar ancla", |shared| match anchor {
                Some(anchor) => _ = shared.label_anchors.insert(atom, anchor),
                None => _ = shared.label_anchors.remove(&atom),
            });
            self.revisions.appearance += 1;
        }
    }

    // --- Carga ---------------------------------------------------------

    pub(crate) fn graph_mut(&mut self) -> &mut MolGraph {
        &mut self.graph
    }
    pub(crate) fn load_annotation(&mut self, mut annotation: Annotation) {
        annotation.id = self.next_annotation_id;
        self.next_annotation_id += 1;
        self.annotations.insert(annotation.id, annotation);
    }
    pub(crate) fn load_shared(
        &mut self,
        settings: Settings,
        label_anchors: BTreeMap<AtomId, String>,
        stereo: StereoState,
        geometry3d: Option<Value>,
    ) {
        self.shared = Shared { settings, label_anchors, stereo, geometry3d };
    }

    // --- Operaciones sobre conjuntos -----------------------------------

    pub fn translate(&mut self, selection: &Selection, dx: f64, dy: f64) {
        self.map_selection("Mover", selection, |p| Point::new(p.x + dx, p.y + dy), 0.0);
    }

    pub fn rotate(&mut self, selection: &Selection, center: Point, degrees: f64) {
        self.map_selection("Girar", selection, |p| p.rotated(center, degrees), degrees);
    }

    /// Mueve átomos y anotaciones con la misma función de posición.
    pub fn map_selection(
        &mut self,
        name: &str,
        selection: &Selection,
        map: impl Fn(Point) -> Point,
        turn: f64,
    ) {
        self.begin(name);
        let atoms = selection.covered_atoms(&self.graph);
        for id in &atoms {
            if let Some(atom) = self.graph.atom(*id) {
                let p = map(Point::new(atom.x, atom.y));
                self.move_atom(*id, p.x, p.y);
            }
        }
        // Las marcas onduladas giran con su átomo aunque no estén marcadas.
        let mut annotations = selection.annotations.clone();
        if turn != 0.0 {
            for a in self.annotations.values() {
                if matches!(&a.kind, AnnotationKind::Wavy(w) if atoms.contains(&w.atom)) {
                    annotations.insert(a.id);
                }
            }
        }
        for id in &annotations {
            self.edit_annotation(*id, |annotation| annotation.map_points(&map, turn));
        }
        self.commit();
    }

    /// Borra una selección y los carbonos que se quedan sueltos sin etiqueta.
    pub fn remove_selection(&mut self, selection: &Selection) {
        self.begin("Borrar");
        let mut exposed = BTreeSet::new();
        for id in &selection.bonds {
            if let Some(bond) = self.graph.bond(*id) {
                exposed.extend([bond.a1_id, bond.a2_id]);
            }
            self.remove_bond(*id);
        }
        for id in &selection.atoms {
            exposed.extend(self.graph.neighbors(*id).map(|(_, atom)| atom.id));
            self.remove_atom(*id);
        }
        for id in &selection.annotations {
            self.remove_annotation(*id);
        }
        for id in exposed {
            if self.graph.is_orphan_carbon(id) {
                self.remove_atom(id);
            }
        }
        self.commit();
    }
}
