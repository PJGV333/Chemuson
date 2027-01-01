//! Copia independiente de una parte del documento.

use std::collections::{BTreeMap, BTreeSet};

use crate::annotation::{AnnotationKind, Point, Rect};
use crate::document::{Document, Selection};
use crate::graph::{AtomId, BondId, BondStereo, BondStyle, MolGraph};
use crate::numbering::Numbers;
use crate::persistence;
use crate::stereo;

/// Contenido copiado: un documento propio, sin referencias al original.
#[derive(Clone, Debug)]
pub struct Fragment {
    document: Document,
}

impl Fragment {
    /// Copia los objetos seleccionados. Un enlace seleccionado incluye sus
    /// extremos; un átomo seleccionado, los enlaces con otros átomos copiados.
    pub fn capture(source: &Document, selection: &Selection) -> Option<Fragment> {
        let mut selection = selection.clone();
        selection.retain_existing(source);
        let explicit = selection.bonds.clone();
        selection.atoms = selection.covered_atoms(source.graph());
        selection.close_bonds(source.graph());
        debug_assert!(explicit.is_subset(&selection.bonds));
        for a in source.annotations() {
            if matches!(&a.kind, AnnotationKind::Wavy(w) if selection.atoms.contains(&w.atom)) {
                selection.annotations.insert(a.id);
            }
        }
        if selection.is_empty() {
            return None;
        }
        let mut document = Document::new();
        document.begin("Copiar");
        let settings = source.settings().clone();
        document.edit_settings(|target| *target = settings);
        copy_into(source, &selection, &mut document, 0.0, 0.0);
        document.commit();
        document.clear_history();
        if !source.settings().numbering.is_off() {
            // Lo copiado conserva los números que tenía a la vista. Los átomos
            // se copian en orden, así que se corresponden uno a uno.
            let all = source.numbers();
            let pick = |from: &BTreeMap<AtomId, usize>| {
                let old = selection.atoms.iter().map(|id| from[id]);
                document.graph().atoms().map(|atom| atom.id).zip(old).collect()
            };
            let kept = Numbers { atoms: pick(&all.atoms), structures: pick(&all.structures) };
            document.keep_numbers(kept);
        }
        Some(Fragment { document })
    }

    pub fn from_document(document: Document) -> Fragment {
        Fragment { document }
    }

    pub fn document(&self) -> &Document {
        &self.document
    }

    /// Para el portapapeles: el mismo contenido que un `.cmsn`, pero sin
    /// sangrar y sin los campos vacíos. Nadie lee esto a mano, todos los
    /// campos que se quitan tienen valor por omisión al volver a leerlo, y
    /// entre la sangría y los nulos se iban cuatro de cada cinco bytes de lo
    /// que se le entrega a otro programa. El formato `.cmsn` de los archivos
    /// no cambia.
    pub fn to_json(&self) -> String {
        let mut value = persistence::to_value(&self.document);
        prune(&mut value);
        value.to_string()
    }

    pub fn from_json(bytes: &[u8]) -> Result<Fragment, persistence::LoadError> {
        Ok(Fragment { document: persistence::from_slice(bytes)? })
    }

    /// Centro de las posiciones copiadas.
    pub fn center(&self) -> Point {
        let atoms = self.document.graph().atoms().map(|a| Point::new(a.x, a.y));
        let objects = self.document.annotations().flat_map(|a| anchor_points(&a.kind));
        Rect::from_points(atoms.chain(objects)).unwrap_or_default().center()
    }

    /// Inserta la copia desplazada, como un paso del historial, y devuelve los
    /// objetos nuevos ya seleccionados.
    pub fn insert_into(&self, target: &mut Document, dx: f64, dy: f64) -> Selection {
        target.begin("Pegar");
        let inserted = copy_into(&self.document, &Selection::all(&self.document), target, dx, dy);
        target.commit();
        inserted
    }
}

/// Puntos que sitúan una anotación, sin medir su dibujo.
pub fn anchor_points(kind: &AnnotationKind) -> Vec<Point> {
    match kind {
        AnnotationKind::Arrow(a) => vec![a.start, a.end],
        AnnotationKind::Orbital(o) => vec![o.anchor0, o.anchor1],
        AnnotationKind::Bracket(b) => b.rect.corners().to_vec(),
        AnnotationKind::Image(i) => i.rect.corners().to_vec(),
        AnnotationKind::Energy(e) => e.rect.corners().to_vec(),
        AnnotationKind::Text(t) => vec![t.pos],
        AnnotationKind::Wavy(_) => Vec::new(),
        AnnotationKind::Diagram(v) | AnnotationKind::Plate(v) => {
            crate::annotation::payload_rect(v).map(|r| r.corners().to_vec()).unwrap_or_default()
        }
    }
}

/// Un centro que pierde un sustituyente al copiar no conserva su R/S, y un
/// doble enlace cortado declara su geometría por el dibujo.
fn release_cut(
    source: &MolGraph,
    selection: &Selection,
    copied: &mut CopiedStereo,
    contradictory: &[BondId],
) {
    for atom in &selection.atoms {
        let cut = source.incident(*atom).iter().any(|id| !selection.bonds.contains(id));
        if !cut {
            continue;
        }
        copied.cut_atoms.push(*atom);
        for bond in source.bonds_of(*atom).filter(|bond| selection.bonds.contains(&bond.id)) {
            if bond.stereo_ez.is_some() && !contradictory.contains(&bond.id) {
                copied.cut_bonds.push(bond.id);
            }
        }
    }
}

#[derive(Default)]
struct CopiedStereo {
    cut_atoms: Vec<AtomId>,
    cut_bonds: Vec<BondId>,
}

fn copy_into(source: &Document, selection: &Selection, target: &mut Document, dx: f64, dy: f64) -> Selection {
    let graph = source.graph();
    let mut inserted = Selection::default();
    let mut atoms: BTreeMap<AtomId, AtomId> = BTreeMap::new();
    let mut bonds: BTreeMap<BondId, BondId> = BTreeMap::new();
    let mut rings: BTreeMap<i64, i64> = BTreeMap::new();
    let contradictory: Vec<BondId> = source
        .stereo()
        .contradictions
        .iter()
        .filter(|entry| entry.get("kind").and_then(|k| k.as_str()) == Some("ez"))
        .filter_map(|entry| entry.get("id")?.as_i64())
        .collect();
    let mut released = CopiedStereo::default();
    release_cut(graph, selection, &mut released, &contradictory);

    for id in &selection.atoms {
        let mut atom = graph.atom(*id).expect("existe").clone();
        atom.x += dx;
        atom.y += dy;
        let wedge_copied = graph.bonds_of(*id).any(|bond| {
            bond.a1_id == *id && selection.bonds.contains(&bond.id) && stereo::is_directional(bond)
        });
        if released.cut_atoms.contains(id) && !wedge_copied {
            atom.stereo_cip = None;
        }
        let new = target.add_atom(atom);
        atoms.insert(*id, new);
        inserted.atoms.insert(new);
    }
    let mut next_ring = target.graph().bonds().filter_map(|bond| bond.ring_id).max().unwrap_or(0) + 1;
    for id in &selection.bonds {
        let mut bond = graph.bond(*id).expect("existe").clone();
        bond.a1_id = atoms[&bond.a1_id];
        bond.a2_id = atoms[&bond.a2_id];
        bond.donor_atom_id = bond.donor_atom_id.and_then(|donor| atoms.get(&donor).copied());
        bond.ring_id = bond.ring_id.map(|ring| {
            *rings.entry(ring).or_insert_with(|| {
                next_ring += 1;
                next_ring - 1
            })
        });
        if released.cut_bonds.contains(id)
            && bond.style == BondStyle::Plain
            && bond.stereo == BondStereo::None
        {
            bond.stereo_ez = None;
            bond.ez_from_drawing = true;
        }
        if let Some(new) = target.add_bond(bond) {
            bonds.insert(*id, new);
            inserted.bonds.insert(new);
        }
    }
    for id in &selection.annotations {
        let mut annotation = source.annotation(*id).expect("existe").clone();
        if let AnnotationKind::Wavy(wavy) = &mut annotation.kind {
            let Some(atom) = atoms.get(&wavy.atom) else { continue };
            wavy.atom = *atom;
            wavy.bond = wavy.bond.and_then(|bond| bonds.get(&bond).copied());
        }
        annotation.translate(dx, dy);
        inserted.annotations.insert(target.add_annotation(annotation));
    }
    for (id, anchor) in source.label_anchors() {
        if let Some(new) = atoms.get(id) {
            target.set_label_anchor(*new, Some(anchor.clone()));
        }
    }
    // Lo copiado se lleva su número escrito, como ya se llevaba el suyo
    // calculado.
    let moved = |id: &AtomId| atoms.get(id).copied();
    let numbers = source.atom_numbers().iter().filter_map(|(id, text)| Some((moved(id)?, text.clone())));
    let marks = source.number_marks().iter().filter_map(|(id, mark)| Some((moved(id)?, *mark)));
    let mut all = (target.atom_numbers().clone(), target.number_marks().clone());
    all.0.extend(numbers);
    all.1.extend(marks);
    target.put_numbers(all.0, all.1);
    // Lo declarado de unas piezas va con ellas si se copian todas enteras; de la mitad no dice nada.
    let whole = |members: &Vec<BTreeSet<AtomId>>| -> Option<Vec<BTreeSet<AtomId>>> {
        let piece = |one: &BTreeSet<AtomId>| -> Option<BTreeSet<AtomId>> {
            let all: BTreeSet<AtomId> = one.iter().map(moved).collect::<Option<_>>()?;
            (!all.is_empty()).then_some(all)
        };
        members.iter().map(piece).collect()
    };
    let copied = source
        .relations()
        .iter()
        .filter_map(|one| Some(crate::Relation { kind: one.kind, members: whole(&one.members)? }));
    let relations = target.relations().iter().cloned().chain(copied).collect();
    target.put_relations(relations);
    let (reviews, contradictions) = stereo::pending_for_copy(graph, target.graph(), source.stereo(), &atoms);
    let undecided = |id: &BondId| {
        source.stereo().pending_ez.contains(id)
            || (source.stereo().needs_ez_scan
                && graph.bond(*id).is_some_and(persistence::is_undeclared_double))
    };
    let ez: Vec<BondId> = bonds.iter().filter(|(old, _)| undecided(old)).map(|(_, new)| *new).collect();
    if !reviews.is_empty() || !contradictions.is_empty() || !ez.is_empty() {
        target.edit_stereo(|state| {
            state.convention_current &= reviews.is_empty();
            state.pending_reviews.extend(reviews);
            state.contradictions.extend(contradictions);
            state.pending_ez.extend(ez);
        });
    }
    inserted
}

/// Quita del JSON lo que no dice nada: nulos y listas vacías.
fn prune(value: &mut serde_json::Value) {
    match value {
        serde_json::Value::Object(map) => {
            map.retain(|_, item| {
                prune(item);
                !matches!(item, serde_json::Value::Null)
                    && !matches!(item, serde_json::Value::Array(list) if list.is_empty())
            });
        }
        serde_json::Value::Array(list) => list.iter_mut().for_each(prune),
        _ => {}
    }
}
