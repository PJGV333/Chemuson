//! Estereoquímica que muestra el dibujo frente a la que guarda el documento.
//!
//! Sólo [`derive`] usa RDKit; el resto son decisiones sobre su resultado y no
//! esperan a nadie. Reglas:
//! - una cuña propia manda sobre el R/S guardado de su centro;
//! - un centro sin cuña conserva su R/S: el dibujo no puede contradecirlo;
//! - quien pierde su última cuña pierde también su R/S;
//! - los dobles enlaces siguen al dibujo sólo si ya tenían E/Z guardado;
//! - lo que nadie ha declarado no se rellena.

use std::collections::{BTreeMap, BTreeSet};
use std::time::Duration;

use chemuson_document::stereo::{atoms_with_own_wedge, entry_atoms, is_directional, review_atoms};
use chemuson_document::{Atom, AtomId, Bond, BondId, BondStereo, BondStyle, MolGraph, StereoState};
use serde_json::{json, Value};

use crate::abbreviations;
use crate::client::{Cancel, Fault, Service};
use crate::prepare::{moved, payload};

pub const LIMIT: Duration = Duration::from_secs(8);

/// Lo que se deduce del dibujo, sin mirar los descriptores guardados.
#[derive(Clone, Debug, Default)]
pub struct Drawn {
    pub cip: BTreeMap<AtomId, String>,
    pub ez: BTreeMap<BondId, String>,
    /// Dobles enlaces que admiten E/Z.
    pub applicable: BTreeSet<BondId>,
    pub unspecified_centers: BTreeSet<AtomId>,
    /// Centros con cuña a los que no se puede asignar R ni S.
    pub unlabeled_centers: BTreeSet<AtomId>,
    /// Átomos y SMILES de cada molécula.
    pub fragments: Vec<(BTreeSet<AtomId>, String)>,
}

/// Pregunta a RDKit qué estereoquímica muestra el dibujo. Las abreviaturas
/// cuentan con todos sus átomos: `OMe` tiene la prioridad de un oxígeno.
pub fn derive(service: &Service, graph: &MolGraph, cancel: &Cancel) -> Result<Drawn, Fault> {
    let mut drawn = derive_as_is(service, &abbreviations::expand(graph), cancel)?;
    drawn.cip.retain(|id, _| graph.atom(*id).is_some());
    drawn.ez.retain(|id, _| graph.bond(*id).is_some());
    drawn.applicable.retain(|id| graph.bond(*id).is_some());
    for (atoms, _) in &mut drawn.fragments {
        atoms.retain(|id| graph.atom(*id).is_some());
    }
    Ok(drawn)
}

fn derive_as_is(service: &Service, graph: &MolGraph, cancel: &Cancel) -> Result<Drawn, Fault> {
    let mut request = payload(graph, "graph_stereo_extract");
    // Se quitan los descriptores guardados, pero no que el doble enlace tenga geometría
    // declarada: ésa se lee del dibujo. Sin ella, un centro cuyas ramas sólo se
    // diferencian en su Z y su E parece llevar dos ramas iguales y se pierde.
    for item in request["bonds"].as_array_mut().into_iter().flatten() {
        if !item["stereo_ez"].is_null() {
            item["ez_from_drawing"] = true.into();
        }
    }
    for (list, key) in [("atoms", "stereo_cip"), ("bonds", "stereo_ez")] {
        for item in request[list].as_array_mut().into_iter().flatten() {
            item[key] = Value::Null;
        }
    }
    let answer = service.request_with(&request, LIMIT, cancel, |_| {})?;
    Ok(read_drawn(graph, &answer))
}

fn items(value: &Value) -> &[Value] {
    value.as_array().map_or(&[], Vec::as_slice)
}

fn read_drawn(graph: &MolGraph, answer: &Value) -> Drawn {
    let ids: Vec<AtomId> = graph.atoms().map(|atom| atom.id).collect();
    let id = |value: &Value| value.as_u64().and_then(|index| ids.get(index as usize)).copied();
    let set = |value: &Value| -> BTreeSet<AtomId> { items(value).iter().filter_map(id).collect() };
    let details = &answer["details"];
    let mut drawn = Drawn {
        unspecified_centers: set(&details["unspecified_centers"]),
        unlabeled_centers: set(&details["unlabeled_centers"]),
        fragments: items(&details["fragments"])
            .iter()
            .map(|entry| (set(&entry[0]), entry[1].as_str().unwrap_or_default().to_owned()))
            .collect(),
        ..Drawn::default()
    };
    for entry in items(&answer["chiral_centers"]) {
        if let (Some(atom), Some(label @ ("R" | "S"))) = (id(&entry[0]), entry[1].as_str()) {
            drawn.cip.insert(atom, label.to_owned());
        }
    }
    for entry in items(&answer["double_bonds"]) {
        let (Some(a), Some(b)) = (id(&entry[0]), id(&entry[1])) else { continue };
        let Some(bond) = graph.bond_between(a, b) else { continue };
        drawn.applicable.insert(bond.id);
        if let Some(label @ ("E" | "Z")) = entry[2].as_str() {
            drawn.ez.insert(bond.id, label.to_owned());
        }
    }
    drawn
}

/// Afirma el documento una geometría para este doble enlace. En los demás, las
/// coordenadas pueden venir de un generador y no prueban nada.
pub fn declares_ez(bond: &Bond) -> bool {
    bond.stereo_ez.is_some() || bond.ez_from_drawing
}

pub fn has_annotations(graph: &MolGraph) -> bool {
    graph.atoms().any(|atom| atom.stereo_cip.is_some()) || graph.bonds().any(|bond| bond.stereo_ez.is_some())
}

/// Corrección de un descriptor guardado.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Change {
    Cip(AtomId, Option<String>),
    Ez(BondId, Option<String>),
}

/// Descriptores guardados de `targets` que el dibujo obliga a cambiar.
/// `released` son los centros a los que se quitó la última cuña.
pub fn changes(
    graph: &MolGraph,
    drawn: &Drawn,
    targets: &BTreeSet<AtomId>,
    released: &BTreeSet<AtomId>,
) -> Vec<Change> {
    let owners = atoms_with_own_wedge(graph);
    let mut result = Vec::new();
    for atom in graph.atoms().filter(|atom| targets.contains(&atom.id) && atom.stereo_cip.is_some()) {
        let shown = drawn.cip.get(&atom.id).cloned();
        let decides = shown.is_some() || released.contains(&atom.id) || owners.contains(&atom.id);
        if decides && shown != atom.stereo_cip {
            result.push(Change::Cip(atom.id, shown));
        }
    }
    for bond in graph.bonds() {
        if bond.stereo_ez.is_some() && (targets.contains(&bond.a1_id) || targets.contains(&bond.a2_id)) {
            let shown = drawn.ez.get(&bond.id).cloned();
            if shown != bond.stereo_ez {
                result.push(Change::Ez(bond.id, shown));
            }
        }
    }
    result
}

/// Átomos de las moléculas que contienen alguno de `seeds`.
pub fn molecules_of(graph: &MolGraph, seeds: impl IntoIterator<Item = AtomId>) -> Vec<BTreeSet<AtomId>> {
    let mut seen: BTreeSet<AtomId> = BTreeSet::new();
    let mut result = Vec::new();
    for seed in seeds {
        if !seen.contains(&seed) && graph.atom(seed).is_some() {
            let component = graph.component(seed);
            seen.extend(&component);
            result.push(component);
        }
    }
    result
}

pub fn annotated_atoms(graph: &MolGraph) -> BTreeSet<AtomId> {
    let atoms = graph.atoms().filter(|atom| atom.stereo_cip.is_some()).map(|atom| atom.id);
    let bonds =
        graph.bonds().filter(|bond| bond.stereo_ez.is_some()).flat_map(|bond| [bond.a1_id, bond.a2_id]);
    atoms.chain(bonds).collect()
}

/// Moléculas con alguna decisión estereoquímica abierta: no se corrigen solas.
pub fn undecided_atoms(graph: &MolGraph, state: &StereoState) -> BTreeSet<AtomId> {
    let mut atoms: BTreeSet<AtomId> =
        state.pending_reviews.iter().flat_map(review_atoms).filter(|id| graph.atom(*id).is_some()).collect();
    let entries: BTreeSet<AtomId> = state
        .contradictions
        .iter()
        .filter(|e| !is_unverified(e))
        .flat_map(|e| entry_atoms(graph, e))
        .collect();
    atoms.extend(molecules_of(graph, entries).into_iter().flatten());
    atoms
}

/// Edición cuyo recálculo falló: se reintenta, no se pregunta.
pub fn is_unverified(entry: &Value) -> bool {
    entry["after_edit"].as_bool() == Some(true)
}

pub fn unverified_entry(atoms: &BTreeSet<AtomId>, fault: &Fault) -> Value {
    json!({"kind": "derivation_error", "id": null, "saved": null, "drawn": null,
           "error": fault.code(), "atoms": atoms, "after_edit": true})
}

/// Descriptores guardados que el dibujo contradice.
pub fn contradictions(graph: &MolGraph, drawn: &Drawn) -> Vec<Value> {
    let owners = atoms_with_own_wedge(graph);
    let entry = |kind: &str, id: i64, saved: &str, shown: Option<&String>| json!({"kind": kind, "id": id, "saved": saved, "drawn": shown});
    let mut result = Vec::new();
    for atom in graph.atoms() {
        let Some(saved) = &atom.stereo_cip else { continue };
        let shown = drawn.cip.get(&atom.id);
        if shown != Some(saved) && (shown.is_some() || owners.contains(&atom.id)) {
            result.push(entry("cip", atom.id, saved, shown));
        }
    }
    for bond in graph.bonds() {
        let Some(saved) = &bond.stereo_ez else { continue };
        let shown = drawn.ez.get(&bond.id);
        // Donde no cabe E/Z, el dibujo no puede contradecir lo guardado.
        if shown != Some(saved) && (shown.is_some() || drawn.applicable.contains(&bond.id)) {
            result.push(entry("ez", bond.id, saved, shown));
        }
    }
    result
}

/// Comprobación de un documento recién abierto.
#[derive(Clone, Debug, Default)]
pub struct Verdict {
    /// Lo que el usuario debe decidir.
    pub contradictions: Vec<Value>,
    /// R/S y E/Z que versiones anteriores calcularon sin mirar el interior de
    /// las abreviaturas. El dibujo no cambia: sólo se corrige su nombre.
    pub corrections: Vec<Change>,
}

pub fn verify(
    service: &Service,
    graph: &MolGraph,
    pending: &[Value],
    cancel: &Cancel,
) -> Result<Verdict, Fault> {
    if !has_annotations(graph) {
        return Ok(Verdict::default());
    }
    let drawn = derive(service, graph, cancel)?;
    let mut verdict =
        Verdict { contradictions: standing_contradictions(graph, &drawn, pending), corrections: Vec::new() };
    let abbreviated = graph.atoms().any(|atom| abbreviations::is_known(&atom.element));
    if verdict.contradictions.is_empty() || !abbreviated {
        return Ok(verdict);
    }
    let before = contradictions(graph, &derive_as_is(service, graph, cancel)?);
    verdict.contradictions.retain(|entry| {
        let same = |other: &Value| other["kind"] == entry["kind"] && other["id"] == entry["id"];
        let (Some(id), Some(shown)) = (entry["id"].as_i64(), entry["drawn"].as_str()) else { return true };
        if before.iter().any(same) || pending.iter().any(same) {
            return true;
        }
        let label = Some(shown.to_owned());
        let cip = entry["kind"] == "cip";
        verdict.corrections.push(if cip { Change::Cip(id, label) } else { Change::Ez(id, label) });
        false
    });
    Ok(verdict)
}

/// Contradicciones vigentes: las del dibujo y las que ya estaban pendientes.
/// Quitar la cuña de un centro pendiente no resuelve la decisión.
pub fn standing_contradictions(graph: &MolGraph, drawn: &Drawn, pending: &[Value]) -> Vec<Value> {
    let mut result = contradictions(graph, drawn);
    let key = |entry: &Value| (entry["kind"].clone(), entry["id"].clone());
    let known: Vec<_> = result.iter().map(key).collect();
    let owners = atoms_with_own_wedge(graph);
    for entry in pending {
        if known.contains(&key(entry)) || entry["kind"] != "cip" {
            continue;
        }
        let Some(atom) = entry["id"].as_i64().and_then(|id| graph.atom(id)) else { continue };
        if atom.stereo_cip.is_some() && !owners.contains(&atom.id) {
            let mut entry = entry.clone();
            entry["saved"] = json!(atom.stereo_cip);
            entry["drawn"] = Value::Null;
            entry["wedge_removed"] = true.into();
            result.push(entry);
        }
    }
    result
}

/// Dobles enlaces lisos que no declaran su geometría.
pub fn undeclared_double_bonds(graph: &MolGraph) -> BTreeSet<BondId> {
    graph
        .bonds()
        .filter(|bond| {
            bond.order == 2
                && !bond.is_aromatic
                && bond.style == BondStyle::Plain
                && bond.stereo == BondStereo::None
                && !declares_ez(bond)
                && bond.ez_origin.is_none()
        })
        .map(|bond| bond.id)
        .collect()
}

// --- Revisión de documentos sin convención -----------------------------------

/// El mismo grafo con una molécula reflejada verticalmente en su sitio.
pub fn reflected(graph: &MolGraph, component: &BTreeSet<AtomId>) -> MolGraph {
    let ys: Vec<f64> = component.iter().filter_map(|id| graph.atom(*id)).map(|atom| atom.y).collect();
    let center = ys.iter().sum::<f64>() / ys.len().max(1) as f64;
    moved(graph, |atom| (atom.x, if component.contains(&atom.id) { 2.0 * center - atom.y } else { atom.y }))
}

/// Una de las dos lecturas posibles de una molécula heredada.
#[derive(Clone, Debug, Default)]
pub struct Reading {
    pub cip: BTreeMap<AtomId, String>,
    pub ez: BTreeMap<BondId, String>,
    pub unspecified: BTreeSet<AtomId>,
    pub unlabeled: BTreeSet<AtomId>,
    pub smiles: Option<String>,
}

impl Reading {
    /// No dice nada de estereoquímica: ni descriptores, ni dobles enlaces
    /// declarados, ni centros pendientes de resolver.
    pub fn is_bare(&self) -> bool {
        self.cip.is_empty() && self.ez.is_empty() && self.unspecified.is_empty() && self.unlabeled.is_empty()
    }
}

/// Esa parte no tiene estereoquímica que decidir. Reflejar una molécula no
/// crea ni destruye centros, sólo cambia sus descriptores, así que con la
/// lectura de como está dibujada basta para saberlo.
pub fn nothing_to_decide(graph: &MolGraph, component: &BTreeSet<AtomId>, drawn: &Drawn) -> bool {
    reading(graph, component, drawn).is_bare()
}

fn reading(graph: &MolGraph, component: &BTreeSet<AtomId>, drawn: &Drawn) -> Reading {
    let declared = |id: &BondId| {
        graph.bond(*id).is_some_and(|bond| component.contains(&bond.a1_id) && declares_ez(bond))
    };
    Reading {
        cip: drawn
            .cip
            .iter()
            .filter(|(id, _)| component.contains(id))
            .map(|(k, v)| (*k, v.clone()))
            .collect(),
        ez: drawn.ez.iter().filter(|(id, _)| declared(id)).map(|(k, v)| (*k, v.clone())).collect(),
        unspecified: &drawn.unspecified_centers & component,
        unlabeled: &drawn.unlabeled_centers & component,
        smiles: drawn
            .fragments
            .iter()
            .find(|(atoms, text)| atoms == component && !text.is_empty())
            .map(|(_, text)| text.clone()),
    }
}

/// Opciones para decidir la convención de una molécula heredada.
#[derive(Clone, Debug)]
pub struct Choice {
    pub component: BTreeSet<AtomId>,
    pub current: Reading,
    /// `None` si está unida a átomos ya decididos y reflejarla los deformaría.
    pub reflected: Option<Reading>,
}

impl Choice {
    /// Ninguna de las dos lecturas tiene estereoquímica: la molécula llegó con
    /// cuñas heredadas, pero no hay ningún centro ni ningún doble enlace que
    /// decidir, así que la pregunta no tiene contenido químico.
    pub fn says_nothing(&self) -> bool {
        self.current.is_bare() && self.reflected.as_ref().is_none_or(Reading::is_bare)
    }

    /// Ambas lecturas son el mismo compuesto: da igual cuál se elija.
    pub fn same_compound(&self) -> bool {
        let other = self.reflected.as_ref().and_then(|reading| reading.smiles.as_ref());
        self.current.smiles.is_some() && self.current.smiles.as_ref() == other
    }
}

pub fn choices(
    service: &Service,
    graph: &MolGraph,
    reviews: &[Value],
    cancel: &Cancel,
) -> Result<Vec<Choice>, Fault> {
    if reviews.is_empty() {
        return Ok(Vec::new());
    }
    let current = derive(service, graph, cancel)?;
    reviews
        .iter()
        .map(|review| {
            let component = review_atoms(review);
            let inseparable =
                molecules_of(graph, component.iter().copied()).iter().any(|m| !m.is_subset(&component));
            let other = if inseparable {
                None
            } else {
                let mirror = reflected(graph, &component);
                Some(reading(&mirror, &component, &derive(service, &mirror, cancel)?))
            };
            Ok(Choice { current: reading(graph, &component, &current), reflected: other, component })
        })
        .collect()
}

/// Descriptores que se guardan al dar por bueno el dibujo de una molécula.
pub fn accept_drawing(graph: &MolGraph, component: &BTreeSet<AtomId>, drawn: &Drawn) -> Vec<Change> {
    let owners = atoms_with_own_wedge(graph);
    let mut result: Vec<Change> = component
        .iter()
        .filter_map(|id| match drawn.cip.get(id) {
            Some(label) => Some(Change::Cip(*id, Some(label.clone()))),
            None => owners.contains(id).then_some(Change::Cip(*id, None)),
        })
        .collect();
    let own = graph.bonds().filter(|bond| component.contains(&bond.a1_id) && bond.stereo_ez.is_some());
    result.extend(own.map(|bond| Change::Ez(bond.id, drawn.ez.get(&bond.id).cloned())));
    result
}

// --- Pérdidas al exportar ----------------------------------------------------

/// Lo que otro programa no recibirá de un texto exportado.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Losses {
    pub centers: usize,
    pub double_bonds: usize,
    /// Quiralidad axial o helicoidal y otros descriptores propios.
    pub descriptors: usize,
    /// Líneas de interacción que el formato no escribe: lo que unían queda suelto.
    pub links: usize,
    /// Dobles enlaces con geometría declarada que no se sabe comprobar.
    pub unchecked_double_bonds: usize,
    /// No falta nada, pero el texto describe otra configuración.
    pub changed: bool,
    /// No se pudo volver a leer.
    pub unverified: bool,
}

impl Losses {
    pub fn none(&self) -> bool {
        *self == Losses::default()
    }

    /// Aviso para quien exporta, o `None` si el texto lo conserva todo.
    pub fn warning(&self, format: &str) -> Option<String> {
        let count = |n: usize, one: &str, many: &str| match n {
            0 => None,
            1 => Some(format!("1 {one}")),
            n => Some(format!("{n} {many}")),
        };
        let lost: Vec<String> = [
            count(self.centers, "centro R/S", "centros R/S"),
            count(self.double_bonds, "doble enlace E/Z", "dobles enlaces E/Z"),
            count(
                self.descriptors,
                "descriptor de eje, hélice o cumuleno",
                "descriptores de eje, hélice o cumuleno",
            ),
            count(self.links, "línea de interacción", "líneas de interacción"),
        ]
        .into_iter()
        .flatten()
        .collect();
        if !lost.is_empty() {
            return Some(format!("{format} no conserva {}.", lost.join(", ")));
        }
        if self.changed {
            return Some(format!("Otro programa leería otra configuración en el {format} exportado."));
        }
        if self.unverified {
            return Some(format!("No se pudo comprobar la estereoquímica del {format} exportado."));
        }
        count(self.unchecked_double_bonds, "doble enlace", "dobles enlaces")
            .map(|text| format!("No se pudo comprobar la geometría de {text}."))
    }
}

fn unchecked_double_bonds(graph: &MolGraph) -> usize {
    let known =
        |id: AtomId| graph.atom(id).is_some_and(|a| matches!(a.element.as_str(), "C" | "N" | "P" | "As"));
    let simple = |bond: &Bond, id: AtomId| {
        let others = graph.bonds_of(id).filter(|other| other.id != bond.id);
        (1..=2).contains(&others.clone().count()) && others.clone().all(|other| other.order == 1)
    };
    graph
        .bonds()
        .filter(|bond| bond.order == 2 && !bond.is_aromatic && declares_ez(bond))
        .filter(|bond| !(known(bond.a1_id) && known(bond.a2_id)))
        .filter(|bond| simple(bond, bond.a1_id) && simple(bond, bond.a2_id))
        .count()
}

/// Compara el grafo con lo que un lector estándar obtendría. `target` es el
/// texto exportado o, para CML, el grafo que se lee de él.
pub(crate) fn losses(
    service: &Service,
    graph: &MolGraph,
    format: &str,
    target: Result<&str, &MolGraph>,
) -> Losses {
    let own = |atom: &Atom| {
        atom.stereo_axial.is_some() || atom.stereo_helical.is_some() || atom.stereo_si_re.is_some()
    };
    let special = |bond: &Bond| {
        bond.stereo_axial.is_some() || bond.stereo_endo_exo.is_some() || bond.stereo_helical.is_some()
    };
    let mut result = Losses {
        descriptors: graph.atoms().filter(|a| own(a)).count() + graph.bonds().filter(|b| special(b)).count(),
        unchecked_double_bonds: unchecked_double_bonds(graph),
        ..Losses::default()
    };
    let read = match target {
        Ok(text) if format == "mol" => crate::molfile::read(text).ok(),
        // Se relee sólo si hay algo que RDKit no sabe comprobar.
        Ok(text) if format == "smiles" && !crate::chains::declared(graph).is_empty() => {
            crate::formats::from_smiles(service, text).ok()
        }
        Ok(_) => None,
        Err(graph) => Some(graph.clone()),
    };
    let kept = format == "cml" || read.as_ref().is_some_and(|r| r.bonds().len() >= graph.bonds().len());
    if !kept {
        result.links = graph.bonds().filter(|bond| bond.style == BondStyle::Interaction).count();
    }
    let (chains, changed) = crate::chains::missing(graph, read.as_ref());
    result.descriptors += chains;
    result.changed = changed;
    let declared = has_annotations(graph)
        || graph.bonds().any(|bond| is_directional(bond) || (bond.order == 2 && declares_ez(bond)));
    if !declared {
        return result;
    }
    let mut request = payload(graph, "compare_stereo");
    request["format"] = format.into();
    request["target"] = match target {
        Ok(text) => text.into(),
        Err(graph) => payload(graph, "compare_stereo"),
    };
    let Ok(answer) = service.request(&request, LIMIT) else {
        result.unverified = true;
        return result;
    };
    let missing = |key: &str| {
        let count = |side: &str| answer[side][key].as_u64().unwrap_or(0) as usize;
        count("source").saturating_sub(count("target"))
    };
    result.centers = missing("centers");
    result.double_bonds = missing("double_bonds");
    result.changed = changed || (answer["same"] != true && result.centers == 0 && result.double_bonds == 0);
    result
}
