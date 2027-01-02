//! CML con estereoquímica.
//!
//! El archivo lleva dos capas: CML estándar para otros programas
//! (`atomParity`, `bondStereo` y Y hacia arriba) y extensiones de ChemUSON con
//! los R/S y E/Z guardados y el trazo de cada enlace. Si no coinciden no se
//! elige en silencio: se guarda el descriptor que contradice al dibujo y la
//! revisión de contradicciones pregunta. Los archivos anteriores no llevan
//! `chemuson:cmlVersion`; tienen la Y de pantalla y no guardaban E/Z.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fmt::Write;

use chemuson_document::{Atom, AtomId, Bond, BondId, BondStereo, BondStyle, MolGraph};
use roxmltree::{Document, Node};
use serde_json::{json, Value};

use crate::client::Service;
use crate::prepare::{declared_hydrogens, payload, scale_to};
use crate::stereo::{has_annotations, LIMIT};

const CML: &str = "http://www.xml-cml.org/schema";
const OWN: &str = "https://chemuson.org/schema";
const VERSION: &str = "2";

/// Resultado de leer un CML.
#[derive(Clone, Debug)]
pub struct Reading {
    pub graph: MolGraph,
    /// Lo escribió una versión que no registraba la convención de cuñas.
    pub legacy: bool,
    /// La geometría de los dobles enlaces sin declarar no prueba nada.
    pub undeclared_double_bonds: bool,
    /// Indicaciones estándar que no se pudieron interpretar.
    pub unread_stereo: usize,
}

fn escaped(text: &str) -> String {
    let mut result = String::with_capacity(text.len());
    for c in text.chars() {
        match c {
            '&' => result.push_str("&amp;"),
            '<' => result.push_str("&lt;"),
            '>' => result.push_str("&gt;"),
            '"' => result.push_str("&quot;"),
            '\n' => result.push_str("&#10;"),
            // XML no admite los demás caracteres de control.
            c if c.is_control() => {}
            c => result.push(c),
        }
    }
    result
}

fn number(value: f64) -> String {
    let text = format!("{value:.4}");
    let text = text.trim_end_matches('0').trim_end_matches('.');
    if text == "-0" {
        "0".into()
    } else {
        text.into()
    }
}

struct Element<'a>(&'a mut String);

impl Element<'_> {
    fn set(&mut self, name: &str, value: impl std::fmt::Display) -> &mut Self {
        let _ = write!(self.0, " {name}=\"{}\"", escaped(&value.to_string()));
        self
    }
    fn maybe(&mut self, name: &str, value: Option<impl std::fmt::Display>) -> &mut Self {
        if let Some(value) = value {
            self.set(name, value);
        }
        self
    }
    fn flag(&mut self, name: &str, value: bool) -> &mut Self {
        self.maybe(name, value.then_some("true"))
    }
}

fn mark(style: BondStyle) -> Option<(&'static str, BondStereo)> {
    match style {
        BondStyle::Wedge => Some(("W", BondStereo::Up)),
        BondStyle::Hashed => Some(("H", BondStereo::Down)),
        _ => None,
    }
}

type Parities = BTreeMap<AtomId, (Vec<AtomId>, i64)>;
type Geometries = BTreeMap<BondId, (Vec<AtomId>, bool)>;

fn index_list(value: &Value) -> Vec<usize> {
    value.as_array().into_iter().flatten().filter_map(|v| v.as_u64().map(|n| n as usize)).collect()
}

/// Estereoquímica en términos estándar. Vacía si RDKit no puede calcularla:
/// quedan las extensiones, y quien exporta lo comprueba y avisa.
fn standard(service: &Service, graph: &MolGraph) -> (Parities, Geometries) {
    let mut result = (Parities::new(), Geometries::new());
    if !has_annotations(graph)
        && !graph.bonds().any(|b| {
            b.ez_from_drawing || b.ez_origin.is_some() || b.projection.is_some() || mark(b.style).is_some()
        })
    {
        return result;
    }
    let Ok(answer) = service.request(&payload(graph, "cml_stereo"), LIMIT) else { return result };
    let ids: Vec<AtomId> = graph.atoms().map(|atom| atom.id).collect();
    for entry in answer["parities"].as_array().into_iter().flatten() {
        let references = index_list(&entry[1]).into_iter().map(|i| ids[i]).collect();
        if let (Some(atom), Some(sign)) = (entry[0].as_u64(), entry[2].as_i64()) {
            result.0.insert(ids[atom as usize], (references, sign));
        }
    }
    for entry in answer["double_bonds"].as_array().into_iter().flatten() {
        let mut atoms: Vec<AtomId> = index_list(entry).into_iter().map(|i| ids[i]).collect();
        if atoms.len() != 4 {
            continue;
        }
        let Some(bond) = graph.bond_between(atoms[1], atoms[2]) else { continue };
        // `atomRefs4` lleva en el centro los átomos del enlace, en su orden.
        if bond.a1_id != atoms[1] {
            atoms.reverse();
        }
        result.1.insert(bond.id, (atoms, entry[4] == true));
    }
    result
}

/// Si el enlace cierra un anillo entero marcado como aromático. Uno a medio marcar no lo es para
/// ningún lector: con «A» perdería su doble enlace y ganaría hidrógenos.
fn closes(graph: &MolGraph, bond: &Bond) -> bool {
    let (mut seen, mut next) = (BTreeSet::from([bond.a1_id]), vec![bond.a1_id]);
    while let Some(id) = next.pop() {
        for other in graph.bonds_of(id).filter(|other| other.is_aromatic && other.id != bond.id) {
            let far = other.a1_id + other.a2_id - id;
            if far == bond.a2_id {
                return true;
            }
            if seen.insert(far) {
                next.push(far);
            }
        }
    }
    false
}

pub fn write(service: &Service, graph: &MolGraph) -> String {
    let (parities, geometries) = standard(service, graph);
    let references = |atoms: &[AtomId]| atoms.iter().map(|id| format!("a{id}")).collect::<Vec<_>>().join(" ");
    let mut text = format!(
        "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<cml xmlns=\"{CML}\" xmlns:chemuson=\"{OWN}\" \
         chemuson:cmlVersion=\"{VERSION}\">\n<molecule id=\"m1\">\n<atomArray>\n"
    );
    for atom in graph.atoms() {
        text.push_str("<atom");
        let mut e = Element(&mut text);
        e.set("id", format!("a{}", atom.id)).set("elementType", &atom.element);
        e.set("x2", number(atom.x)).set("y2", number(-atom.y));
        e.maybe("formalCharge", (atom.charge != 0).then_some(atom.charge));
        e.maybe("isotopeNumber", atom.isotope);
        // Todos los hidrógenos, también los dibujados: es lo que dice CML. Sólo si alguien
        // los fijó; si no, cada lector los deduce.
        let drawn = || graph.neighbors(atom.id).filter(|(_, other)| other.element == "H").count() as i32;
        e.maybe("hydrogenCount", declared_hydrogens(graph, atom).map(|hydrogens| hydrogens + drawn()));
        e.maybe("chemuson:radicalElectrons", (atom.radical_electrons != 0).then_some(atom.radical_electrons));
        e.maybe("chemuson:explicitH", atom.explicit_h);
        e.flag("chemuson:isExplicit", atom.is_explicit).flag("chemuson:noImplicit", atom.no_implicit);
        let groups = atom.r_group_substituents.join(",");
        e.maybe("chemuson:rGroupSubstituents", (!groups.is_empty()).then_some(groups));
        e.maybe("chemuson:stereoCip", atom.stereo_cip.as_deref());
        e.maybe("chemuson:stereoAxial", atom.stereo_axial.as_deref());
        e.maybe("chemuson:stereoHelical", atom.stereo_helical.as_deref());
        e.maybe("chemuson:stereoSiRe", atom.stereo_si_re.as_deref());
        e.maybe("chemuson:oxidationState", atom.oxidation_state);
        e.maybe("chemuson:groupHCap", atom.group_h_cap);
        e.maybe("chemuson:mapping", atom.mapping);
        match parities.get(&atom.id) {
            None => text.push_str("/>\n"),
            Some((atoms, sign)) => {
                let _ = writeln!(
                    text,
                    "><atomParity atomRefs4=\"{}\">{sign}</atomParity></atom>",
                    references(atoms)
                );
            }
        }
    }
    text.push_str("</atomArray>\n<bondArray>\n");
    for bond in graph.bonds() {
        text.push_str("<bond");
        let mut e = Element(&mut text);
        e.set("id", format!("b{}", bond.id)).set("atomRefs2", references(&[bond.a1_id, bond.a2_id]));
        let aromatic = bond.is_aromatic && closes(graph, bond);
        e.set("order", if aromatic { "A".to_owned() } else { bond.order.to_string() });
        e.set("chemuson:style", bond.style.name());
        e.set(
            "chemuson:stereo",
            serde_json::to_value(bond.stereo).ok().as_ref().and_then(Value::as_str).unwrap_or("none"),
        );
        e.maybe("chemuson:displayOrder", bond.display_order);
        e.maybe("chemuson:donorAtomId", bond.donor_atom_id.map(|id| format!("a{id}")));
        e.maybe("chemuson:stereoEz", bond.stereo_ez.as_deref());
        e.maybe("chemuson:stereoAxial", bond.stereo_axial.as_deref());
        e.maybe("chemuson:stereoEndoExo", bond.stereo_endo_exo.as_deref());
        e.maybe("chemuson:stereoHelical", bond.stereo_helical.as_deref());
        e.flag("chemuson:ezFromDrawing", bond.ez_from_drawing);
        e.maybe("chemuson:ezOrigin", bond.ez_origin.as_deref());
        e.maybe("chemuson:projection", bond.projection.as_deref());
        if let Some((atoms, cis)) = geometries.get(&bond.id) {
            let value = if *cis { "C" } else { "T" };
            let _ = writeln!(
                text,
                "><bondStereo atomRefs4=\"{}\">{value}</bondStereo></bond>",
                references(atoms)
            );
        } else if let Some((value, _)) = mark(bond.style) {
            let _ = writeln!(text, "><bondStereo>{value}</bondStereo></bond>");
        } else {
            text.push_str("/>\n");
        }
    }
    text + "</bondArray>\n</molecule>\n</cml>\n"
}

fn integer(node: Node, name: &str) -> Option<i32> {
    Some(node.attribute(name)?.trim().parse().unwrap_or(0))
}

fn own_integer(node: Node, name: &str) -> Option<i32> {
    Some(node.attribute((OWN, name))?.trim().parse().unwrap_or(0))
}

fn own_text(node: Node, name: &str) -> Option<String> {
    node.attribute((OWN, name)).map(str::to_owned)
}

fn own_flag(node: Node, name: &str) -> Option<bool> {
    let text = node.attribute((OWN, name))?.trim().to_lowercase();
    Some(matches!(text.as_str(), "1" | "true" | "yes"))
}

fn elements<'a, 'i>(node: Node<'a, 'i>, name: &'static str) -> impl Iterator<Item = Node<'a, 'i>> {
    node.descendants().filter(move |child| child.is_element() && child.tag_name().name() == name)
}

struct Declared<'a> {
    names: HashMap<&'a str, AtomId>,
    parities: Vec<(AtomId, Vec<&'a str>, &'a str)>,
    double_bonds: Vec<(Vec<&'a str>, String)>,
}

pub fn read(service: &Service, text: &str) -> Result<Reading, String> {
    let document = Document::parse(text.trim_start_matches('\u{feff}').trim_start())
        .map_err(|error| format!("El CML no es válido: {error}"))?;
    let root = document.root_element();
    let current = root.attribute((OWN, "cmlVersion")).is_some();
    let legacy =
        !current && root.descendants().flat_map(|n| n.attributes()).any(|a| a.namespace() == Some(OWN));
    let external = !legacy && !current;
    // Las versiones anteriores escribían la Y de pantalla.
    let y_sign = if legacy { 1.0 } else { -1.0 };
    let mut graph = MolGraph::new();
    let mut declared = Declared { names: HashMap::new(), parities: Vec::new(), double_bonds: Vec::new() };
    let mut has_coordinates = false;
    let mut counted = Vec::new();
    for node in elements(root, "atom") {
        let coordinate = |name: &str| node.attribute(name).and_then(|t| t.trim().parse().ok()).unwrap_or(0.0);
        has_coordinates |= node.attribute("x2").is_some();
        let element = node.attribute("elementType").unwrap_or("C");
        let mut atom = Atom::new(element, coordinate("x2"), y_sign * coordinate("y2") + 0.0);
        atom.charge = integer(node, "formalCharge").unwrap_or(0);
        atom.isotope = integer(node, "isotopeNumber").or_else(|| integer(node, "isotope"));
        atom.radical_electrons = own_integer(node, "radicalElectrons").unwrap_or(0);
        atom.explicit_h = own_integer(node, "explicitH");
        atom.is_explicit = own_flag(node, "isExplicit").unwrap_or(element != "C");
        atom.no_implicit = own_flag(node, "noImplicit").unwrap_or(atom.no_implicit);
        atom.r_group_substituents = own_text(node, "rGroupSubstituents")
            .map(|text| text.split(',').map(str::trim).filter(|t| !t.is_empty()).map(str::to_owned).collect())
            .unwrap_or_default();
        atom.stereo_cip = own_text(node, "stereoCip");
        atom.stereo_axial = own_text(node, "stereoAxial");
        atom.stereo_helical = own_text(node, "stereoHelical");
        atom.stereo_si_re = own_text(node, "stereoSiRe");
        atom.oxidation_state = own_integer(node, "oxidationState");
        atom.group_h_cap = own_integer(node, "groupHCap").or(atom.group_h_cap);
        atom.mapping = own_integer(node, "mapping");
        atom.normalize();
        let own = atom.explicit_h.is_some() || atom.no_implicit || atom.group_h_cap.is_some();
        let id = graph.put_atom(atom);
        if let Some(count) = integer(node, "hydrogenCount").filter(|_| !own) {
            counted.push((id, count));
        }
        if let Some(name) = node.attribute("id") {
            declared.names.insert(name, id);
        }
        for child in elements(node, "atomParity") {
            let references = child.attribute("atomRefs4").unwrap_or("").split_whitespace().collect();
            declared.parities.push((id, references, child.text().unwrap_or("")));
        }
    }
    let mut unread = 0;
    for node in elements(root, "bond") {
        let ends: Vec<_> = node
            .attribute("atomRefs2")
            .unwrap_or("")
            .split_whitespace()
            .map(|name| declared.names.get(name).copied())
            .collect();
        let [Some(a), Some(b)] = ends[..] else { continue };
        let order = node.attribute("order").unwrap_or("1").trim().to_uppercase();
        let mut bond = Bond::new(a, b);
        bond.is_aromatic = order == "A";
        bond.order = match order.as_str() {
            "A" | "S" => 1,
            "D" => 2,
            "T" => 3,
            text => text.parse().unwrap_or(1),
        };
        bond.style = node.attribute((OWN, "style")).and_then(BondStyle::parse).unwrap_or_default();
        bond.stereo = node.attribute((OWN, "stereo")).and_then(BondStereo::parse).unwrap_or_default();
        let mut marks: Vec<(Vec<&str>, String)> = elements(node, "bondStereo")
            .map(|child| {
                let references = child.attribute("atomRefs4").unwrap_or("").split_whitespace().collect();
                (references, child.text().unwrap_or("").trim().to_uppercase())
            })
            .collect();
        // Así lo escribe RDKit.
        marks.extend(node.attribute("bondStereo").map(|text| (Vec::new(), text.trim().to_uppercase())));
        for (references, value) in marks {
            let wedge = [BondStyle::Wedge, BondStyle::Hashed].into_iter().find_map(|style| {
                mark(style).filter(|(name, _)| *name == value).map(|(_, stereo)| (style, stereo))
            });
            match wedge {
                _ if matches!(value.as_str(), "C" | "T") => declared.double_bonds.push((references, value)),
                None => unread += 1,
                Some(drawing) if bond.style == BondStyle::Plain && external => {
                    (bond.style, bond.stereo) = drawing;
                }
                Some(_) => {}
            }
        }
        bond.display_order = own_integer(node, "displayOrder");
        bond.donor_atom_id =
            node.attribute((OWN, "donorAtomId")).and_then(|name| declared.names.get(name)).copied();
        bond.ez_from_drawing = own_flag(node, "ezFromDrawing").unwrap_or(false);
        bond.ez_origin = own_text(node, "ezOrigin");
        bond.projection = own_text(node, "projection");
        bond.stereo_ez = own_text(node, "stereoEz");
        bond.stereo_axial = own_text(node, "stereoAxial");
        bond.stereo_endo_exo = own_text(node, "stereoEndoExo");
        bond.stereo_helical = own_text(node, "stereoHelical");
        bond.normalize();
        graph.put_bond(bond);
    }
    for (id, count) in counted {
        let drawn = graph.neighbors(id).filter(|(_, other)| other.element == "H").count() as i32;
        crate::molfile::keep_hydrogens(&mut graph, id, count - drawn);
    }
    if graph.is_empty() {
        return Err("El CML no contiene ninguna molécula.".into());
    }
    if external {
        // RDKit escribe la cuña en el orden interno del enlace. Si sólo el
        // segundo átomo es un centro, el extremo estrecho es el suyo.
        let centers: BTreeSet<AtomId> = declared.parities.iter().map(|(id, ..)| *id).collect();
        let reversed: Vec<Bond> = graph
            .bonds()
            .filter(|b| mark(b.style).is_some() && !centers.contains(&b.a1_id) && centers.contains(&b.a2_id))
            .cloned()
            .collect();
        for bond in reversed {
            graph.put_bond(turned(bond));
        }
        graph = scale_to(&graph, 40.0);
    }
    let depict = !has_coordinates && graph.atoms().len() > 1;
    unread += apply_standard(service, &mut graph, &declared, external, depict);
    Ok(Reading { graph, legacy, undeclared_double_bonds: !current && has_coordinates, unread_stereo: unread })
}

fn turned(bond: Bond) -> Bond {
    Bond { a1_id: bond.a2_id, a2_id: bond.a1_id, ..bond }
}

fn edit_atom(graph: &mut MolGraph, id: AtomId, change: impl FnOnce(&mut Atom)) {
    if let Some(mut atom) = graph.atom(id).cloned() {
        change(&mut atom);
        graph.put_atom(atom);
    }
}

/// Aplica la capa estándar; devuelve cuántas indicaciones no se entendieron.
/// Donde el archivo no trae descriptor propio vale el estándar. Si ambos
/// discrepan se guarda el que contradice al dibujo, para que se pregunte.
fn apply_standard(
    service: &Service,
    graph: &mut MolGraph,
    declared: &Declared,
    external: bool,
    depict: bool,
) -> usize {
    let wedges_only = external && graph.bonds().any(|bond| mark(bond.style).is_some());
    if declared.parities.is_empty() && declared.double_bonds.is_empty() && !wedges_only && !depict {
        return 0;
    }
    let ids: Vec<AtomId> = graph.atoms().map(|atom| atom.id).collect();
    let index: HashMap<AtomId, usize> = ids.iter().enumerate().map(|(i, id)| (*id, i)).collect();
    let resolve = |names: &[&str]| -> Option<Vec<usize>> {
        let found: Option<Vec<usize>> =
            names.iter().map(|name| declared.names.get(name).map(|id| index[id])).collect();
        found.filter(|list| list.len() == 4)
    };
    let mut unread = 0;
    let mut parities = Vec::new();
    for (atom, references, text) in &declared.parities {
        let sign =
            text.trim().parse::<f64>().ok().filter(|v| *v != 0.0 && !v.is_nan()).map(|v| v.signum() as i32);
        match (resolve(references), sign) {
            (Some(references), Some(sign)) => parities.push(json!([index[atom], references, sign])),
            _ => unread += 1,
        }
    }
    let pair = |references: &[&str]| -> BTreeSet<String> {
        references.get(1..3).unwrap_or_default().iter().map(|name| (*name).to_owned()).collect()
    };
    let mut double_bonds = Vec::new();
    for (references, value) in &declared.double_bonds {
        let repeated =
            declared.double_bonds.iter().filter(|(other, _)| pair(other) == pair(references)).count() > 1;
        match resolve(references) {
            Some(r) if !repeated => double_bonds.push(json!([r[0], r[1], r[2], r[3], value == "C"])),
            _ => unread += 1,
        }
    }
    let asked = parities.len() + double_bonds.len();
    let mut request = payload(graph, "cml_stereo_read");
    for item in request["atoms"].as_array_mut().into_iter().flatten() {
        item["stereo_cip"] = Value::Null;
    }
    for item in request["bonds"].as_array_mut().into_iter().flatten() {
        item["stereo_ez"] = Value::Null;
        item["ez_from_drawing"] = false.into();
    }
    request["parities"] = parities.into();
    request["double_bonds"] = double_bonds.into();
    request["depict"] = depict.into();
    let Ok(answer) = service.request(&request, LIMIT) else { return unread + asked };
    let list = |key: &str| answer[key].as_array().map_or(&[][..], Vec::as_slice);
    let at = |value: &Value| value.as_u64().and_then(|i| ids.get(i as usize)).copied().unwrap_or(0);
    let label = |value: &Value| value.as_str().unwrap_or_default().to_owned();
    for (id, place) in ids.iter().zip(list("positions")) {
        if let (Some(x), Some(y)) = (place[0].as_f64(), place[1].as_f64()) {
            edit_atom(graph, *id, |atom| (atom.x, atom.y) = (x, -y));
        }
    }
    if depict {
        *graph = scale_to(graph, 40.0);
        // La geometría la inventa el dibujo: igual que al importar un SMILES.
        for entry in list("unspecified") {
            if let Some(bond) = graph.bond_between(at(&entry[0]), at(&entry[1])).cloned() {
                graph.put_bond(Bond { style: BondStyle::Wavy, stereo: BondStereo::Either, ..bond });
            }
        }
    }
    let labels = |key: &str| -> BTreeMap<AtomId, String> {
        list(key).iter().map(|entry| (at(&entry[0]), label(&entry[1]))).collect()
    };
    let drawn = if depict { BTreeMap::new() } else { labels("drawn_cip") };
    // Las cuñas de otro programa definen el centro, como al importar un MOL.
    let standard = if external && declared.parities.is_empty() { drawn.clone() } else { labels("cip") };
    // Un archivo ajeno que se contradice no es fiable donde no hay cuña con que
    // contrastarlo: esos centros quedan sin especificar y se declaran.
    let unreliable =
        external && standard.iter().any(|(id, label)| drawn.get(id).is_some_and(|shown| shown != label));
    let mut redrawn = BTreeSet::new();
    for (id, label) in &standard {
        match drawn.get(id) {
            None if unreliable => unread += 1,
            None => {
                redrawn.insert(*id);
                edit_atom(graph, *id, |atom| {
                    atom.stereo_cip.get_or_insert_with(|| label.clone());
                });
            }
            Some(shown) if external || label != shown => {
                edit_atom(graph, *id, |atom| atom.stereo_cip = Some(label.clone()));
            }
            Some(_) => {}
        }
    }
    for entry in list("conflicts") {
        // Una de las declaraciones contradice por fuerza al dibujo: se pregunta.
        // Sin dibujo no hay nada que comparar y el centro queda sin especificar.
        let id = at(&entry[0]);
        let opposite = match drawn.get(&id).map(String::as_str) {
            Some("R") => Some("S".to_owned()),
            Some("S") => Some("R".to_owned()),
            _ => None,
        };
        if !drawn.contains_key(&id) {
            unread += entry[1].as_u64().unwrap_or(0) as usize;
        }
        edit_atom(graph, id, |atom| atom.stereo_cip = opposite);
    }
    for entry in list("wedges") {
        let (narrow, wide) = (at(&entry[0]), at(&entry[1]));
        let Some(bond) = graph.bond_between(narrow, wide).cloned() else { continue };
        let Some(style) = entry[2].as_str().and_then(BondStyle::parse) else { continue };
        if redrawn.contains(&narrow) && bond.style == BondStyle::Plain && bond.order == 1 {
            let bond = if bond.a1_id == narrow { bond } else { turned(bond) };
            let stereo = mark(style).map_or(BondStereo::None, |(_, stereo)| stereo);
            graph.put_bond(Bond { style, stereo, ..bond });
        }
    }
    let shown: HashMap<BTreeSet<AtomId>, String> = list("drawn_ez")
        .iter()
        .map(|entry| (BTreeSet::from([at(&entry[0]), at(&entry[1])]), label(&entry[2])))
        .collect();
    for entry in list("ez") {
        let ends = BTreeSet::from([at(&entry[0]), at(&entry[1])]);
        let Some(mut bond) = graph.bond_between(at(&entry[0]), at(&entry[1])).cloned() else { continue };
        let (label, shown) = (label(&entry[2]), shown.get(&ends));
        match &bond.stereo_ez {
            Some(saved) if *saved == label || shown == Some(&label) => continue,
            None if shown == Some(&label) && bond.ez_from_drawing => continue,
            _ => bond.stereo_ez = Some(label),
        }
        graph.put_bond(bond);
    }
    unread + answer["invalid"].as_u64().unwrap_or(0) as usize
}
