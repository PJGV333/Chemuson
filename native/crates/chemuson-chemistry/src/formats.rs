//! Formatos químicos: lo que el usuario importa, copia y exporta.
//!
//! Todas las funciones pueden tardar y se llaman desde hilos de trabajo.

use std::time::Duration;

use chemuson_document::stereo::is_directional;
use chemuson_document::{perception, Atom, Bond, BondStyle, MolGraph};
use serde_json::{json, Value};

use crate::client::{Cancel, Service};
use crate::prepare::{
    bond_lengths, for_line_notation, has_repeated_bonds, payload, scale_to, scaled, scaled_for_mol,
};
use crate::stereo::{has_annotations, losses, Losses, LIMIT};
use crate::{abbreviations, cml, line, molfile};

/// Longitud de enlace del lienzo, en píxeles.
pub const BOND_LENGTH: f64 = 40.0;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Format {
    Smiles,
    Mol,
    Cml,
    Inchi,
    InchiKey,
}

impl Format {
    pub fn name(self) -> &'static str {
        match self {
            Format::Smiles => "SMILES",
            Format::Mol => "MOL",
            Format::Cml => "CML",
            Format::Inchi => "InChI",
            Format::InchiKey => "InChIKey",
        }
    }
}

/// Texto exportado y lo que no pudo conservar.
#[derive(Clone, Debug)]
pub struct Exported {
    pub text: String,
    pub losses: Losses,
}

type Result<T> = std::result::Result<T, String>;

fn text_of(answer: &Value, key: &str) -> Result<String> {
    match answer[key].as_str() {
        Some(text) if !text.trim().is_empty() => Ok(text.to_owned()),
        _ => Err("RDKit no devolvió ningún resultado.".into()),
    }
}

fn ask(service: &Service, request: &Value) -> Result<Value> {
    service.request(request, LIMIT).map_err(|fault| fault.to_string())
}

pub fn to_smiles(service: &Service, graph: &MolGraph) -> Result<String> {
    let graph = for_line_notation(graph);
    let answer = ask(service, &payload(&graph, "graph_to_smiles"))?;
    Ok(line::spell(text_of(&answer, "smiles")?, &graph, &written(&answer)))
}

/// Los átomos en el orden en que los ha escrito RDKit.
fn written(answer: &Value) -> Vec<i64> {
    answer["order"].as_array().into_iter().flatten().filter_map(Value::as_i64).collect()
}

/// InChI y su clave.
pub fn to_inchi(service: &Service, graph: &MolGraph) -> Result<(String, String)> {
    let answer = ask(service, &payload(&for_line_notation(graph), "graph_to_inchi"))?;
    Ok((text_of(&answer, "inchi")?, answer["inchikey"].as_str().unwrap_or_default().to_owned()))
}

fn possible_ez(bond: &Bond, graph: &MolGraph) -> bool {
    bond.order == 2 && graph.degree(bond.a1_id) >= 2 && graph.degree(bond.a2_id) >= 2
}

pub fn to_mol(service: &Service, graph: &MolGraph) -> Result<String> {
    let drawn = scaled_for_mol(graph);
    // Los grupos abreviados llegan como átomos de verdad, colocados junto al suyo.
    let graph = abbreviations::expand(&drawn);
    let place: Vec<i64> = graph.atoms().map(|atom| atom.id).filter(|id| drawn.atom(*id).is_none()).collect();
    let annotated = has_annotations(&graph);
    // V2000 numera con tres cifras.
    let large = graph.atoms().len() > 999 || graph.bonds().len() > 999;
    let unusual = has_repeated_bonds(&graph)
        || graph.atoms().any(|a| a.is_coordination_center || molfile::is_pseudoatom(&a.element));
    if unusual && (annotated || large) {
        return Err("MOL no puede guardar a la vez las etiquetas y el R/S o E/Z de esta estructura. \
                    Use CML o el documento de ChemUSON."
            .into());
    }
    if unusual {
        return Ok(molfile::write(&drawn));
    }
    let mut request = payload(&graph, "graph_to_molblock");
    request["v3000"] = large.into();
    request["place"] = place.into();
    match ask(service, &request).and_then(|answer| text_of(&answer, "molblock")) {
        Ok(text) => {
            let text = crate::chains::fischer_block(&graph, molfile::normalize_header(&text));
            Ok(crate::chains::wedge_block(&graph, text))
        }
        Err(error) if annotated || large => Err(error),
        // Una valencia que RDKit rechaza no impide guardar el dibujo.
        Err(_) => Ok(molfile::write(&drawn)),
    }
}

/// Exporta y vuelve a leer el resultado para avisar de lo que se pierde.
pub fn export(service: &Service, graph: &MolGraph, format: Format) -> Result<Exported> {
    if graph.is_empty() {
        return Err("No hay ninguna estructura que exportar.".into());
    }
    let (text, losses) = match format {
        Format::Smiles => {
            let text = to_smiles(service, graph)?;
            let losses = losses(service, &for_line_notation(graph), "smiles", Ok(&text));
            (text, losses)
        }
        Format::Inchi => {
            let text = to_inchi(service, graph)?.0;
            let losses = losses(service, &for_line_notation(graph), "inchi", Ok(&text));
            (text, losses)
        }
        Format::InchiKey => (to_inchi(service, graph)?.1, Losses::default()),
        Format::Mol => {
            let text = to_mol(service, graph)?;
            let losses = losses(service, &abbreviations::expand(graph), "mol", Ok(&text));
            (text, losses)
        }
        Format::Cml => {
            let text = cml::write(service, graph);
            // Otro programa no conoce las extensiones de ChemUSON.
            let mut plain = String::with_capacity(text.len());
            let mut rest = text.as_str();
            while let Some((before, after)) = rest.split_once(" chemuson:") {
                plain.push_str(before);
                rest = after.splitn(3, '"').nth(2).unwrap_or("");
            }
            plain.push_str(rest);
            let losses = match cml::read(service, &plain) {
                Ok(reading) => losses(service, graph, "cml", Err(&reading.graph)),
                Err(_) => Losses { unverified: true, ..Losses::default() },
            };
            (text, losses)
        }
    };
    Ok(Exported { text, losses })
}

/// Si es un nitrógeno con tres sustituyentes, si dos de ellos cierran con él un anillo de tres.
fn trapped(graph: &MolGraph, id: i64) -> Option<bool> {
    let near: Vec<i64> = graph.bonds_of(id).map(|bond| bond.a1_id + bond.a2_id - id).collect();
    let small = near.iter().any(|a| near.iter().any(|b| a != b && graph.bond_between(*a, *b).is_some()));
    let nitrogen = graph.atom(id).is_some_and(|atom| atom.element == "N" && atom.charge == 0);
    (nitrogen && near.len() == 3).then_some(small)
}

/// Guarda en el grafo los descriptores que RDKit asigna al leer un texto. Da cuántos no caben en él.
///
/// El de un nitrógeno con tres sustituyentes sólo existe porque un anillo no lo deja invertirse, y ningún
/// dibujo plano lo sostiene: guardarlo dejaba la quinina sin InChI, MOL ni SMILES. En ella no se pierde
/// nada, que lo fijan los carbonos de la jaula; en una aziridina, sí.
fn apply_metadata(graph: &mut MolGraph, metadata: &Value) -> usize {
    let ids: Vec<i64> = graph.atoms().map(|atom| atom.id).collect();
    let id = |value: &Value| value.as_u64().and_then(|i| ids.get(i as usize)).copied().unwrap_or(0);
    let list = |key: &str| metadata[key].as_array().map_or(&[][..], Vec::as_slice);
    let trapped = |id: i64| trapped(graph, id);
    let centres: Vec<(i64, Option<bool>)> = list("tetrahedral_centers")
        .iter()
        .map(|entry| id(&entry["atom_index"]))
        .map(|id| (id, trapped(id)))
        .collect();
    let alone = centres.iter().all(|(_, trapped)| trapped.is_some());
    let lost = centres.iter().filter(|(_, trapped)| trapped.is_some_and(|small| small || alone)).count();
    for entry in list("chiral_centers") {
        if centres.iter().any(|(at, trapped)| *at == id(&entry["atom_idx"]) && trapped.is_some()) {
            continue;
        }
        if let (Some(atom), Some(label @ ("R" | "S"))) =
            (graph.atom(id(&entry["atom_idx"])), entry["cip"].as_str())
        {
            let atom = Atom { stereo_cip: Some(label.to_owned()), ..atom.clone() };
            graph.put_atom(atom);
        }
    }
    for entry in list("stereo_bonds") {
        let ends = (id(&entry["begin_atom_idx"]), id(&entry["end_atom_idx"]));
        let Some(bond) = graph.bond_between(ends.0, ends.1).filter(|bond| bond.order == 2) else { continue };
        if let Some(label @ ("E" | "Z")) = entry["stereo"].as_str() {
            let bond = Bond { stereo_ez: Some(label.to_owned()), ..bond.clone() };
            graph.put_bond(bond);
        }
    }
    lost
}

pub fn from_smiles(service: &Service, smiles: &str) -> Result<MolGraph> {
    from_smiles_telling(service, smiles).map(|(graph, _)| graph)
}

/// La estructura de un SMILES, y lo que el texto dice y no se ha podido conservar.
pub fn from_smiles_telling(service: &Service, smiles: &str) -> Result<(MolGraph, Option<String>)> {
    let (graph, lost) = depict(service, smiles, "smiles")?;
    let warning = match lost {
        0 => None,
        1 => {
            Some("El SMILES declara la configuración de un doble enlace, aleno, cumuleno o nitrógeno que no se ha podido leer.".into())
        }
        n => Some(format!(
            "El SMILES declara {n} configuraciones de dobles enlaces, alenos, cumulenos o nitrógenos que no se han podido leer."
        )),
    };
    Ok((graph, warning))
}

pub fn from_inchi(service: &Service, inchi: &str) -> Result<MolGraph> {
    from_inchi_telling(service, inchi).map(|(graph, _)| graph)
}

/// Lo mismo, de un InChI. RDKit no lee todas sus configuraciones —la de un aleno, por ejemplo— y no
/// lo dice: se ve volviendo a escribirlo.
pub fn from_inchi_telling(service: &Service, inchi: &str) -> Result<(MolGraph, Option<String>)> {
    let (graph, _) = depict(service, inchi, "inchi")?;
    let layers = |text: &str| -> Vec<String> {
        text.trim().split('/').filter(|layer| layer.starts_with(['b', 't', 'm'])).map(str::to_owned).collect()
    };
    let said = layers(inchi);
    let kept = said.is_empty() || to_inchi(service, &graph).is_ok_and(|(again, _)| layers(&again) == said);
    let warning = "No se ha podido leer toda la configuración que declara el InChI.";
    Ok((graph, (!kept).then(|| warning.into())))
}

/// Dibuja el texto, y dice cuántas cadenas declaradas en él no se han podido dibujar.
fn depict(service: &Service, text: &str, format: &str) -> Result<(MolGraph, usize)> {
    // Átomos uno encima de otro se leerían como uno solo, y un doble enlace con los dos sustituyentes
    // hacia el mismo lado no se lee: entonces se prueba con otra colocación, y vale la mejor.
    let faults = |graph: &MolGraph| (crate::prepare::stacks(graph), illegible(graph));
    let (graph, held) = depicted(service, text, format, false)?;
    let mut graph = crate::prepare::unstacked(graph);
    let worst = faults(&graph);
    if worst != (false, 0) {
        let other = crate::prepare::unstacked(depicted(service, text, format, true)?.0);
        if faults(&other) < worst {
            graph = other;
        }
    }
    let lost = line::declare(&mut graph, if format == "smiles" { text } else { "" });
    move_wedges(&mut graph);
    let lost = lost + line::origins(&mut graph, if format == "smiles" { text } else { "" });
    Ok((scale_to(&graph, BOND_LENGTH), lost + held))
}

/// Pone en otro enlace las cuñas que donde están no se leen.
fn move_wedges(graph: &mut MolGraph) {
    for (id, wedge) in crate::wedges::readable(graph) {
        if let Some(mut bond) = graph.bond(id).cloned() {
            crate::redraw::set_wedge(&mut bond, wedge);
            graph.put_bond(bond);
        }
    }
}

/// Cuántos dobles enlaces y centros declarados no se pueden leer en el dibujo.
fn illegible(graph: &MolGraph) -> usize {
    let mut graph = graph.clone();
    move_wedges(&mut graph);
    let graph = &graph;
    let m = perception::structural(graph);
    let layout = perception::layout(graph, &m);
    let declared = |bond: usize| graph.bond(m.bond_id(bond)).is_some_and(|bond| bond.stereo_ez.is_some());
    let wedged = |atom: usize| {
        let mut bonds = graph.bonds_of(m.atom_id(atom));
        bonds.any(|bond| is_directional(bond) && bond.a1_id == m.atom_id(atom))
    };
    let bonds = (0..m.bond_count()).filter(|bond| layout.bonds[*bond].is_err() && declared(*bond));
    let centres = (0..m.atom_count()).filter(|atom| layout.centres[*atom].is_err() && wedged(*atom));
    bonds.count() + centres.count()
}

/// Lo que RDKit dibuja, con lo que el bloque no dice. Con `roomy`, por el método que deja más sitio.
fn depicted(service: &Service, text: &str, format: &str, roomy: bool) -> Result<(MolGraph, usize)> {
    let request = json!({"mode": "to_molblock", "value": text.trim(), "format": format, "roomy": roomy});
    let answer = ask(service, &request)?;
    let mut graph = molfile::read(&text_of(&answer, "molblock")?)?;
    // Un SMILES o un InChI dicen todos los hidrógenos, también los que no escriben: el P de
    // «CP(=O)C» lleva uno. El documento no lo deduciría, y un MOL no lo cuenta.
    let ids: Vec<i64> = graph.atoms().map(|atom| atom.id).collect();
    for (id, count) in ids.into_iter().zip(answer["hydrogens"].as_array().into_iter().flatten()) {
        molfile::keep_hydrogens(&mut graph, id, count.as_i64().unwrap_or(-1) as i32);
    }
    let lost = apply_metadata(&mut graph, &answer["metadata"]);
    // Este dibujo es nuestro: la cuña de un nitrógeno, que nadie leería, sobra.
    let useless = |bond: &&Bond| is_directional(bond) && trapped(&graph, bond.a1_id).is_some();
    for mut bond in graph.bonds().filter(useless).cloned().collect::<Vec<_>>() {
        crate::redraw::set_wedge(&mut bond, None);
        graph.put_bond(bond);
    }
    apply_dative(&mut graph, &answer["dative"]);
    Ok((graph, lost))
}

/// Los enlaces que el bloque trae como sencillos y son de coordinación: donante, metal y los
/// hidrógenos de cada uno, que el bloque no puede decir bien porque contó ese enlace.
fn apply_dative(graph: &mut MolGraph, dative: &Value) {
    let ids: Vec<i64> = graph.atoms().map(|atom| atom.id).collect();
    for pair in dative.as_array().into_iter().flatten() {
        let end = |at: usize| pair[at].as_u64().and_then(|index| ids.get(index as usize)).copied();
        let (Some(donor), Some(metal)) = (end(0), end(1)) else { continue };
        let Some(bond) = graph.bond_between(donor, metal).cloned() else { continue };
        graph.put_bond(Bond { style: BondStyle::Coordination, donor_atom_id: Some(donor), ..bond });
        for (id, count) in [(donor, &pair[2]), (metal, &pair[3])] {
            if let Some(count) = count.as_i64() {
                molfile::keep_hydrogens(graph, id, count as i32);
            }
        }
    }
}

pub fn from_mol(service: &Service, text: &str) -> Result<MolGraph> {
    Ok(scale_to(&unscaled_from_mol(service, text)?, BOND_LENGTH))
}

/// En las coordenadas del archivo.
fn unscaled_from_mol(service: &Service, text: &str) -> Result<MolGraph> {
    let text = molfile::normalize_header(text);
    let graph = match molfile::read(&text) {
        Ok(graph) => graph,
        // RDKit entiende V3000 y otras variantes; se le pide el V2000.
        Err(error) => {
            let request = json!({"mode": "to_molblock", "value": text, "format": "molblock"});
            let answer =
                ask(service, &request).map_err(|reason| if error == "V3000" { reason } else { error })?;
            let mut graph = molfile::read(&text_of(&answer, "molblock")?)
                .map_err(|_| "El MOL V3000 usa algo que ChemUSON no sabe leer.".to_owned())?;
            apply_metadata(&mut graph, &answer["metadata"]);
            apply_dative(&mut graph, &answer["dative"]);
            return Ok(graph);
        }
    };
    let mut graph = graph;
    let stereo = graph.bonds().any(|bond| is_directional(bond) || possible_ez(bond, &graph));
    if stereo || molfile::has_parities(&text) {
        let request = json!({"mode": "text", "value": text, "format": "molblock"});
        let answer = service
            .request(&request, LIMIT)
            .map_err(|fault| format!("No se pudo comprobar la estereoquímica del MOL. {fault}"))?;
        apply_metadata(&mut graph, &answer["stereo_metadata"]);
    }
    Ok(graph)
}

/// Estructuras de un archivo ChemDraw, en las posiciones del original.
pub fn from_chemdraw(service: &Service, data: &[u8]) -> Result<Vec<MolGraph>> {
    let binary = data.starts_with(b"VjCD0100");
    let value = if binary {
        data.iter().map(|byte| format!("{byte:02x}")).collect()
    } else {
        String::from_utf8_lossy(data).into_owned()
    };
    let request = json!({"mode": "chemdraw", "value": value, "format": if binary { "cdx" } else { "cdxml" }});
    let answer = service
        .request_with(&request, Duration::from_secs(30), &Cancel::new(), |_| {})
        .map_err(|fault| fault.to_string())?;
    let blocks = answer["molblocks"].as_array().cloned().unwrap_or_default();
    let mut graphs: Vec<MolGraph> = blocks
        .iter()
        .filter_map(Value::as_str)
        .filter_map(|block| unscaled_from_mol(service, block).ok())
        .collect();
    if graphs.is_empty() {
        return Err("El archivo de ChemDraw no contiene estructuras que se puedan leer.".into());
    }
    // Una sola escala para todas: así conservan sus posiciones relativas.
    let lengths: Vec<f64> = graphs.iter().flat_map(bond_lengths).collect();
    let mean = lengths.iter().sum::<f64>() / lengths.len().max(1) as f64;
    if mean > 0.0 {
        let factor = BOND_LENGTH / mean;
        graphs.iter_mut().for_each(|graph| *graph = scaled(graph, factor));
    }
    Ok(graphs)
}

/// Propiedades calculadas de una estructura.
pub fn summary(service: &Service, graph: &MolGraph, cancel: &Cancel) -> Result<Value> {
    let graph = for_line_notation(graph);
    let mut answer = service
        .request_with(&payload(&graph, "graph_summary"), LIMIT, cancel, |_| {})
        .map_err(|fault| fault.to_string())?;
    if let Some(smiles) = answer["smiles"].as_str() {
        answer["smiles"] = line::spell(smiles.to_owned(), &graph, &written(&answer)).into();
    }
    Ok(answer)
}
