//! Desplazamientos estimados de ¹H y ¹³C, y los dos picos de masas.
//!
//! **Esto no es un espectro.** Son los valores típicos de un entorno químico,
//! los que aparecen en cualquier tabla de referencia: un metilo alifático
//! sobre 0,9 ppm, un aromático sobre 7,2, un carbonilo sobre 175. No se
//! simula nada, no se resuelve ningún hamiltoniano y no se predice ni
//! multiplicidad ni acoplamiento. Sirve para orientarse al dibujar, no para
//! asignar un espectro medido.
//!
//! Son las mismas reglas de la versión histórica en Python
//! (`src/chemuson/spectroscopy/service.py`, «heuristic-v1»), con sus mismos
//! valores y sus mismas confianzas. Lo único que cambia es de dónde salen los
//! hidrógenos: aquí se cuentan con el modelo de valencia de la aplicación, el
//! mismo que usa el resto del programa, en vez de con una estimación aparte.

use chemuson_document::{AtomId, MolGraph};

use crate::elemental::ELECTRON;

/// Un desplazamiento estimado para un átomo del dibujo.
#[derive(Clone, Debug, PartialEq)]
pub struct Peak {
    pub atom: AtomId,
    /// En ppm.
    pub shift: f64,
    /// Cuántos hidrógenos lleva ese átomo; 0 en los de carbono-13.
    pub hydrogens: i32,
    pub environment: &'static str,
    /// Entre 0 y 1. Son todas bajas a propósito: es una estimación.
    pub confidence: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct MassPeak {
    pub mz: f64,
    /// La del ion que da el pico, no la del dibujo.
    pub charge: i32,
    /// Relativa, en tanto por ciento.
    pub intensity: f64,
    pub label: &'static str,
    pub confidence: f64,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Spectra {
    pub proton: Vec<Peak>,
    pub carbon: Vec<Peak>,
    pub mass: Vec<MassPeak>,
    /// Confianza media de lo que haya.
    pub confidence: f64,
}

const ELECTRONEGATIVE: [&str; 6] = ["N", "O", "F", "Cl", "Br", "I"];

fn neighbors<'a>(graph: &'a MolGraph, id: AtomId) -> impl Iterator<Item = &'a str> + 'a {
    graph
        .bonds_of(id)
        .filter(|bond| bond.style.is_structural())
        .filter_map(move |bond| graph.atom(bond.other(id)).map(|atom| atom.element.as_str()))
}

fn has_neighbor(graph: &MolGraph, id: AtomId, elements: &[&str]) -> bool {
    neighbors(graph, id).any(|element| elements.contains(&element))
}

fn has_order(graph: &MolGraph, id: AtomId, order: i32) -> bool {
    graph.bonds_of(id).any(|bond| bond.order == order)
}

/// Un doble enlace **a** uno de estos elementos.
///
/// La versión en Python se conformaba con que el átomo tuviera un doble
/// enlace cualquiera y además un vecino heteroátomo, y eso convierte en
/// «carbonilo» al carbono aromático de un éster: tiene su doble enlace dentro
/// del anillo y un oxígeno al lado. Un C aromático unido a O no resuena a 175
/// ppm, así que aquí se exige que el doble enlace vaya al heteroátomo.
fn double_to(graph: &MolGraph, id: AtomId, elements: &[&str]) -> bool {
    graph
        .bonds_of(id)
        .filter(|bond| bond.order == 2 && bond.style.is_structural())
        .any(|bond| graph.atom(bond.other(id)).is_some_and(|atom| elements.contains(&atom.element.as_str())))
}

/// Si el átomo pertenece a un anillo aromático.
///
/// Un dibujo importado viene en forma de Kekulé: los enlaces alternan simple y
/// doble y nadie ha marcado nada como aromático. Así que hay que verlo. Se
/// busca un anillo de cinco o seis que pase por el átomo y en el que **cada
/// miembro** aporte algo al sistema: o tiene un doble enlace dentro del
/// anillo, o es un heteroátomo con pares libres. El ciclohexeno no pasa —le
/// sobran metilenos—, el ciclopentadieno tampoco, y el benceno, la piridina,
/// el furano, el pirrol y el tiofeno sí.
fn is_aromatic(graph: &MolGraph, id: AtomId) -> bool {
    if graph.bonds_of(id).any(|bond| bond.is_aromatic && bond.style.affects_valence()) {
        return true;
    }
    rings_through(graph, id).iter().any(|ring| is_aromatic_ring(graph, ring))
}

/// Los anillos de cinco y seis que pasan por un átomo.
fn rings_through(graph: &MolGraph, id: AtomId) -> Vec<Vec<AtomId>> {
    let mut found = Vec::new();
    let mut path = vec![id];
    walk(graph, id, id, &mut path, &mut found);
    found
}

fn walk(graph: &MolGraph, from: AtomId, start: AtomId, path: &mut Vec<AtomId>, found: &mut Vec<Vec<AtomId>>) {
    for bond in graph.bonds_of(from).filter(|bond| bond.style.is_structural()) {
        let next = bond.other(from);
        if next == start && path.len() >= 5 {
            found.push(path.clone());
            continue;
        }
        if path.len() >= 6 || path.contains(&next) {
            continue;
        }
        path.push(next);
        walk(graph, next, start, path, found);
        path.pop();
    }
}

fn is_aromatic_ring(graph: &MolGraph, ring: &[AtomId]) -> bool {
    ring.iter().all(|id| {
        let inside = |other: &AtomId| ring.contains(other);
        let doubled = graph
            .bonds_of(*id)
            .any(|bond| bond.order == 2 && bond.style.is_structural() && inside(&bond.other(*id)));
        let lone_pair =
            graph.atom(*id).is_some_and(|atom| ["N", "O", "S", "Se"].contains(&atom.element.as_str()));
        doubled || lone_pair
    })
}

/// Un carbono con doble enlace a O, N o S: el vecino que convierte en «alfa».
fn is_carbonyl(graph: &MolGraph, id: AtomId, hetero: &[&str]) -> bool {
    graph.atom(id).is_some_and(|atom| atom.element == "C") && double_to(graph, id, hetero)
}

fn near_carbonyl(graph: &MolGraph, id: AtomId, hetero: &[&str]) -> bool {
    graph
        .bonds_of(id)
        .filter(|bond| bond.style.is_structural())
        .any(|bond| is_carbonyl(graph, bond.other(id), hetero))
}

fn proton_on_carbon(graph: &MolGraph, id: AtomId, hydrogens: i32) -> (f64, &'static str, f64) {
    if is_aromatic(graph, id) {
        return (7.2, "aromático", 0.58);
    }
    if has_order(graph, id, 2) {
        if double_to(graph, id, &["O"]) {
            return (9.8, "aldehídico", 0.56);
        }
        return (5.4, "vinílico", 0.50);
    }
    if has_neighbor(graph, id, &ELECTRONEGATIVE) {
        return (3.5, "alquilo unido a heteroátomo", 0.55);
    }
    if near_carbonyl(graph, id, &["O", "N", "S"]) {
        return (2.2, "alfa carbonilo", 0.53);
    }
    match hydrogens {
        3 => (0.9, "metilo alifático", 0.48),
        2 => (1.3, "metileno alifático", 0.48),
        _ => (1.5, "metino alifático", 0.46),
    }
}

fn proton_on_hetero(graph: &MolGraph, id: AtomId, element: &str) -> (f64, &'static str, f64) {
    match element {
        "O" if near_carbonyl(graph, id, &["O"]) => (10.5, "ácido carboxílico O–H", 0.45),
        "O" => (2.5, "alcohol o fenol O–H, intercambiable", 0.42),
        "N" => (3.0, "N–H intercambiable", 0.40),
        _ => (2.2, "S–H intercambiable", 0.38),
    }
}

fn carbon_shift(graph: &MolGraph, id: AtomId, hydrogens: i32) -> (f64, &'static str, f64) {
    if double_to(graph, id, &["O", "N", "S"]) {
        return (175.0, "carbonilo", 0.58);
    }
    if is_aromatic(graph, id) {
        return (128.0, "aromático", 0.58);
    }
    if has_order(graph, id, 2) {
        return (115.0, "alqueno", 0.50);
    }
    if has_neighbor(graph, id, &ELECTRONEGATIVE) {
        return (62.0, "unido a heteroátomo", 0.55);
    }
    if near_carbonyl(graph, id, &["O", "N", "S"]) {
        return (32.0, "alfa carbonilo", 0.52);
    }
    match hydrogens {
        3 => (15.0, "metilo alifático", 0.48),
        2 => (28.0, "metileno alifático", 0.48),
        _ => (35.0, "metino o cuaternario", 0.44),
    }
}

/// `exact_mass` es la masa monoisotópica **de lo dibujado**, que ya calcula el análisis: la de un ion
/// trae descontados los electrones que le faltan. Sin ella
/// no se inventa ningún pico de masas.
pub fn estimate(graph: &MolGraph, exact_mass: Option<f64>) -> Spectra {
    let graph = &crate::abbreviations::expand(graph);
    let mut spectra = Spectra::default();
    let mut ids: Vec<AtomId> = graph.atoms().map(|atom| atom.id).collect();
    ids.sort_unstable();
    for id in ids {
        let Some(atom) = graph.atom(id) else { continue };
        let element = atom.element.clone();
        let hydrogens = graph.total_hydrogens(id);
        if hydrogens > 0 {
            let shift = match element.as_str() {
                "C" => Some(proton_on_carbon(graph, id, hydrogens)),
                "O" | "N" | "S" => Some(proton_on_hetero(graph, id, &element)),
                _ => None,
            };
            if let Some((shift, environment, confidence)) = shift {
                spectra.proton.push(Peak {
                    atom: id,
                    shift: (shift * 100.0).round() / 100.0,
                    hydrogens,
                    environment,
                    confidence,
                });
            }
        }
        if element == "C" {
            let (shift, environment, confidence) = carbon_shift(graph, id, hydrogens);
            spectra.carbon.push(Peak {
                atom: id,
                shift: (shift * 10.0).round() / 10.0,
                hydrogens: 0,
                environment,
                confidence,
            });
        }
    }
    if let Some(mass) = exact_mass.filter(|mass| *mass > 0.0) {
        let charge = graph.total_charge();
        let ion = |mass: f64, charge: i32, intensity: f64, label| MassPeak {
            mz: (mass / f64::from(charge.abs()) * 10000.0).round() / 10000.0,
            charge,
            intensity,
            label,
            confidence: 0.70,
        };
        let radical = graph.atoms().map(|atom| atom.radical_electrons.max(0)).sum::<i32>() % 2 == 1;
        // Lo que ya es un ion se ve tal cual; ponerle otro protón sería otra especie. Y de
        // varios fragmentos no hay un pico molecular.
        spectra.mass = match charge {
            _ if graph.components().len() != 1 => Vec::new(),
            // Al perder un electrón queda uno suelto, salvo que lo perdido fuera el que ya lo estaba.
            0 => vec![
                ion(mass - ELECTRON, 1, 100.0, if radical { "[M]⁺" } else { "[M]⁺•" }),
                ion(mass + 1.007_825 - ELECTRON, 1, 35.0, "[M+H]⁺"),
            ],
            charge => vec![ion(mass, charge, 100.0, "ion dibujado")],
        };
    }
    let all = spectra
        .proton
        .iter()
        .chain(&spectra.carbon)
        .map(|peak| peak.confidence)
        .chain(spectra.mass.iter().map(|peak| peak.confidence));
    let values: Vec<f64> = all.collect();
    spectra.confidence = match values.len() {
        0 => 0.0,
        n => (values.iter().sum::<f64>() / n as f64 * 100.0).round() / 100.0,
    };
    spectra
}

/// Los picos agrupados por desplazamiento, que es como se lee un espectro:
/// un metilo con tres hidrógenos y otro metilo con tres hidrógenos son una
/// sola señal de seis.
pub fn grouped(peaks: &[Peak]) -> Vec<(f64, i32, &'static str, usize)> {
    let mut groups: Vec<(f64, i32, &'static str, usize)> = Vec::new();
    for peak in peaks {
        match groups.iter_mut().find(|(shift, _, environment, _)| {
            (*shift - peak.shift).abs() < 0.001 && *environment == peak.environment
        }) {
            Some((_, hydrogens, _, count)) => {
                *hydrogens += peak.hydrogens;
                *count += 1;
            }
            None => groups.push((peak.shift, peak.hydrogens, peak.environment, 1)),
        }
    }
    groups.sort_by(|a, b| b.0.total_cmp(&a.0));
    groups
}
