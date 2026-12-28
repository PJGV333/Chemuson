//! Ureas y tioureas, con sus sustituyentes en los nitrógenos.
//!
//! La IUPAC conserva «urea» y «thiourea» como nombres del compuesto
//! progenitor, y lo que cuelga de los nitrógenos se cita como prefijos con
//! los localizadores N y N'. Son la familia con la que trabaja el
//! propietario —receptores supramoleculares—, y el motor general no sabía
//! nombrarlas: una N-metilurea salía como «1-acylamidomethane».

use super::substituents::{alkyl_name, ring};
use super::view::{Rings, Set, View};
use chemuson_document::AtomId;

/// Los dos nitrógenos y el carbono del núcleo.
struct Core {
    carbon: AtomId,
    nitrogens: [AtomId; 2],
    sulfur: bool,
}

/// Busca el núcleo N–C(=O)–N o N–C(=S)–N de la molécula.
fn core(view: &View) -> Option<Core> {
    let mut found = None;
    for carbon in view.atoms().filter(|atom| view.is(*atom, "C")) {
        let around = view.heavy(carbon);
        if around.len() != 3 {
            continue;
        }
        // Un oxígeno o un azufre terminal con doble enlace.
        let chalcogen = around.iter().copied().find(|other| {
            (view.is(*other, "O") || view.is(*other, "S"))
                && view.order(carbon, *other) == 2
                && view.heavy(*other).len() == 1
        });
        let Some(chalcogen) = chalcogen else { continue };
        let nitrogens: Vec<AtomId> = around
            .iter()
            .copied()
            .filter(|other| view.is(*other, "N") && view.order(carbon, *other) == 1)
            .collect();
        let [first, second] = nitrogens[..] else { continue };
        // Un nitrógeno unido a otro carbonilo es un biuret o una imida: eso
        // ya no es una urea sustituida y aquí no se nombra.
        let clean = |nitrogen: AtomId| {
            view.heavy(nitrogen).into_iter().all(|other| {
                other == carbon
                    || !view
                        .heavy(other)
                        .iter()
                        .any(|far| *far != nitrogen && (view.is(*far, "O") || view.is(*far, "S")))
            })
        };
        if !clean(first) || !clean(second) || view.charge(carbon) != 0 {
            continue;
        }
        if found.is_some() {
            // Dos núcleos: no es una urea sustituida.
            return None;
        }
        found = Some(Core { carbon, nitrogens: [first, second], sulfur: view.is(chalcogen, "S") });
    }
    found
}

/// Prefijo de cada cosa que cuelga de un nitrógeno.
fn branches(view: &View, nitrogen: AtomId, core: &Core, rings: &Rings) -> Option<Vec<String>> {
    let blocked: Set = [core.carbon, nitrogen].into_iter().collect();
    let mut names = Vec::new();
    for other in view.heavy(nitrogen) {
        if other == core.carbon {
            continue;
        }
        if view.order(nitrogen, other) != 1 {
            return None;
        }
        let name =
            ring(view, other, &blocked, Some(rings)).or_else(|| alkyl_name(view, other, &blocked).ok())?;
        names.push(name);
    }
    names.sort();
    Some(names)
}

/// Los prefijos, juntos: el mismo sustituyente en los dos nitrógenos se cita
/// una sola vez con sus dos localizadores.
fn prefixes(unprimed: &[String], primed: &[String]) -> String {
    const COUNTS: [&str; 5] = ["", "di", "tri", "tetra", "penta"];
    let mut groups: Vec<(String, Vec<&str>)> = Vec::new();
    for (names, locant) in [(unprimed, "N"), (primed, "N'")] {
        for name in names {
            match groups.iter_mut().find(|(each, _)| each == name) {
                Some((_, locants)) => locants.push(locant),
                None => groups.push((name.clone(), vec![locant])),
            }
        }
    }
    groups.sort_by(|a, b| a.0.cmp(&b.0));
    let part = |(name, locants): (String, Vec<&str>)| {
        let count = *COUNTS.get(locants.len() - 1).unwrap_or(&"poli");
        format!("{}-{count}{name}", locants.join(","))
    };
    groups.into_iter().map(part).collect::<Vec<String>>().join("-")
}

/// Nombre de la molécula si es una urea o una tiourea sustituida.
pub fn name(view: &View, rings: &Rings) -> Option<String> {
    let core = core(view)?;
    let parent = if core.sulfur { "thiourea" } else { "urea" };
    let first = branches(view, core.nitrogens[0], &core, rings)?;
    let second = branches(view, core.nitrogens[1], &core, rings)?;
    if first.is_empty() && second.is_empty() {
        return Some(parent.to_owned());
    }
    // El nitrógeno sin prima es el que lleva el sustituyente que se cita
    // antes por orden alfabético.
    let swap = first.is_empty() || (!second.is_empty() && second < first);
    let (unprimed, primed) = if swap { (second, first) } else { (first, second) };
    Some(format!("{}{parent}", prefixes(&unprimed, &primed)))
}
