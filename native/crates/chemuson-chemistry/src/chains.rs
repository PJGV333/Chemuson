//! Los alenos y cumulenos que un dibujo declara, para que nadie se los lleve por delante.
//!
//! RDKit no lee la configuración de una cadena de dobles enlaces: la olvida al escribir un
//! formato y no la repone al redibujar. Lo que aquí se hace es mirarla con el motor propio
//! antes y después.

use std::collections::BTreeMap;

use chemuson_document::perception::{self, engine::stereo::Ligand};
use chemuson_document::{AtomId, BondId, BondStereo, BondStyle, MolGraph};

use crate::redraw::set_wedge;

/// Por las dos puntas de cada cadena, cómo están puestas la una respecto de la otra. No depende
/// de prioridades: se dice del ligando de identificador más bajo de cada punta.
fn declared(graph: &MolGraph) -> BTreeMap<[AtomId; 2], (Vec<AtomId>, bool)> {
    if !graph.bonds().any(|bond| bond.order == 2) {
        return BTreeMap::new();
    }
    let m = perception::structural(graph);
    let one = |chain: perception::engine::stereo::Chain| {
        let seen = chain.seen.ok()?;
        let last = chain.atoms.len() - 1;
        let mut same = seen.together;
        for ((tip, inner), first) in [(0, 1), (last, last - 1)]
            .map(|(a, b)| (chain.atoms[a], chain.atoms[b]))
            .into_iter()
            .zip(seen.ligands)
        {
            let others = m.neighbors(tip).iter().map(|near| near.atom).filter(|atom| *atom != inner);
            same ^= others.min_by_key(|atom| m.atom_id(*atom)).map(Ligand::Atom) != Some(first);
        }
        let mut atoms: Vec<AtomId> = chain.atoms.iter().map(|atom| m.atom_id(*atom)).collect();
        if atoms[0] > atoms[last] {
            atoms.reverse();
        }
        Some(([atoms[0], atoms[last]], (atoms, same)))
    };
    perception::layout(graph, &m).chains.into_iter().filter_map(one).collect()
}

/// Cuántas cadenas declaradas en `graph` no están en `other`, donde los átomos pueden tener otros
/// nombres, y si alguna de las que quedan dice otra cosa.
pub(crate) fn missing(graph: &MolGraph, other: Option<&MolGraph>) -> (usize, bool) {
    let letters = |graph: &MolGraph| {
        if declared(graph).is_empty() {
            return Vec::new();
        }
        let m = perception::structural(graph);
        let chains = perception::layout(graph, &m).chains;
        // Un eje dibujado que depende de otra unidad sin declarar no tiene letra, pero está.
        let told = |one: &perception::Assignment| {
            chains[one.site.chain?].seen.ok()?;
            (one.status != perception::Status::NotStereogenic).then(|| one.letter().unwrap_or("?"))
        };
        let mut all: Vec<_> = perception::assign(graph, &m, 0).iter().filter_map(told).collect();
        all.sort_unstable();
        all
    };
    let ours = letters(graph);
    let theirs = other.filter(|_| !ours.is_empty()).map(letters).unwrap_or_default();
    (ours.len().saturating_sub(theirs.len()), ours.len() == theirs.len() && ours != theirs)
}

/// Las cuñas que hay que poner en `after`, el mismo grafo redibujado, para que cada cadena siga
/// como en `before`. `None` si no se puede: ese dibujo no vale.
pub(crate) fn restore(
    before: &MolGraph,
    after: &MolGraph,
) -> Option<BTreeMap<BondId, Option<(AtomId, BondStereo)>>> {
    let wanted = declared(before);
    let mut out = BTreeMap::new();
    if wanted.is_empty() {
        return Some(out);
    }
    let mut now = after.clone();
    for (ends, (atoms, same)) in &wanted {
        if declared(&now).get(ends).is_some_and(|(_, seen)| seen == same) {
            continue;
        }
        // Un cumuleno plano lo dicen los sitios de los átomos: no hay cuña que lo arregle.
        if atoms.len() % 2 == 0 {
            return None;
        }
        let tries = ends.iter().flat_map(|tip| {
            now.bonds_of(*tip)
                .filter(|bond| bond.order == 1 && bond.style == BondStyle::Plain)
                .flat_map(|bond| [BondStereo::Up, BondStereo::Down].map(|way| (*tip, bond.clone(), way)))
                .collect::<Vec<_>>()
        });
        let found = tries.into_iter().find_map(|(tip, bond, way)| {
            let (id, mut bond, mut graph) = (bond.id, bond, now.clone());
            set_wedge(&mut bond, Some((tip, way)));
            graph.put_bond(bond);
            let right = declared(&graph).get(ends).is_some_and(|(_, seen)| seen == same);
            right.then_some((id, (tip, way), graph))
        });
        let (id, wedge, graph) = found?;
        out.insert(id, Some(wedge));
        now = graph;
    }
    // Poner una no puede haber estropeado otra.
    let end = declared(&now);
    wanted.iter().all(|(ends, one)| end.get(ends) == Some(one)).then_some(out)
}

/// Añade al bloque MOL las cuñas de las puntas, que RDKit no escribe. Los átomos del bloque van
/// en el orden del grafo.
pub(crate) fn wedge_block(graph: &MolGraph, block: String) -> String {
    let wanted = declared(graph);
    if wanted.values().all(|(atoms, _)| atoms.len() % 2 == 0) || !block.contains("V2000") {
        return block;
    }
    let number: BTreeMap<AtomId, usize> =
        graph.atoms().enumerate().map(|(i, atom)| (atom.id, i + 1)).collect();
    let mut wedges = BTreeMap::new();
    for tip in
        wanted.values().filter(|(atoms, _)| atoms.len() % 2 == 1).flat_map(|(a, _)| [a[0], a[a.len() - 1]])
    {
        for bond in graph.bonds_of(tip).filter(|bond| bond.a1_id == tip && bond.order == 1) {
            let stereo = match bond.stereo {
                BondStereo::Up => 1,
                BondStereo::Down => 6,
                _ => continue,
            };
            if let (Some(from), Some(to)) = (number.get(&tip), number.get(&bond.a2_id)) {
                wedges.insert((*from, *to), stereo);
            }
        }
    }
    let mut lines: Vec<String> = block.lines().map(str::to_owned).collect();
    let count =
        |line: &str, from: usize| line.get(from..from + 3).and_then(|n| n.trim().parse::<usize>().ok());
    let Some((atoms, bonds)) = lines.get(3).and_then(|line| Some((count(line, 0)?, count(line, 3)?))) else {
        return block;
    };
    for line in lines.iter_mut().skip(4 + atoms).take(bonds) {
        let (Some(a), Some(b)) = (count(line, 0), count(line, 3)) else { continue };
        for (from, to) in [(a, b), (b, a)] {
            if let (Some(stereo), Some(tail)) = (wedges.get(&(from, to)), line.get(6..9)) {
                *line = format!("{from:>3}{to:>3}{tail}{stereo:>3}{}", line.get(12..).unwrap_or(""));
                break;
            }
        }
    }
    lines.join("\n") + "\n"
}
