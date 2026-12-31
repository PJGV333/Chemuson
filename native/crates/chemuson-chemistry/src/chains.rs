//! Los alenos y cumulenos que un dibujo declara, para que nadie se los lleve por delante.
//!
//! RDKit no lee la configuración de una cadena de dobles enlaces: la olvida al escribir un
//! formato y no la repone al redibujar. Lo que aquí se hace es mirarla con el motor propio
//! antes y después.

use std::collections::{BTreeMap, BTreeSet};

use chemuson_document::perception::engine::stereo::{Ligand, Planar};
use chemuson_document::perception::{self, engine::Molecule};
use chemuson_document::{AtomId, Bond, BondId, BondStereo, BondStyle, MolGraph};

use crate::redraw::set_wedge;

/// Por las dos puntas de cada cadena, sus átomos y cómo están puestas la una respecto de la otra.
/// No depende de prioridades: se dice del ligando de identificador más bajo de cada punta.
pub(crate) type Wanted = BTreeMap<[AtomId; 2], (Vec<AtomId>, bool)>;

pub(crate) fn declared(graph: &MolGraph) -> Wanted {
    if !graph.bonds().any(|bond| bond.order == 2) {
        return Wanted::new();
    }
    let m = perception::structural(graph);
    let chains = perception::layout(graph, &m).chains;
    chains.into_iter().filter_map(|chain| Some(normal(&m, &chain.atoms, &chain.seen.ok()?))).collect()
}

/// Quita de `wanted` las cadenas que en `graph` no son estereogénicas: con dos ligandos iguales en una
/// punta, una marca no dice nada.
pub(crate) fn only_real(graph: &MolGraph, wanted: &mut Wanted) {
    if wanted.is_empty() {
        return;
    }
    let m = perception::structural(graph);
    let chains = perception::layout(graph, &m).chains;
    let real: BTreeSet<AtomId> = perception::assign(graph, &m, 0)
        .iter()
        .filter(|one| one.status != perception::Status::NotStereogenic)
        .filter_map(|one| chains[one.site.chain?].atoms.first().map(|tip| m.atom_id(*tip)))
        .collect();
    wanted.retain(|ends, _| ends.iter().any(|tip| real.contains(tip)));
}

/// Lo que se ha visto de una cadena, dicho sin depender de qué ligando se miró.
pub(crate) fn normal(m: &Molecule, chain: &[usize], seen: &Planar) -> ([AtomId; 2], (Vec<AtomId>, bool)) {
    let last = chain.len() - 1;
    let mut same = seen.together;
    for ((tip, inner), first) in
        [(0, 1), (last, last - 1)].map(|(a, b)| (chain[a], chain[b])).into_iter().zip(seen.ligands)
    {
        let others = m.neighbors(tip).iter().map(|near| near.atom).filter(|atom| *atom != inner);
        same ^= others.min_by_key(|atom| m.atom_id(*atom)).map(Ligand::Atom) != Some(first);
    }
    let mut atoms: Vec<AtomId> = chain.iter().map(|atom| m.atom_id(*atom)).collect();
    if atoms[0] > atoms[last] {
        atoms.reverse();
    }
    ([atoms[0], atoms[last]], (atoms, same))
}

/// Las cadenas planas que nadie declaró: los átomos están en algún sitio del papel, y eso no es una
/// configuración. Se marca el doble enlace de en medio, como en un doble enlace corriente.
pub(crate) fn leave_unknown(graph: &mut MolGraph, wanted: &Wanted) {
    for (ends, (atoms, _)) in declared(graph) {
        let middle = atoms.len() / 2;
        if atoms.len() % 2 == 1 || wanted.contains_key(&ends) {
            continue;
        }
        if let Some(bond) = graph.bond_between(atoms[middle - 1], atoms[middle]).cloned() {
            graph.put_bond(Bond { stereo: BondStereo::Either, ..bond });
        }
    }
}

/// `graph` con las cadenas de `wanted` puestas como dicen, con cuñas o dando la vuelta a una punta.
pub(crate) fn impose(graph: &MolGraph, wanted: &Wanted) -> Option<MolGraph> {
    let mut now = graph.clone();
    for (ends, (atoms, same)) in wanted.iter().filter(|(_, (atoms, _))| atoms.len() % 2 == 0) {
        let seen = declared(&now).get(ends).map(|(_, seen)| seen == same);
        if seen == Some(true) {
            continue;
        }
        let last = atoms.len() - 1;
        now = turned_over(&now, atoms[0], atoms[1])
            .or_else(|| turned_over(&now, atoms[last], atoms[last - 1]))?;
    }
    for (id, wedge) in wedges_for(&now, wanted)? {
        let mut bond = now.bond(id)?.clone();
        set_wedge(&mut bond, wedge);
        now.put_bond(bond);
    }
    Some(now)
}

/// Lo que cuelga de `tip` visto en el espejo de la recta que lo une a `inner`. Las cuñas cambian con
/// él, para que sus centros sigan siendo los mismos. `None` si la punta está en un anillo.
fn turned_over(graph: &MolGraph, tip: AtomId, inner: AtomId) -> Option<MolGraph> {
    let (mut side, mut stack) = (BTreeSet::from([tip]), vec![tip]);
    while let Some(atom) = stack.pop() {
        for (_, next) in graph.neighbors(atom).filter(|(_, next)| !(atom == tip && next.id == inner)) {
            if next.id == inner {
                return None;
            }
            if side.insert(next.id) {
                stack.push(next.id);
            }
        }
    }
    let (from, to) = (graph.atom(inner)?, graph.atom(tip)?);
    let (dx, dy) = (to.x - from.x, to.y - from.y);
    let length = dx.hypot(dy);
    if length < 1e-9 {
        return None;
    }
    let (dx, dy, x0, y0) = (dx / length, dy / length, from.x, from.y);
    let mut out = graph.clone();
    for id in &side {
        let mut atom = graph.atom(*id)?.clone();
        let along = (atom.x - x0) * dx + (atom.y - y0) * dy;
        (atom.x, atom.y) = (2.0 * (x0 + along * dx) - atom.x, 2.0 * (y0 + along * dy) - atom.y);
        out.put_atom(atom);
    }
    for bond in graph.bonds().filter(|bond| side.contains(&bond.a1_id) && side.contains(&bond.a2_id)) {
        let way = match bond.stereo {
            BondStereo::Up => BondStereo::Down,
            BondStereo::Down => BondStereo::Up,
            _ => continue,
        };
        let mut bond = bond.clone();
        let from = bond.a1_id;
        set_wedge(&mut bond, Some((from, way)));
        out.put_bond(bond);
    }
    Some(out)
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
    wedges_for(after, &declared(before))
}

fn wedges_for(after: &MolGraph, wanted: &Wanted) -> Option<BTreeMap<BondId, Option<(AtomId, BondStereo)>>> {
    let mut out = BTreeMap::new();
    if wanted.is_empty() {
        return Some(out);
    }
    let mut now = after.clone();
    for (ends, (atoms, same)) in wanted {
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

/// Añade al bloque MOL las cuñas de las puntas, y las de los centros que sólo lo son por una cadena,
/// que RDKit no escribe. Los átomos del bloque van en el orden del grafo.
pub(crate) fn wedge_block(graph: &MolGraph, block: String) -> String {
    let wanted = declared(graph);
    if wanted.values().all(|(atoms, _)| atoms.len() % 2 == 0) || !block.contains("V2000") {
        return block;
    }
    let number: BTreeMap<AtomId, usize> =
        graph.atoms().enumerate().map(|(i, atom)| (atom.id, i + 1)).collect();
    let mut wedges = BTreeMap::new();
    let tips = wanted.values().filter(|(atoms, _)| atoms.len() % 2 == 1);
    let m = perception::structural(graph);
    let centres = perception::assign(graph, &m, 0)
        .into_iter()
        .filter(|one| one.hand.is_some())
        .map(|one| m.atom_id(one.site.atom));
    for tip in tips.flat_map(|(a, _)| [a[0], a[a.len() - 1]]).chain(centres) {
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
    // Donde RDKit ya ha puesto una cuña, la suya vale.
    let told: BTreeSet<usize> = marked(&block).into_iter().map(|(from, _)| from).collect();
    wedges.retain(|(from, _), _| !told.contains(from));
    write_wedges(block, &wedges)
}

/// Una Fischer en un bloque MOL: RDKit pone la cuña en el brazo de la T, donde InChI se niega a leerla.
/// Lo mismo se dice con un enlace de la cadena que se aleja.
pub(crate) fn fischer_block(graph: &MolGraph, block: String) -> String {
    let number: BTreeMap<AtomId, usize> =
        graph.atoms().enumerate().map(|(i, atom)| (atom.id, i + 1)).collect();
    let mut left = chemuson_document::fischer::centres(graph);
    left.retain(|centre, _| graph.degree(*centre) == 3);
    if left.is_empty() || !block.contains("V2000") {
        return block;
    }
    let mut wedges = BTreeMap::new();
    for (from, to) in marked(&block) {
        if left.keys().any(|centre| number[centre] == from) {
            wedges.insert((from, to), 0);
        }
    }
    // Un enlace por centro, empezando por el que menos tenga donde elegir.
    let mut used: BTreeSet<(AtomId, AtomId)> = BTreeSet::new();
    let pair = |a: AtomId, b: AtomId| (a.min(b), a.max(b));
    while !left.is_empty() {
        let free = |centre: AtomId, chain: &[AtomId; 2]| -> Vec<AtomId> {
            chain.iter().copied().filter(|to| !used.contains(&pair(centre, *to))).collect()
        };
        let Some((centre, to)) = left
            .iter()
            .map(|(centre, chain)| (*centre, free(*centre, chain)))
            .min_by_key(|(_, free)| free.len())
            .and_then(|(centre, free)| Some((centre, *free.first()?)))
        else {
            break;
        };
        used.insert(pair(centre, to));
        wedges.insert((number[&centre], number[&to]), 6);
        left.remove(&centre);
    }
    write_wedges(block, &wedges)
}

fn count(line: &str, from: usize) -> Option<usize> {
    line.get(from..from + 3).and_then(|n| n.trim().parse().ok())
}

/// Las líneas de los enlaces de un bloque V2000.
fn bond_lines(lines: &[String]) -> std::ops::Range<usize> {
    let size = lines.get(3).and_then(|line| Some((count(line, 0)?, count(line, 3)?)));
    let (atoms, bonds) = size.unwrap_or_default();
    let start = (4 + atoms).min(lines.len());
    start..(start + bonds).min(lines.len())
}

/// Los enlaces con cuña, desde su extremo estrecho.
fn marked(block: &str) -> Vec<(usize, usize)> {
    let lines: Vec<String> = block.lines().map(str::to_owned).collect();
    let wedged = lines[bond_lines(&lines)].iter().filter(|line| matches!(count(line, 9), Some(1 | 6)));
    wedged.filter_map(|line| Some((count(line, 0)?, count(line, 3)?))).collect()
}

/// Escribe esas marcas en los enlaces del bloque.
fn write_wedges(block: String, wedges: &BTreeMap<(usize, usize), usize>) -> String {
    let mut lines: Vec<String> = block.lines().map(str::to_owned).collect();
    let bonds = bond_lines(&lines);
    for line in &mut lines[bonds] {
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
