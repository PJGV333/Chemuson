//! Qué orden tiene cada enlace cuando el documento sólo dice «aromático».
//!
//! Un lector puede entregar un benceno como seis enlaces de orden 1 con marca
//! aromática —el tipo 4 de un MOL, el `order="A"` de un CML—. Contar electrones
//! sobre esos unos es contar un ciclohexano. Aquí se busca un reparto de Kekulé
//! que complete las valencias, **sin tocar el documento ni el orden almacenado**:
//! lo que sale es una lectura, y la foto la ofrece aparte
//! ([`Molecule::order`](crate::Molecule::order)).
//!
//! Una marca no es una prueba. Si los átomos marcados no tienen valencia libre
//! —un ciclohexano marcado—, no se les pone ningún doble enlace; y si la tienen
//! pero no hay reparto posible —una fórmula a la que le falta el H del pirrol—,
//! la marca queda **sin interpretar**, y quien pregunte por la aromaticidad de ese
//! anillo recibe «no se sabe».

use crate::graph::{Atom, Link, Molecule};

/// La lectura de los órdenes de una foto, por índice de enlace.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Kekule {
    /// Orden efectivo.
    pub orders: Vec<i32>,
    /// Enlaces de un sistema cuyo reparto se ha deducido aquí. Cuál de los
    /// repartos salió es arbitrario, así que su orden no distingue enlaces.
    pub derived: Vec<bool>,
    /// Marcas que no se han podido interpretar.
    pub unresolved: Vec<bool>,
}

/// Valencia habitual de un átomo con su carga. `None` si no hay una que valga.
fn valence(atom: &Atom) -> Option<i32> {
    let base = match atom.z {
        5 => return Some(if atom.charge < 0 { 4 } else { 3 }),
        6 | 14 => return Some(4 - atom.charge.abs()),
        7 | 15 | 33 => 3,
        8 | 16 | 34 | 52 => 2,
        _ => return None,
    };
    Some(base + atom.charge)
}

/// La valencia que sigue a la habitual cuando los enlaces escritos ya la pasan: el P de una λ⁵-fosfinina,
/// el S o el I de un anillo λ⁴ o λ³. De dos en dos, que es como cambian.
fn raised(atom: &Atom, bonded: i32) -> Option<i32> {
    let (usual, most) = match atom.z {
        15 | 33 | 51 => (3, 5),
        16 | 34 | 52 => (2, 6),
        17 | 35 | 53 => (1, 7),
        _ => return None,
    };
    let (usual, most) = (usual + atom.charge, most + atom.charge);
    (usual + 2..=most).step_by(2).find(|valence| bonded <= *valence)
}

/// Cuántos enlaces le faltan a un átomo con los órdenes escritos.
fn room(m: &Molecule, atom: usize) -> i32 {
    let seen = m.atom(atom);
    let bonded: i32 = m
        .neighbors(atom)
        .iter()
        .map(|n| m.bond(n.bond))
        .filter(|bond| bond.kind == Link::Covalent)
        .map(|bond| bond.order.max(1))
        .sum();
    let bonded = bonded + seen.hydrogens.max(0) + i32::from(seen.radical);
    let usual = valence(seen);
    if usual.is_some_and(|usual| bonded <= usual) {
        return usual.map_or(0, |usual| usual - bonded);
    }
    raised(seen, bonded).or(usual).map_or(0, |valence| valence - bonded)
}

/// Interpreta las marcas aromáticas de una foto.
pub fn read(m: &Molecule) -> Kekule {
    let count = m.bond_count();
    let mut out = Kekule {
        orders: m.bonds().iter().map(|bond| bond.order).collect(),
        derived: vec![false; count],
        unresolved: vec![false; count],
    };
    let marked = |bond: usize| {
        let seen = m.bond(bond);
        seen.aromatic && seen.order == 1 && seen.kind == Link::Covalent
    };
    if !(0..count).any(marked) {
        return out;
    }
    let in_ring = crate::topology::ring_bonds(m);
    let free: Vec<i32> = (0..m.atom_count())
        .map(|atom| if m.neighbors(atom).iter().any(|n| marked(n.bond)) { room(m, atom) } else { 0 })
        .collect();
    let within = |atoms: &[usize]| -> Vec<Vec<usize>> {
        let place: std::collections::HashMap<usize, usize> =
            atoms.iter().enumerate().map(|(index, atom)| (*atom, index)).collect();
        let near = |atom: &usize| {
            let bonds = m.neighbors(*atom).iter().filter(|n| marked(n.bond) && in_ring[n.bond]);
            bonds.filter_map(|n| place.get(&n.atom).copied()).collect()
        };
        atoms.iter().map(near).collect()
    };
    let mut seen = vec![false; m.atom_count()];
    for start in 0..m.atom_count() {
        if seen[start] || !m.neighbors(start).iter().any(|n| marked(n.bond)) {
            continue;
        }
        // Un sistema: lo que se alcanza por enlaces marcados.
        let mut system = vec![start];
        seen[start] = true;
        let mut head = 0;
        while head < system.len() {
            for n in m.neighbors(system[head]) {
                if marked(n.bond) && !seen[n.atom] {
                    seen[n.atom] = true;
                    system.push(n.atom);
                }
            }
            head += 1;
        }
        let needy: Vec<usize> = system.iter().copied().filter(|atom| free[*atom] > 0).collect();
        if needy.is_empty() {
            continue; // Las valencias ya están completas: no hay nada que repartir.
        }
        // A quien le faltan dos y tiene al lado a otro igual, un triple: el de un arino.
        let short: Vec<usize> = needy.iter().copied().filter(|atom| free[*atom] == 2).collect();
        let triple = matching(&within(&short));
        let mut extra = std::collections::HashMap::new();
        if !short.is_empty() && triple.iter().all(Option::is_some) {
            extra.extend(short.iter().zip(&triple).filter_map(|(a, b)| Some((*a, short[(*b)?]))));
        }
        let shared = |extra: &std::collections::HashMap<usize, usize>| {
            let rest: Vec<usize> = needy.iter().copied().filter(|atom| !extra.contains_key(atom)).collect();
            let mate = matching(&within(&rest));
            let pairs = rest.iter().zip(&mate).filter_map(|(a, b)| Some((*a, rest[(*b)?]))).collect();
            (mate.iter().all(Option::is_some), pairs)
        };
        let (mut solved, mut mates): (bool, std::collections::HashMap<usize, usize>) = shared(&extra);
        if !solved && !extra.is_empty() {
            extra.clear();
            (solved, mates) = shared(&extra);
        }
        for atom in &system {
            for n in m.neighbors(*atom) {
                if !marked(n.bond) {
                    continue;
                }
                if !solved {
                    out.unresolved[n.bond] = true;
                    continue;
                }
                out.derived[n.bond] = true;
                if mates.get(atom) == Some(&n.atom) {
                    out.orders[n.bond] = 2;
                } else if extra.get(atom) == Some(&n.atom) {
                    out.orders[n.bond] = 3;
                }
            }
        }
    }
    out
}

/// Emparejamiento máximo de un grafo cualquiera, por flores (Edmonds). Los
/// anillos impares impiden usar el de grafos bipartitos.
pub(crate) fn matching(links: &[Vec<usize>]) -> Vec<Option<usize>> {
    let mut mate: Vec<Option<usize>> = vec![None; links.len()];
    // Un primer reparto voraz ahorra casi toda la búsqueda.
    for atom in 0..links.len() {
        if mate[atom].is_none() {
            if let Some(other) = links[atom].iter().copied().find(|other| mate[*other].is_none()) {
                mate[atom] = Some(other);
                mate[other] = Some(atom);
            }
        }
    }
    for atom in 0..links.len() {
        if mate[atom].is_none() {
            augment(links, &mut mate, atom, &[]);
        }
    }
    mate
}

/// Busca un camino de aumento desde `root` sin pisar `banned`, y lo aplica.
pub(crate) fn augment(
    links: &[Vec<usize>],
    mate: &mut [Option<usize>],
    root: usize,
    banned: &[usize],
) -> bool {
    let n = links.len();
    let mut parent: Vec<Option<usize>> = vec![None; n];
    let mut base: Vec<usize> = (0..n).collect();
    let mut used = vec![false; n];
    used[root] = true;
    let mut queue = std::collections::VecDeque::from([root]);
    while let Some(v) = queue.pop_front() {
        for &to in &links[v] {
            if banned.contains(&to) || base[v] == base[to] || mate[v] == Some(to) {
                continue;
            }
            if to == root || mate[to].is_some_and(|other| parent[other].is_some()) {
                // Un ciclo impar: se contrae a su base.
                let top = common(&base, &parent, mate, v, to);
                let mut flower = vec![false; n];
                mark(&base, &mut parent, mate, &mut flower, v, top, to);
                mark(&base, &mut parent, mate, &mut flower, to, top, v);
                for i in 0..n {
                    if flower[base[i]] {
                        base[i] = top;
                        if !used[i] {
                            used[i] = true;
                            queue.push_back(i);
                        }
                    }
                }
            } else if parent[to].is_none() {
                parent[to] = Some(v);
                let Some(next) = mate[to] else {
                    let mut at = Some(to);
                    while let Some(end) = at {
                        let before = parent[end].expect("está en el árbol");
                        let after = mate[before];
                        mate[end] = Some(before);
                        mate[before] = Some(end);
                        at = after;
                    }
                    return true;
                };
                used[next] = true;
                queue.push_back(next);
            }
        }
    }
    false
}

fn common(
    base: &[usize],
    parent: &[Option<usize>],
    mate: &[Option<usize>],
    mut a: usize,
    mut b: usize,
) -> usize {
    let mut passed = vec![false; base.len()];
    loop {
        a = base[a];
        passed[a] = true;
        match mate[a] {
            Some(other) => a = parent[other].expect("está en el árbol"),
            None => break,
        }
    }
    loop {
        b = base[b];
        if passed[b] {
            return b;
        }
        b = parent[mate[b].expect("no es la raíz")].expect("está en el árbol");
    }
}

fn mark(
    base: &[usize],
    parent: &mut [Option<usize>],
    mate: &[Option<usize>],
    flower: &mut [bool],
    mut v: usize,
    top: usize,
    mut child: usize,
) {
    while base[v] != top {
        let other = mate[v].expect("está emparejado");
        flower[base[v]] = true;
        flower[base[other]] = true;
        parent[v] = Some(child);
        child = other;
        v = parent[other].expect("está en el árbol");
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::{Bond, Policy};

    /// Un anillo marcado de orden 1, con `(elemento, H, carga)` por átomo.
    fn marked(atoms: &[(&str, i32, i32)], extra: &[(i64, i64)]) -> Molecule {
        let size = atoms.len() as i64;
        let list = atoms
            .iter()
            .enumerate()
            .map(|(i, (e, h, q))| Atom { hydrogens: *h, charge: *q, ..Atom::new(i as i64 + 1, *e) })
            .collect();
        let mut pairs: Vec<(i64, i64)> = (1..=size).map(|i| (i, i % size + 1)).collect();
        pairs.extend(extra);
        let bonds = pairs
            .iter()
            .enumerate()
            .map(|(i, (a, b))| Bond { aromatic: true, ..Bond::new(100 + i as i64, *a, *b, 1) })
            .collect();
        Molecule::new(list, bonds, Policy::Covalent)
    }

    fn doubles(m: &Molecule) -> usize {
        read(m).orders.iter().filter(|order| **order == 2).count()
    }

    #[test]
    fn the_marks_get_a_kekule_reading_and_the_stored_order_stays() {
        let benzene = marked(&[("C", 1, 0); 6], &[]);
        assert_eq!(doubles(&benzene), 3);
        assert!(benzene.bonds().iter().all(|bond| bond.order == 1), "lo almacenado no cambia");
        let pyrrole = marked(&[("N", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0)], &[]);
        assert_eq!(doubles(&pyrrole), 2);
        // Naftaleno: 1-10 en el perímetro y la fusión 1-6.
        let mut atoms = [("C", 1, 0); 10];
        atoms[0].1 = 0;
        atoms[5].1 = 0;
        assert_eq!(doubles(&marked(&atoms, &[(1, 6)])), 5);
        // Tropilio y ciclopentadienuro, con la carga en un átomo.
        let mut tropylium = [("C", 1, 0); 7];
        tropylium[0].2 = 1;
        assert_eq!(doubles(&marked(&tropylium, &[])), 3);
        let mut anion = [("C", 1, 0); 5];
        anion[0].2 = -1;
        assert_eq!(doubles(&marked(&anion, &[])), 2);
    }

    #[test]
    fn a_mark_on_saturated_atoms_adds_nothing_and_an_impossible_one_is_said() {
        let saturated = marked(&[("C", 2, 0); 6], &[]);
        let read_it = read(&saturated);
        assert!(read_it.orders.iter().all(|order| *order == 1));
        assert!(!read_it.unresolved.contains(&true) && !read_it.derived.contains(&true));
        // Un pirrol al que no le han puesto el H: cinco átomos que piden doble.
        let odd = marked(&[("N", 0, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0)], &[]);
        assert!(read(&odd).unresolved.iter().all(|yes| *yes));
    }

    #[test]
    fn a_higher_valence_and_an_aryne_are_read_from_the_mark() {
        // 1λ⁵-Fosfinina con dos H en el P: cinco carbonos no se pueden emparejar entre ellos.
        let mut ring = [("C", 1, 0); 6];
        ring[0] = ("P", 2, 0);
        assert_eq!(doubles(&marked(&ring, &[])), 3);
        ring[0] = ("P", 0, 0);
        assert_eq!(doubles(&marked(&ring, &[])), 3);
        // Bencino: dos carbonos seguidos sin hidrógeno.
        let mut aryne = [("C", 1, 0); 6];
        (aryne[1].1, aryne[2].1) = (0, 0);
        let orders = read(&marked(&aryne, &[])).orders;
        assert_eq!(orders[1], 3);
        assert_eq!(orders.iter().sum::<i32>(), 10);
        // Separados no hacen un triple: se reparten los dobles y la falta se queda a la vista.
        let mut apart = [("C", 1, 0); 6];
        (apart[1].1, apart[4].1) = (0, 0);
        assert!(read(&marked(&apart, &[])).orders.iter().all(|order| *order < 3));
    }

    /// Contra fuerza bruta, en grafos pequeños al azar con semilla fija.
    #[test]
    fn the_matching_is_as_large_as_brute_force_says() {
        fn best(links: &[Vec<usize>], used: &mut Vec<bool>, at: usize) -> usize {
            let Some(first) = (at..links.len()).find(|i| !used[*i]) else { return 0 };
            used[first] = true;
            let mut top = best(links, used, first + 1);
            for &to in &links[first] {
                if !used[to] {
                    used[to] = true;
                    top = top.max(1 + best(links, used, first + 1));
                    used[to] = false;
                }
            }
            used[first] = false;
            top
        }
        let mut dice = crate::testing::Dice::new(7);
        for _ in 0..400 {
            let n = 2 + dice.below(8);
            let mut links = vec![Vec::new(); n];
            for a in 0..n {
                for b in a + 1..n {
                    if dice.below(100) < 35 {
                        links[a].push(b);
                        links[b].push(a);
                    }
                }
            }
            let found = matching(&links);
            for (a, b) in found.iter().enumerate().filter_map(|(a, b)| b.map(|b| (a, b))) {
                assert!(found[b] == Some(a) && links[a].contains(&b));
            }
            let size = found.iter().flatten().count() / 2;
            assert_eq!(size, best(&links, &mut vec![false; n], 0), "{links:?}");
        }
    }
}
