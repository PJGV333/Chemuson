//! Los espiranos (P-24): anillos unidos por un solo átomo.
//!
//! Si todos son monociclos, el descriptor de von Baeyer los cuenta juntos: «espiro[4.5]decano»,
//! «dispiro[3.2.3^{7}.2^{4}]dodecano». Si alguno es policíclico, cada sistema lleva su nombre y sus
//! números, y van en fila: «dispiro[fluoreno-9,1'-ciclohexano-4',1''-indeno]».

use chemuson_cpe::Molecule;

use super::bridged;
use super::skeleton::{lowest, ring_frames, von_baeyer, Fixed, Frame, Hydride, Stop, Web, REPLACEMENT};
use super::words::{alphabetical, times, Label};

/// Cuántas maneras de combinar las numeraciones de los sistemas se miran.
const WAYS: usize = 20_000;

pub fn frames(m: &Molecule, web: &Web) -> Vec<Frame> {
    let Some(tree) = split(web) else { return Vec::new() };
    if tree.centers.is_empty() {
        return Vec::new();
    }
    let round = |part: &Vec<usize>| {
        part.iter().all(|a| web.near[*a].iter().filter(|b| part.contains(b)).count() == 2)
    };
    if tree.parts.iter().all(round) {
        return counted(web, &tree);
    }
    in_a_row(m, web, &tree)
}

/// Los sistemas que quedan al partir por los átomos que unen, cada uno con los suyos.
struct Tree {
    parts: Vec<Vec<usize>>,
    centers: Vec<usize>,
}

fn split(web: &Web) -> Option<Tree> {
    let size = web.len();
    // A qué trozo llega cada vecino de un átomo si se quita el átomo.
    let sides = |center: usize| -> Vec<usize> {
        let mut side = vec![0; size];
        let mut count = 0;
        for first in &web.near[center] {
            if side[*first] != 0 {
                continue;
            }
            count += 1;
            let mut open = vec![*first];
            while let Some(at) = open.pop() {
                if at != center && side[at] == 0 {
                    side[at] = count;
                    open.extend(&web.near[at]);
                }
            }
        }
        side
    };
    let mut centers = Vec::new();
    let mut cut: Vec<(usize, Vec<usize>)> = Vec::new();
    for center in (0..size).filter(|a| web.near[*a].len() == 4) {
        let side = sides(center);
        if web.near[center].iter().any(|a| side[*a] > 1) {
            centers.push(center);
            cut.push((center, side));
        }
    }
    // Dos átomos son del mismo sistema si ningún corte los separa.
    let apart = |a: usize, b: usize| {
        cut.iter().any(|(center, side)| a != *center && b != *center && side[a] != side[b])
    };
    let mut parts: Vec<Vec<usize>> = Vec::new();
    for atom in 0..size {
        for near in web.near[atom].iter().filter(|near| **near > atom) {
            if parts.iter().any(|part| part.contains(&atom) && part.contains(near)) {
                continue;
            }
            let part = (0..size).filter(|a| !apart(*a, atom) && !apart(*a, *near));
            parts.push(part.collect());
        }
    }
    // Cada centro está en dos sistemas, y cada enlace en uno.
    let good = centers.iter().all(|c| parts.iter().filter(|part| part.contains(c)).count() == 2);
    (good && parts.len() == centers.len() + 1).then_some(Tree { parts, centers })
}

/// Una vuelta: los átomos en orden, los tramos con el átomo al que vuelven, y los que unen.
#[derive(Clone, Default)]
struct Walk {
    order: Vec<usize>,
    counts: Vec<(usize, Option<usize>)>,
}

/// Sólo monociclos (P-24.2): se empieza por un anillo de las puntas y se vuelve a él.
fn counted(web: &Web, tree: &Tree) -> Vec<Frame> {
    let inside = |ring: &[usize]| ring.iter().filter(|a| tree.centers.contains(a)).count();
    let ends: Vec<usize> = (0..tree.parts.len()).filter(|at| inside(&tree.parts[*at]) == 1).collect();
    let small = ends.iter().map(|at| tree.parts[*at].len()).min().unwrap_or(0);
    let mut ways = Vec::new();
    for start in ends.into_iter().filter(|at| tree.parts[*at].len() == small) {
        let ring = &tree.parts[start];
        let Some(center) = ring.iter().copied().find(|a| tree.centers.contains(a)) else { continue };
        for first in web.near[center].iter().filter(|a| ring.contains(a)) {
            let mut order = arc(web, ring, center, *first);
            let counts = vec![(order.len(), None)];
            order.push(center);
            for walk in follow(web, tree, start, center, Walk { order, counts }) {
                let place = |atom: &usize| walk.order.iter().position(|one| one == atom).unwrap_or(0) + 1;
                let mut centers: Vec<usize> = tree.centers.iter().map(place).collect();
                centers.sort_unstable();
                let counts: Vec<usize> = walk.counts.iter().map(|one| one.0).collect();
                ways.push(((centers, counts, web.hetero(&walk.order)), walk));
                if ways.len() > WAYS {
                    return Vec::new();
                }
            }
        }
    }
    let word = match tree.centers.len() {
        1 => String::new(),
        count => times(count),
    };
    let named = |walk: &Walk| {
        // El número pequeño es el del átomo que une al que se vuelve; con uno solo no hace falta.
        let counts: Vec<String> = walk
            .counts
            .iter()
            .map(|(count, back)| match back {
                Some(at) if tree.centers.len() > 1 => format!("{count}^{{{at}}}"),
                _ => count.to_string(),
            })
            .collect();
        let before = format!("{}{word}spiro[{}]", web.replaced(&walk.order), counts.join("."));
        web.frame(&walk.order, Hydride::Endings { before, length: walk.order.len() })
    };
    lowest(ways).iter().map(named).collect()
}

/// Los átomos de un anillo desde `first`, hasta llegar a otro de los que unen sin contarlo.
fn arc(web: &Web, ring: &[usize], center: usize, first: usize) -> Vec<usize> {
    let mut path = vec![first];
    let mut before = center;
    loop {
        let last = path[path.len() - 1];
        let Some(next) = web.near[last].iter().find(|a| ring.contains(a) && **a != before).copied() else {
            return path;
        };
        if next == center {
            return path;
        }
        before = last;
        path.push(next);
    }
}

/// Desde un átomo que une, el otro anillo entero —metiéndose en los que cuelguen de él— y vuelta.
fn follow(web: &Web, tree: &Tree, from: usize, center: usize, walk: Walk) -> Vec<Walk> {
    let Some(next) = (0..tree.parts.len()).find(|at| *at != from && tree.parts[*at].contains(&center)) else {
        return Vec::new();
    };
    let ring = &tree.parts[next];
    let mut out = Vec::new();
    for first in web.near[center].iter().filter(|a| ring.contains(a)) {
        let path = arc(web, ring, center, *first);
        let mut open = vec![(walk.clone(), 0)];
        for atom in &path {
            let mut after = Vec::new();
            for (mut one, run) in open {
                one.order.push(*atom);
                if !tree.centers.contains(atom) {
                    after.push((one, run + 1));
                    continue;
                }
                one.counts.push((run, None));
                after.extend(follow(web, tree, next, *atom, one).into_iter().map(|one| (one, 0)));
                if after.len() > WAYS {
                    return Vec::new();
                }
            }
            open = after;
        }
        for (mut one, run) in open {
            let at = one.order.iter().position(|atom| *atom == center).map(|at| at + 1);
            one.counts.push((run, at));
            out.push(one);
        }
    }
    out
}

/// Con algún policíclico, cada uno con su nombre, de una punta a la otra.
fn in_a_row(m: &Molecule, web: &Web, tree: &Tree) -> Vec<Frame> {
    let inside = |part: &[usize]| -> Vec<usize> {
        part.iter().copied().filter(|a| tree.centers.contains(a)).collect()
    };
    if tree.parts.iter().any(|part| inside(part).len() > 2) {
        return Vec::new();
    }
    let ends: Vec<usize> = (0..tree.parts.len()).filter(|at| inside(&tree.parts[*at]).len() == 1).collect();
    // En una punta sólo cuentan las numeraciones que dan al átomo que une el número más bajo.
    let low = |part: &Vec<usize>| -> Vec<Frame> {
        let atoms: Vec<usize> = part.iter().map(|at| web.atoms[*at]).collect();
        let found = numbered(m, &atoms, web.stop, ring_frames(m, &atoms, web.stop).unwrap_or_default());
        let [center] = inside(part)[..] else { return found };
        let place = |one: &Frame| one.label(web.atoms[center]).cloned();
        let best: Vec<(Hydride, Option<Label>)> =
            found.iter().map(|one| (one.hydride.clone(), place(one))).collect();
        let least =
            |one: &Frame| best.iter().all(|(hydride, at)| *hydride != one.hydride || place(one) <= *at);
        found.into_iter().filter(least).collect()
    };
    let named: Vec<Vec<Frame>> = tree.parts.iter().map(low).collect();
    let mut ways: Vec<(Vec<String>, Place, Frame)> = Vec::new();
    for start in ends {
        // El camino de esa punta a la otra.
        let (mut row, mut links) = (vec![start], Vec::new());
        while let Some(center) =
            inside(&tree.parts[row[row.len() - 1]]).into_iter().find(|center| !links.contains(center))
        {
            links.push(center);
            let next =
                (0..tree.parts.len()).find(|at| !row.contains(at) && tree.parts[*at].contains(&center));
            let Some(next) = next else { return Vec::new() };
            row.push(next);
        }
        let mut all: Vec<Vec<&Frame>> = vec![Vec::new()];
        for part in &row {
            all = all
                .iter()
                .flat_map(|before| named[*part].iter().map(move |one| [&before[..], &[one]].concat()))
                .collect();
            if all.len() > WAYS {
                return Vec::new();
            }
        }
        let centers: Vec<usize> = links.iter().map(|at| web.atoms[*at]).collect();
        for parts in all {
            // Manda el orden alfabético de las puntas; lo de en medio viene dado.
            let ends = [parts[0], parts[parts.len() - 1]];
            let words = ends.iter().map(|one| format!("{:?}", one.hydride)).collect();
            let label =
                |part: usize, atom: usize| parts[part].label(atom).cloned().unwrap_or_default().prime(part);
            let cited: Vec<Label> = centers
                .iter()
                .enumerate()
                .flat_map(|(at, atom)| [label(at, *atom), label(at + 1, *atom)])
                .collect();
            let mut set = cited.clone();
            set.sort();
            // El átomo que une se numera en el primero de sus dos sistemas.
            let mut atoms: Vec<(usize, Label)> = Vec::new();
            for (primes, part) in parts.iter().enumerate() {
                let own = part.atoms.iter().filter(|(a, _)| primes == 0 || !parts[primes - 1].has(*a));
                atoms.extend(own.map(|(a, label)| (*a, label.clone().prime(primes))));
            }
            // Los heteroátomos por reemplazo van después de los átomos que unen (P-24.5.2).
            let mut hetero: Vec<(usize, Label)> = Vec::new();
            for (primes, part) in parts.iter().enumerate() {
                if matches!(part.hydride, Hydride::Endings { .. }) {
                    let own = part.atoms.iter().filter(|(a, _)| m.atom(*a).z != 6);
                    let rank = |a: usize| REPLACEMENT.iter().position(|(z, _)| *z == m.atom(a).z);
                    hetero.extend(
                        own.map(|(a, label)| (rank(*a).unwrap_or(usize::MAX), label.clone().prime(primes))),
                    );
                }
            }
            hetero.sort();
            let mut all: Vec<Label> = hetero.iter().map(|one| one.1.clone()).collect();
            all.sort();
            let frame = Frame {
                atoms,
                hydride: Hydride::Spiro {
                    parts: parts.iter().map(|one| (*one).clone()).collect(),
                    atoms: centers.clone(),
                },
                ring: true,
                uniform: false,
                alternative: parts.iter().any(|one| one.alternative),
                fixed: Fixed::default(),
            };
            ways.push((words, (set, cited, all, hetero), frame));
        }
    }
    // Entre las que tienen los mismos nombres en el mismo orden, las de localizadores más bajos.
    let best = |words: &Vec<String>| ways.iter().filter(|one| one.0 == *words).map(|one| one.1.clone()).min();
    ways.iter().filter(|one| best(&one.0).as_ref() == Some(&one.1)).map(|one| one.2.clone()).collect()
}

type Place = (Vec<Label>, Vec<Label>, Vec<Label>, Vec<(usize, Label)>);

/// Un sistema suelto. Si su nombre es de reemplazo, se numera como el hidrocarburo: aquí los números
/// bajos son para el átomo que une, y los heteroátomos esperan.
pub fn numbered(m: &Molecule, atoms: &[usize], stop: Stop, found: Vec<Frame>) -> Vec<Frame> {
    let replaced = |one: &Frame| {
        matches!(one.hydride, Hydride::Endings { .. }) && one.atoms.iter().any(|(a, _)| m.atom(*a).z != 6)
    };
    if !found.iter().any(replaced) {
        return found;
    }
    let mut bare = Web::new(m, atoms, stop);
    bare.z = vec![6; atoms.len()];
    if bare.edges == bare.len() {
        return super::skeleton::monocycle(&bare);
    }
    let order = |a: usize, b: usize| m.bond_between(atoms[a], atoms[b]).map_or(0, |bond| m.order(bond));
    let found = bridged::frames(&bare, &bridged::Bonds { order: &order, rings: &[] });
    if found.is_empty() {
        von_baeyer(&bare).unwrap_or_default()
    } else {
        found
    }
}

/// Por qué orden se citan (P-24.5.3): las letras, los números de sus heteroátomos juntos, y como van.
pub fn cited(name: &str) -> (String, Vec<usize>, Vec<usize>) {
    let numbers = |text: &str| -> Vec<usize> {
        text.split(|c: char| !c.is_ascii_digit()).filter_map(|one| one.parse().ok()).collect()
    };
    let lead = name.split('-').next().unwrap_or_default();
    let lead = if lead.chars().all(|c| c.is_ascii_digit() || c == ',') { numbers(lead) } else { Vec::new() };
    let mut sorted = lead.clone();
    sorted.sort_unstable();
    (alphabetical(name), sorted, numbers(name))
}
