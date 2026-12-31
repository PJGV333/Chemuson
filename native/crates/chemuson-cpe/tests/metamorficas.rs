//! La misma molécula guardada de otra manera tiene que dar la misma química.
//!
//! Cada caso se somete a cien transformaciones con semilla fija —identificadores,
//! orden de átomos y de enlaces, extremos, forma de Kekulé, marcas aromáticas,
//! hidrógenos dibujados—, y todo lo que contesta el motor se compara **después de
//! volver a los átomos de partida**.
mod common;

use chemuson_cpe::numbering::{self, What};
use chemuson_cpe::priorities::{principal_chain, principal_group, principal_structure, Choice, Status};
use chemuson_cpe::symmetry::{classes, equivalent_bonds, orbits, Classes};
use chemuson_cpe::testing::{marked, other_kekule, shuffled, with_drawn_hydrogens, Dice, Shuffled};
use chemuson_cpe::{chemistry, cip, groups, stereo, Molecule};
use common::smiles;

#[rustfmt::skip]
const CASES: [&str; 48] = [
    // Grupos, con los pares que dependían del orden.
    "CC(=O)O", "CCO", "CO", "O=C(O)C1=CC=CC=C1", "OC1=CC=CC=C1", "CCN", "CNC", "CC(=O)NC", "CC(=O)OC",
    "CC(O)C", "CC(C)(C)O", "COC(=O)N", "NC(=O)N", "NC(=S)N", "COC(=O)OC", "CC(=O)OC(=O)C", "CC(=O)NC(=O)C",
    "CC(=O)SC", "COCOC", "COCO", "CC(=O)Cl", "COC(=O)Cl", "CC(=O)NC(=O)OC", "CC(=O)NC(=O)N", "O=C1CCC(=O)N1",
    "CS(=O)(=O)C", "CS(=O)(=O)N", "C[N+](=O)[O-]", "CC(=O)[O-]", "OC(=O)CC(O)(CC(=O)O)C(=O)O",
    // Anillos aromáticos y casi.
    "CC1=CC(O)=CC=C1", "CC1=CNC=N1", "C1=CC=C2C=CC=CC2=C1", "O=C1C=CC(=O)C=C1", "N1C=CC2=CC=CC=C12",
    // Cadenas, numeración y simetría.
    "CC(C)(C)CC(C)C", "BrCCCCCCl", "N1CCCCC1", "O1CCNC1", "N#CCCC(=O)O", "CC(CC)(CC)CC", "C1CC12CC2", "CCC(CC)CC",
    // Centros.
    "CC(N)C(=O)O", "C(F)(Cl)Br", "CC=CC(O)C=CC", "OC1C(O)C(O)C(CO)OC1O", "[2H]C(C)O",
];

/// Un átomo, dicho de forma que no dependa de cómo se guardó: su clase en la foto de
/// partida. Los hidrógenos dibujados no estaban.
fn name(home: &Classes, s: &Shuffled, atom: usize) -> i64 {
    s.from[atom].map_or(-1, |old| home.of_atom[old] as i64)
}

fn either_way(mut path: Vec<i64>) -> Vec<i64> {
    let back: Vec<i64> = path.iter().rev().copied().collect();
    if back < path {
        path = back;
    }
    path
}

/// Todo lo que el motor dice de la molécula, en nombres de la foto de partida.
fn told(home: &Classes, s: &Shuffled) -> Vec<String> {
    let m = &s.m;
    let mut out = Vec::new();
    let mut found: Vec<String> =
        groups::find(m).iter().map(|g| format!("{} {:?}", g.kind.key(), s.back(&g.atoms))).collect();
    found.sort();
    out.push(format!("grupos {found:?}"));

    let parts = chemistry::aromatic_parts(m, m.rings());
    out.push(format!("aromáticos {:?}", s.back(&parts.atoms.iter().copied().collect::<Vec<_>>())));
    let count = chemistry::unsaturation(m);
    // Sin las notas, que citan los identificadores.
    out.push(format!("insaturación {:?} {} {}", count.from_formula, count.from_graph, count.agree));

    // Simetría: qué átomos van juntos, y cuántas clases de enlace pesado hay.
    let together = |of: &[usize]| {
        let mut sets = std::collections::BTreeMap::<usize, Vec<usize>>::new();
        for (atom, class) in of.iter().enumerate() {
            sets.entry(*class).or_default().extend(s.from[atom]);
        }
        let mut sets: Vec<Vec<usize>> = sets.into_values().filter(|set| !set.is_empty()).collect();
        sets.iter_mut().for_each(|set| set.sort_unstable());
        sets.sort();
        sets
    };
    out.push(format!("clases {:?}", together(&classes(m).of_atom)));
    let proven = orbits(m);
    out.push(format!("órbitas {:?} {}", together(&proven.of_atom), proven.complete()));
    let bonds = equivalent_bonds(m, &classes(m));
    let heavy: std::collections::BTreeSet<usize> = (0..m.bond_count())
        .filter(|bond| [m.ends(*bond).0, m.ends(*bond).1].iter().all(|atom| s.from[*atom].is_some()))
        .map(|bond| bonds[bond])
        .collect();
    out.push(format!("clases de enlace {}", heavy.len()));

    // Sitios, y el orden CIP de sus sustituyentes.
    let mut sites: Vec<String> = stereo::sites(m)
        .iter()
        .map(|site| match site.bond {
            Some(bond) => format!("{:?} {:?}", site.kind, s.back(&[m.ends(bond).0, m.ends(bond).1])),
            None => {
                let order = match cip::rank(m, site.atom) {
                    cip::Order::Ranked(list) => {
                        list.iter().map(|branch| branch.atom.map_or(-1, |atom| name(home, s, atom))).collect()
                    }
                    cip::Order::Undecided(_) => vec![-2],
                };
                format!("{:?} {:?} {order:?}", site.kind, s.back(&[site.atom]))
            }
        })
        .collect();
    sites.sort();
    out.push(format!("sitios {sites:?}"));

    // Progenitor y numeración.
    let principal = principal_group(m);
    out.push(format!("principal {:?} {:?}", principal.class, s.back(&principal.sites)));
    let mut choice = |what: &str, choice: Option<Choice>| {
        let Some(choice) = choice else { return out.push(format!("{what}: no contesta")) };
        let Some(winner) = choice.winner else {
            return out.push(format!("{what}: {:?} entre {}", choice.status, choice.tied.len()));
        };
        let names: Vec<i64> = winner.atoms.iter().map(|atom| name(home, s, *atom)).collect();
        let what_is = What { m, principal: &principal.sites, members: &principal.members };
        let (names, numbered) = if winner.ring {
            let mut names = names;
            names.sort_unstable();
            (names, numbering::ring(&what_is, &winner.atoms))
        } else {
            (either_way(names), Some(numbering::chain(&what_is, &winner.atoms)))
        };
        let numbered = numbered.map(|n| {
            let atoms: Vec<i64> = n.atoms.iter().map(|atom| name(home, s, *atom)).collect();
            assert_eq!(atoms.is_empty(), n.status == Status::Undecided);
            (atoms, n.status, n.tied)
        });
        out.push(format!("{what}: {:?} {names:?} {numbered:?}", choice.status));
    };
    choice("cadena", principal_chain(m));
    choice("estructura", Some(principal_structure(m)));
    out
}

/// Encadena dos transformaciones.
fn then(first: Shuffled, second: Shuffled) -> Shuffled {
    let from = second.from.iter().map(|at| at.and_then(|at| first.from[at])).collect();
    Shuffled { m: second.m, from }
}

fn same_atoms(m: Molecule) -> Shuffled {
    let from = (0..m.atom_count()).map(Some).collect();
    Shuffled { m, from }
}

#[test]
fn a_hundred_ways_of_storing_a_molecule_say_the_same_about_it() {
    for (index, text) in CASES.into_iter().enumerate() {
        let m = smiles(text);
        let home = classes(&m);
        let want = told(&home, &same_atoms(m.clone()));
        let mut dice = Dice::new(1_000 + index as u64);
        for round in 0..100 {
            let mut one = same_atoms(other_kekule(&m, &mut dice));
            if round % 3 == 1 {
                one = same_atoms(marked(&one.m));
            }
            if round % 2 == 1 {
                let all = round % 4 == 1;
                let drawn = with_drawn_hydrogens(&one.m, || all || dice.below(2) == 0);
                one = then(one, drawn);
            }
            let mixed = shuffled(&one.m, &mut dice);
            let one = then(one, mixed);
            for (got, want) in told(&home, &one).iter().zip(&want) {
                assert_eq!(got, want, "{text}, vuelta {round}");
            }
        }
    }
}

/// Que la comparación de arriba no esté ciega: cambios que **sí** son química se notan.
#[test]
fn a_real_change_is_noticed() {
    let of = |text: &str| told(&classes(&smiles(text)), &same_atoms(smiles(text)));
    for (one, other) in [
        ("CC(=O)O", "CC(=O)N"),
        ("CC(C)(C)CC(C)C", "CC(C)C(C)C(C)C"),
        ("C(F)(Cl)Br", "C(F)(Cl)Cl"),
        ("[2H]C(C)O", "[2H]C([2H])(C)O"),
        ("C1=CC=CC=C1", "C1=CC=CCC1"),
    ] {
        assert_ne!(of(one), of(other), "{one} y {other}");
    }
}
