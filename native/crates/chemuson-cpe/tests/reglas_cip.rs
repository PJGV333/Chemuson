//! Las reglas CIP sobre un corpus permanente: `corpus/cip.tsv`, con moléculas elegidas por
//! familia y las etiquetas del CIPLabeler de RDKit, calculadas al hacer el fichero. El motor
//! no ve RDKit: lee el SMILES con el lector de las pruebas.
mod common;

use std::collections::BTreeSet;

use chemuson_cpe::cip::{self, Outcome, Rule};
use chemuson_cpe::stereo::{assign, Assignment, Centre, Layout, Ligand, Planar, Status};
use chemuson_cpe::{Atom, Bond, Molecule, Policy};

const CORPUS: &str = include_str!("corpus/cip.tsv");

/// Donde el motor no sigue a la referencia, y por qué. RDKit toma una unidad sin declarar por
/// no estereogénica y con eso decide otras; aquí no declarar no es negar, y la letra se calla.
const APART: [(&str, &str); 1] = [("un brazo sin declarar", "4S")];

fn cases() -> impl Iterator<Item = Vec<&'static str>> {
    CORPUS.lines().filter(|line| !line.starts_with('#')).map(|line| line.split('\t').collect())
}

fn short(letter: &str) -> &str {
    match letter {
        "seqCis" => "z",
        "seqTrans" => "e",
        letter => letter,
    }
}

/// `3R` en un centro, `2=3Z` en un doble enlace, desde uno. `name` traduce los átomos.
fn labels(
    m: &Molecule,
    layout: &Layout,
    found: &[Assignment],
    name: impl Fn(usize) -> usize,
) -> BTreeSet<String> {
    let chains = &layout.chains;
    let one = |site: &Assignment| {
        let letter = short(site.letter()?);
        if let Some(chain) = site.site.chain {
            let atoms = &chains[chain].atoms;
            let (a, b) = (name(atoms[0]) + 1, name(atoms[atoms.len() - 1]) + 1);
            return Some(format!("{}={}{letter}", a.min(b), a.max(b)));
        }
        Some(match site.site.bond {
            None => format!("{}{letter}", name(site.site.atom) + 1),
            Some(bond) => {
                let (a, b) = m.ends(bond);
                let (a, b) = (name(a) + 1, name(b) + 1);
                format!("{}={}{letter}", a.min(b), a.max(b))
            }
        })
    };
    found.iter().filter_map(one).collect()
}

fn told(m: &Molecule, layout: &Layout) -> BTreeSet<String> {
    labels(m, layout, &assign(m, layout, 0), |atom| atom)
}

fn wanted(cell: &str) -> BTreeSet<String> {
    cell.split_whitespace().filter(|label| *label != "-").map(str::to_owned).collect()
}

/// Un barajado que se repite siempre igual.
fn shuffled(n: usize, seed: &mut u64) -> Vec<usize> {
    let mut out: Vec<usize> = (0..n).collect();
    for at in (1..n).rev() {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        out.swap(at, (*seed >> 33) as usize % (at + 1));
    }
    out
}

/// La misma molécula con otros identificadores, otro orden de átomos y de enlaces y los
/// extremos cambiados. `new[atom]` es dónde va a parar cada uno.
fn permuted(m: &Molecule, layout: &Layout, seed: &mut u64) -> (Molecule, Layout, Vec<usize>) {
    let new = shuffled(m.atom_count(), seed);
    let bonds = shuffled(m.bond_count(), seed);
    let id = |atom: usize| 1000 - 3 * new[atom] as i64;
    let mut atoms: Vec<(usize, Atom)> = m
        .atoms()
        .iter()
        .enumerate()
        .map(|(atom, seen)| (new[atom], Atom { id: id(atom) as _, ..seen.clone() }))
        .collect();
    atoms.sort_by_key(|(place, _)| *place);
    let mut list: Vec<(usize, Bond)> = m
        .bonds()
        .iter()
        .enumerate()
        .map(|(bond, seen)| {
            let (a, b) = m.ends(bond);
            (bonds[bond], Bond { id: bonds[bond] as _, a: id(b) as _, b: id(a) as _, ..seen.clone() })
        })
        .collect();
    list.sort_by_key(|(place, _)| *place);
    let other = Molecule::new(
        atoms.into_iter().map(|(_, atom)| atom).collect(),
        list.into_iter().map(|(_, bond)| bond).collect(),
        Policy::Covalent,
    );
    let ligand = |ligand: Ligand| match ligand {
        Ligand::Atom(atom) => Ligand::Atom(new[atom]),
        other => other,
    };
    let mut moved = Layout::silent(&other);
    for (atom, centre) in layout.centres.iter().enumerate() {
        // Otro orden de los ligandos, con un número par de cambios.
        moved.centres[new[atom]] = centre.map(|centre| {
            let [a, b, c, d] = centre.ligands.map(ligand);
            Centre { ligands: [d, c, b, a], ..centre }
        });
    }
    for (bond, planar) in layout.bonds.iter().enumerate() {
        let (a, b) = m.ends(bond);
        let there = other.bond_between(new[a], new[b]).expect("el mismo enlace");
        let turned = other.ends(there).0 != new[a];
        moved.bonds[there] = planar.map(|planar| {
            let [x, y] = planar.ligands.map(ligand);
            Planar { ligands: if turned { [y, x] } else { [x, y] }, ..planar }
        });
    }
    for chain in &mut moved.chains {
        let old = layout
            .chains
            .iter()
            .find(|old| {
                [old.atoms[0], old.atoms[old.atoms.len() - 1]].map(|a| new[a]).contains(&chain.atoms[0])
            })
            .expect("la misma cadena");
        let turned = new[old.atoms[0]] != chain.atoms[0];
        chain.seen = old.seen.map(|seen| {
            let [x, y] = seen.ligands.map(ligand);
            Planar { ligands: if turned { [y, x] } else { [x, y] }, ..seen }
        });
    }
    (other, moved, new)
}

#[test]
fn every_case_carries_exactly_its_labels() {
    let mut off = Vec::new();
    let mut count = 0;
    for case in cases() {
        let (m, layout) = common::isomeric(case[1]);
        let (got, mut want) = (told(&m, &layout), wanted(case[2]));
        for (name, label) in APART {
            assert!(name != case[3] || want.remove(label), "la divergencia ya no existe");
        }
        count += want.len();
        if got != want {
            off.push(format!("{} ({}): {got:?} y era {want:?}", case[3], case[1]));
        }
    }
    assert!(off.is_empty(), "{off:#?}");
    assert!(count > 150, "el corpus se ha quedado en {count} etiquetas");
}

#[test]
fn the_names_and_the_order_of_the_atoms_do_not_matter() {
    let mut seed = 20261230;
    for case in cases() {
        let (m, layout) = common::isomeric(case[1]);
        let want = told(&m, &layout);
        for _ in 0..8 {
            let (other, moved, new) = permuted(&m, &layout, &mut seed);
            let mut old = vec![0; new.len()];
            new.iter().enumerate().for_each(|(atom, place)| old[*place] = atom);
            let got = labels(&other, &moved, &assign(&other, &moved, 0), |atom| old[atom]);
            assert_eq!(got, want, "{} ({})", case[3], case[1]);
        }
    }
}

/// La imagen especular cambia R por S y seqCis por seqTrans, y nada más.
#[test]
fn the_mirror_image_swaps_the_capitals_and_leaves_the_rest() {
    for case in cases() {
        let (m, layout) = common::isomeric(case[1]);
        let turn = |label: String| -> String {
            label
                .chars()
                .map(|c| match c {
                    'R' => 'S',
                    'S' => 'R',
                    'z' => 'e',
                    'e' => 'z',
                    c => c,
                })
                .collect()
        };
        let want: BTreeSet<String> = told(&m, &layout).into_iter().map(turn).collect();
        assert_eq!(told(&m, &layout.mirrored()), want, "{} ({})", case[3], case[1]);
    }
}

#[test]
fn asking_for_the_trace_changes_nothing() {
    for case in cases() {
        let (m, layout) = common::isomeric(case[1]);
        let (plain, traced) = (assign(&m, &layout, 0), assign(&m, &layout, 1000));
        for (one, two) in plain.iter().zip(&traced) {
            assert_eq!((one.status, one.letter(), one.why), (two.status, two.letter(), two.why));
            for (one, two) in one.judged.iter().zip(&two.judged) {
                assert_eq!((&one.order, &one.reasons, one.work), (&two.order, &two.reasons, two.work));
                assert!(one.marks.is_empty());
            }
        }
    }
}

/// Las reglas que se usan en el corpus son todas: si una deja de usarse, el corpus ya no la
/// prueba.
#[test]
fn the_corpus_uses_every_rule() {
    let mut used = BTreeSet::new();
    for case in cases() {
        let (m, layout) = common::isomeric(case[1]);
        for site in assign(&m, &layout, 0) {
            for judged in &site.judged {
                used.extend(judged.reasons.iter().filter_map(|reason| reason.rule).map(Rule::name));
            }
        }
    }
    for rule in ["1a", "1b", "2", "3", "4a", "4b", "4c", "5", "P-93.5.3.2"] {
        assert!(used.contains(rule), "nadie usa la regla {rule}: {used:?}");
    }
}

fn letter(text: &str, atom: usize) -> (Option<&'static str>, Option<&'static str>, Status) {
    let (m, layout) = common::isomeric(text);
    let found = assign(&m, &layout, 10);
    let site =
        found.iter().find(|one| one.site.atom + 1 == atom && one.site.bond.is_none()).expect("un sitio");
    let rule = site.judged[0]
        .reasons
        .iter()
        .filter_map(|r| r.rule)
        .max_by_key(|rule| rule.name().len() * 10 + usize::from(rule.name() > "2"));
    (site.letter(), rule.map(Rule::name), site.status)
}

/// Regla 3: cambiar la geometría de una rama deja el centro sin serlo; cambiar la de las dos
/// lo invierte.
#[test]
fn rule_three_follows_both_double_bonds() {
    assert_eq!(letter(r"O[C@H](C/C=C\C)C/C=C/C", 2).0, Some("S"));
    assert_eq!(letter(r"O[C@H](C/C=C/C)C/C=C\C", 2).0, Some("R"), "las dos cambiadas");
    for same in [r"O[C@H](C/C=C/C)C/C=C/C", r"O[C@H](C/C=C\C)C/C=C\C"] {
        assert_eq!((letter(same, 2).0, letter(same, 2).2), (None, Status::NotStereogenic), "{same}");
    }
}

/// Lo que no está declarado no es «no estereogénico», y se dice de quién depende.
#[test]
fn an_undeclared_branch_is_not_a_plain_one() {
    let (m, layout) = common::isomeric("CC(O)[C@H](Cl)[C@H](C)O");
    let found = assign(&m, &layout, 0);
    let middle = found.iter().find(|one| one.site.atom == 3).expect("el centro de en medio");
    assert_eq!((middle.status, middle.depends_on), (Status::Undetermined, Some(1)));
    let told: Vec<String> = middle.judged[0].reasons.iter().map(|reason| reason.told()).collect();
    assert!(told[1].contains("configuración de otra unidad"), "{told:?}");
    let (m, layout) = common::isomeric(r"O[C@H](CC=CC)C/C=C/C");
    let found = assign(&m, &layout, 0);
    let middle = found.iter().find(|one| one.site.atom == 1).expect("el alcohol");
    assert_eq!(middle.status, Status::Undetermined);
}

/// 4a: una rama con un centro quiral va delante de otra igual cuyo centro no lo es. Aquí
/// los dos brazos son CH(CHCl-CH₃)₂ con sus dos centros del mismo sentido o del contrario.
#[test]
fn rule_four_a_puts_the_chiral_unit_first() {
    let mut seen = BTreeSet::new();
    for turns in 0..32_u32 {
        let at = |bit: u32| if turns >> bit & 1 == 1 { "@" } else { "@@" };
        // Dos brazos CH(CHCl-CH3)2: con hijos iguales no es centro; con R y S, es r o s.
        let text = format!(
            "O[C@H]([C{}H]([C{}H](C)Cl)[C@H](C)Cl)[C{}H]([C{}H](C)Cl)[C{}H](C)Cl",
            at(0),
            at(1),
            at(2),
            at(3),
            at(4)
        );
        let (m, layout) = common::isomeric(&text);
        for site in assign(&m, &layout, 0).iter().filter(|site| site.site.atom == 1) {
            seen.extend(site.judged[0].reasons.iter().filter_map(|r| r.rule).map(Rule::name));
            assert_ne!(site.status, Status::Undetermined, "{text}");
        }
    }
    assert!(seen.contains("4a"), "{seen:?}");
}

/// Quien agota su presupuesto en las reglas 1 y 2 no pasa a las siguientes.
#[test]
fn a_cut_tree_never_reaches_the_later_rules() {
    // Dos brazos iguales, ramificados hasta no caber.
    fn arm(depth: usize) -> String {
        if depth == 0 {
            "C".into()
        } else {
            format!("C({0}){0}", arm(depth - 1))
        }
    }
    let text = format!("O[C@H](C{0}[C@H](F)Cl)C{0}[C@@H](F)Cl", format!("C({})C", arm(13)));
    let (m, layout) = common::isomeric(&text);
    let judged = cip::judge(&m, &layout, 1, None, 0);
    assert!(matches!(judged.outcome, Outcome::Undecided { depends_on: None, .. }), "{:?}", judged.outcome);
    assert_eq!(judged.work, 0, "ni se empezó");
}

/// Un cubano: tres brazos iguales que sólo se distinguen por su imagen especular. La norma no
/// llega, y se dice en vez de inventar.
#[test]
fn where_the_norm_stops_the_engine_stops() {
    let (m, layout) = common::isomeric("[C@@H]12[C@H]3[C@H]4[C@@H]1[C@@H]5[C@H]4[C@H]3[C@H]25");
    assert!(assign(&m, &layout, 0).iter().all(|site| site.letter().is_none()));
}

/// Un anillo de `k` carbonos con su OH, cada uno con una configuración: todos dependen de todos.
fn cyclitol(k: usize) -> String {
    let hand = |i: usize| if (i * i / 3 + i) % 3 == 1 { "@" } else { "@@" };
    let middle: String = (1..k - 1).map(|i| format!("[C{}H](O)", hand(i))).collect();
    format!("[C@H]1(O){middle}[C@@H]1O")
}

/// Poner al lado moléculas fáciles no le quita letras a una difícil, ni cambia las que tenía.
#[test]
fn an_unrelated_molecule_takes_nothing_away() {
    let ring = cyclitol(90);
    let of = |text: &str| -> Vec<_> {
        let (m, layout) = common::isomeric(text);
        assign(&m, &layout, 0)
            .into_iter()
            .filter(|one| one.site.atom < 180)
            .map(|one| (one.site.atom, one.letter(), one.status))
            .collect()
    };
    let alone = of(&ring);
    assert!(alone.iter().all(|(_, _, status)| *status != Status::Undetermined));
    let crowd = ".C[C@H](O)CC".repeat(1500) + &r".C/C=C\CC".repeat(500);
    assert_eq!(of(&format!("{ring}{crowd}")), alone);
}

/// Con más trabajo del que hay, calla y dice que es por el trabajo; y no pasa del total.
#[test]
fn a_query_never_works_more_than_its_budget() {
    let (m, layout) = common::isomeric(&cyclitol(420));
    let found = assign(&m, &layout, 0);
    let work: usize = found.iter().flat_map(|one| &one.judged).map(|judged| judged.work).sum();
    assert!(work <= 60_000_000, "{work}");
    let cut = found.iter().filter(|one| one.status == Status::Undetermined).collect::<Vec<_>>();
    assert!(!cut.is_empty(), "el caso ya no agota el presupuesto: hace falta uno mayor");
    assert!(cut.iter().all(|one| one.why == Some("comparar las ramas pedía demasiado trabajo")));
}

/// La traza tiene un tope para toda la molécula, y pedirla no cambia ninguna respuesta. Un doble
/// enlace se evalúa dos veces: contar sitios en vez de evaluaciones dejaba pasar el doble.
#[test]
fn what_is_told_of_a_molecule_has_a_limit() {
    const TOLD: usize = 10_000;
    // Dos anillos unidos por dobles enlaces: en los dos extremos de cada uno hay empate hasta mirar
    // las Z y las E de los demás. Son todo evaluaciones dobles.
    let belt = |n: usize| {
        let side = |mark: &str| -> String { (0..n).map(|i| format!("C{mark}%{}CC", i + 11)).collect() };
        let close = |text: String| format!("C%10{}%10", &text[1..]);
        format!("{}.{}", close(side("=")), close(side("")))
    };
    let many = vec![belt(5); 60].join(".");
    for (text, full) in [(format!("{many}.CC=[C@]=CC.{}", cyclitol(9)), true), (belt(6), false)] {
        let (m, mut layout) = common::isomeric(&text);
        for bond in (0..m.bond_count()).filter(|bond| m.order(*bond) == 2) {
            let (a, b) = m.ends(bond);
            let near = |end: usize, other: usize| {
                let mut all = m.neighbors(end).iter().map(|near| near.atom).filter(|atom| *atom != other);
                all.next().map_or(Ligand::Hydrogen, Ligand::Atom)
            };
            layout.bonds[bond] = Ok(Planar { ligands: [near(a, b), near(b, a)], together: a % 5 < 2 });
        }
        let (plain, told) = (assign(&m, &layout, 0), assign(&m, &layout, usize::MAX));
        let count = |all: &[Assignment]| -> usize {
            all.iter().flat_map(|one| &one.judged).map(|judged| judged.marks.len()).sum()
        };
        assert_eq!(count(&plain), 0);
        let total = count(&told);
        assert!(total <= TOLD, "{total}");
        assert!(!full || total > TOLD / 4, "el caso ya no llena la traza: {total}");
        for (one, other) in plain.iter().zip(&told) {
            assert_eq!((one.letter(), one.status, one.why), (other.letter(), other.status, other.why));
        }
    }
}

/// Cadenas de dobles enlaces: SMILES, etiquetas y de dónde salen. Los dos primeros se deducen de
/// la figura de P-93.4.2.2 a mano; los demás, de ellos por reflexión, por cambiar los dos
/// ligandos de una punta o porque la norma dice que no hay dos formas.
const CHAINS: &[(&str, &str, &str)] = &[
    ("C[C@H](O)C=[C@]=CC", "2S 4=6M", "un centro y un eje que no dependen el uno del otro"),
    ("CC=[C@]=CC", "2=4M", "penta-2,3-dieno"),
    ("CC=[C@@]=CC", "2=4P", "su imagen"),
    ("ClC(C)=[C@]=CC", "2=5M", "los sustituyentes de una punta, en el mismo orden de prioridad"),
    ("CC(Cl)=[C@]=CC", "2=5P", "cambiados los de una punta"),
    ("CC(Cl)=[C@]=C(C)Cl", "2=5P", "y los dos con cloro"),
    ("CC(Cl)=[C@]=C(Cl)C", "2=5M", "cambiados otra vez"),
    ("CC=C=CC", "", "sin declarar"),
    ("CC(C)=[C@]=CC", "", "dos metilos en una punta"),
    ("C=C=CC", "", "dos hidrógenos en una punta"),
    ("[2H]C([13CH3])=[C@]=C([13CH3])C", "2=5M", "un isótopo basta: ¹³CH₃ va delante de ²H y de CH₃"),
    ("CC=C=[C@]=C=CC", "2=6M", "cuatro dobles enlaces: también eje"),
    (r"C/C=C=C=C/C", "2=5E", "tres: en el plano"),
    (r"C/C=C=C=C\C", "2=5Z", "tres, del mismo lado"),
    ("CC=C=C=CC", "", "tres, sin declarar"),
    ("CN=C=NC", "", "una carbodiimida se invierte"),
    ("C1CC=C=CCC1", "", "en un anillo de siete no cabe"),
    ("CC=[C@]=CC(O)C=[C@]=CC", "2=4M 7=9M", "los dos ejes iguales: el centro no lo es"),
    ("CC=[C@]=C[C@H](O)C=[C@@]=CC", "2=4M 5r 7=9P", "uno de cada: O, la rama M, la P y el H, y sale r"),
];

#[test]
fn the_chains_of_double_bonds_carry_their_labels() {
    let mut off = Vec::new();
    let mut seed = 7;
    for (text, want, name) in CHAINS {
        let (m, layout) = common::isomeric(text);
        let got = told(&m, &layout);
        if got != wanted(want) {
            off.push(format!("{name} ({text}): {got:?} y era {want}"));
        }
        for _ in 0..20 {
            let (other, moved, new) = permuted(&m, &layout, &mut seed);
            let mut old = vec![0; new.len()];
            new.iter().enumerate().for_each(|(atom, place)| old[*place] = atom);
            assert_eq!(labels(&other, &moved, &assign(&other, &moved, 0), |atom| old[atom]), got, "{name}");
        }
        // La imagen cambia los ejes y los centros, y deja lo plano y lo pseudoasimétrico.
        let turned = got.iter().map(|label| {
            let swap = |c| match c {
                'M' => 'P',
                'P' => 'M',
                'R' => 'S',
                'S' => 'R',
                c => c,
            };
            label.chars().map(swap).collect::<String>()
        });
        assert_eq!(told(&m, &layout.mirrored()), turned.collect(), "{name}");
    }
    assert!(off.is_empty(), "{off:#?}");
}
