//! Los monosacáridos tienen nombre de azúcar (P-102): α-D-glucopiranosa, D-fructosa, 2-desoxi-D-ribosa.
//!
//! Nada va por la identidad de la molécula: se busca la cadena de carbonos con su carbonilo —libre o
//! cerrado en hemiacetal—, se pone en proyección de Fischer y se lee a qué lado queda cada oxígeno. De
//! ahí salen el prefijo de configuración (tabla 10.2), la serie D o L y el anómero α o β.
//!
//! Sólo son los que no llevan nada más que hidroxilos y «desoxi»: un azúcar sustituido o un glicósido
//! sigue teniendo su nombre sustitutivo.

use std::collections::{BTreeMap, BTreeSet};

use chemuson_cpe::stereo::Ligand;
use chemuson_cpe::Molecule;
use chemuson_document::perception::Layout;

use super::systematic::cover::{self, Claims, Cover, Order, Told};
use super::systematic::Site;

/// Las configuraciones de un grupo de centros, del de número más bajo al más alto, vistas desde una serie
/// D: si el oxígeno cae a la derecha. El último siempre cae ahí, y no se escribe (tabla 10.2).
const CONFIGURATIONS: [(&[bool], &str); 15] = [
    (&[], "glycero"),
    (&[true], "erythro"),
    (&[false], "threo"),
    (&[true, true], "ribo"),
    (&[false, true], "arabino"),
    (&[true, false], "xylo"),
    (&[false, false], "lyxo"),
    (&[true, true, true], "allo"),
    (&[false, true, true], "altro"),
    (&[true, false, true], "gluco"),
    (&[false, false, true], "manno"),
    (&[true, true, false], "gulo"),
    (&[false, true, false], "ido"),
    (&[true, false, false], "galacto"),
    (&[false, false, false], "talo"),
];

/// Las 2-cetosas con nombre propio, por su configuración y sus carbonos (tabla 10.3).
const KETOSES: [(usize, &str, &str); 7] = [
    (4, "glycero", "erythrulo"),
    (5, "erythro", "ribulo"),
    (5, "threo", "xylulo"),
    (6, "ribo", "psico"),
    (6, "arabino", "fructo"),
    (6, "xylo", "sorbo"),
    (6, "lyxo", "tagato"),
];

/// Los 6-desoxi con nombre propio (P-102.5.3.2).
const DEOXY: [(&str, &str); 3] = [("galacto", "fuco"), ("gluco", "quinovo"), ("manno", "rhamno")];

const STEMS: [&str; 7] = ["tetr", "pent", "hex", "hept", "oct", "non", "dec"];

/// El nombre, el número de cada átomo que lo lleva y la cuenta de lo que dice.
pub struct Sugar {
    pub text: String,
    pub numbers: Vec<(usize, String)>,
    pub cover: Cover,
    /// El carbono del carbonilo, libre o cerrado, y su oxígeno.
    pub principal: Vec<usize>,
}

/// El nombre de azúcar de la molécula entera, si es un monosacárido con toda su configuración dicha.
pub fn name(m: &Molecule, layout: &Layout, letters: &BTreeMap<Site, String>) -> Option<Sugar> {
    let atoms: Vec<usize> = (0..m.atom_count()).filter(|atom| !m.is_drawn_hydrogen(*atom)).collect();
    let plain = |atom: &usize| {
        let seen = m.atom(*atom);
        matches!(seen.z, 6 | 8)
            && seen.charge == 0
            && !seen.radical
            && seen.isotope.is_none_or(|mass| mass == 0)
            && m.isotopic_hydrogens(*atom).is_empty()
    };
    if !atoms.iter().all(plain) {
        return None;
    }
    let near = |atom: usize, z: u8| -> Vec<usize> {
        let all = m.neighbors(atom).iter().map(|one| one.atom);
        all.filter(|one| m.atom(*one).z == z && !m.is_drawn_hydrogen(*one)).collect()
    };
    let carbons: Vec<usize> = atoms.iter().copied().filter(|atom| m.atom(*atom).z == 6).collect();
    let ends: Vec<usize> = carbons.iter().copied().filter(|atom| near(*atom, 6).len() == 1).collect();
    if !(4..=10).contains(&carbons.len()) || ends.len() != 2 {
        return None;
    }
    // La cadena por los dos lados; vale el que tiene el carbonilo en el 1 o, si no, en el 2.
    let chain = |from: usize| -> Option<Vec<usize>> {
        let mut path = vec![from];
        while let Some(next) = near(*path.last()?, 6).into_iter().find(|one| !path.contains(one)) {
            path.push(next);
        }
        (path.len() == carbons.len()).then_some(path)
    };
    ends.iter()
        .filter_map(|end| read(m, layout, letters, &atoms, &chain(*end)?, &near))
        .min_by_key(|one| one.0)
        .map(|one| one.1)
}

fn read(
    m: &Molecule,
    layout: &Layout,
    letters: &BTreeMap<Site, String>,
    atoms: &[usize],
    chain: &[usize],
    near: &dyn Fn(usize, u8) -> Vec<usize>,
) -> Option<(usize, Sugar)> {
    let size = chain.len();
    let order = |a: usize, b: usize| m.bond_between(a, b).map_or(0, |bond| m.order(bond));
    if chain.windows(2).any(|pair| order(pair[0], pair[1]) != 1) {
        return None;
    }
    // El oxígeno que cierra el anillo, si lo hay, y entre qué carbonos.
    let oxygens: Vec<usize> = atoms.iter().copied().filter(|atom| m.atom(*atom).z == 8).collect();
    let bridges: Vec<usize> = oxygens.iter().copied().filter(|atom| near(*atom, 6).len() == 2).collect();
    if oxygens.iter().any(|atom| near(*atom, 6).is_empty() || !near(*atom, 8).is_empty()) || bridges.len() > 1
    {
        return None;
    }
    let place = |atom: usize| chain.iter().position(|one| *one == atom);
    let ring = match bridges.first() {
        None => None,
        Some(bridge) => {
            let mut at: Vec<usize> = near(*bridge, 6).into_iter().filter_map(place).collect();
            at.sort_unstable();
            Some((*bridge, at[0], *at.get(1)?))
        }
    };
    let double = |at: usize| near(chain[at], 8).into_iter().any(|one| order(chain[at], one) == 2);
    // El carbono del carbonilo, libre o cerrado.
    let first = match ring {
        Some((_, low, _)) => low,
        None => (0..size).find(|at| double(*at))?,
    };
    let hydroxyls = |at: usize| -> Vec<usize> {
        near(chain[at], 8).into_iter().filter(|one| Some(*one) != ring.map(|ring| ring.0)).collect()
    };
    let form = match ring.map(|(_, low, high)| high - low) {
        None => "",
        Some(3) => "furano",
        Some(4) => "pyrano",
        _ => return None,
    };
    let right = first <= 1
        && (0..size).all(|at| double(at) == (ring.is_none() && at == first))
        && hydroxyls(first).len() == 1
        && (0..size).filter(|at| *at != first).all(|at| {
            let bridged = ring.is_some_and(|ring| ring.2 == at);
            hydroxyls(at).len() + usize::from(bridged) <= 1
        });
    if !right {
        return None;
    }
    // Una 2-cetosa no puede ser a la vez una aldosa: la que tiene el 1 libre de oxígeno doble lleva ahí
    // su hidroxilo o es «1-desoxi».
    let mut deoxy = Vec::new();
    let mut centres: Vec<(usize, bool)> = Vec::new();
    let mut read = BTreeSet::new();
    for at in (0..size).filter(|at| *at != first) {
        let held = hydroxyls(at).first().copied().or(ring.filter(|ring| ring.2 == at).map(|ring| ring.0));
        let Some(oxygen) = held else {
            deoxy.push(at + 1);
            continue;
        };
        if at == 0 || at + 1 == size {
            continue;
        }
        let atom = chain[at];
        centres
            .push((at, side(layout, atom, [None, Some(oxygen), Some(chain[at - 1]), Some(chain[at + 1])])?));
        read.insert(Site::Atom(atom));
    }
    // Los grupos de cuatro centros, desde el carbonilo.
    let groups: Vec<&[(usize, bool)]> = centres.chunks(4).collect();
    let reference = groups.first()?.last().copied()?;
    let anomer = match ring {
        None => "",
        Some((bridge, _, high)) => {
            // Con más de un grupo, el de referencia tiene que estar en el anillo.
            if size > 6 && reference.0 > high {
                return None;
            }
            let site = Site::Atom(chain[first]);
            let outside = (first > 0).then(|| chain[first - 1]);
            let wanted = [outside, hydroxyls(first).first().copied(), Some(bridge), Some(chain[first + 1])];
            match side(layout, chain[first], wanted) {
                Some(seen) => {
                    read.insert(site);
                    if seen == reference.1 {
                        "α-"
                    } else {
                        "β-"
                    }
                }
                None => "",
            }
        }
    };
    let words: Vec<(&str, &str)> = groups
        .iter()
        .map(|group| {
            let (last, rest) = group.split_last()?;
            let seen: Vec<bool> = rest.iter().map(|one| one.1 == last.1).collect();
            let word = CONFIGURATIONS.iter().find(|(one, _)| *one == seen)?.1;
            Some((if last.1 { "D" } else { "L" }, word))
        })
        .collect::<Option<_>>()?;
    let text = named(size, first, &words, &deoxy, anomer, form)?;
    // Lo que dice ese nombre: la cadena, un oxígeno en cada carbono que no sea «desoxi», y el anillo.
    let mut claims = Claims { sites: read.iter().copied().collect(), ..Claims::default() };
    claims.atoms.extend(chain.iter().map(|atom| (*atom, Told::new(6))));
    claims.bonds.extend(chain.windows(2).map(|pair| (pair[0], pair[1], Order::Of(1))));
    for at in (0..size).filter(|at| !deoxy.contains(&(at + 1))) {
        for oxygen in hydroxyls(at) {
            let order = if ring.is_none() && at == first { 2 } else { 1 };
            claims.atoms.push((oxygen, Told::new(8)));
            claims.bonds.push((chain[at], oxygen, Order::Of(order)));
        }
    }
    if let Some((bridge, low, high)) = ring {
        claims.atoms.push((bridge, Told::new(8)));
        claims.bonds.extend([(chain[low], bridge, Order::Of(1)), (chain[high], bridge, Order::Of(1))]);
    }
    let cover = cover::compare(m, &[&claims], &letters.keys().copied().collect());
    if !cover.complete() {
        return None;
    }
    let numbers = chain.iter().enumerate().map(|(at, atom)| (*atom, (at + 1).to_string())).collect();
    let principal = vec![chain[first], hydroxyls(first)[0]];
    Some((first, Sugar { text, numbers, cover, principal }))
}

/// `first` es el lugar del carbonilo en la cadena, contado desde 0.
fn named(
    size: usize,
    first: usize,
    words: &[(&str, &str)],
    deoxy: &[usize],
    anomer: &str,
    form: &str,
) -> Option<String> {
    let chiral = |at: &usize| *at > first + 1 && *at < size;
    let (series, word) = words[0];
    let own = match first {
        0 if (4..=6).contains(&size) && words.len() == 1 => Some(word),
        1 => KETOSES.iter().find(|(carbons, one, _)| *carbons == size && *one == word).map(|one| one.2),
        _ => None,
    };
    let lost = |deoxy: &[usize]| -> String {
        let listed: Vec<String> = deoxy.iter().map(usize::to_string).collect();
        let many = ["", "", "di", "tri", "tetra", "penta", "hexa", "hepta"];
        match deoxy.len() {
            0 => String::new(),
            count => format!("{}-{}deoxy-", listed.join(","), many.get(count).copied().unwrap_or_default()),
        }
    };
    // «Desoxi» delante del nombre propio sólo si no se lleva ningún centro (P-102.5.3.3).
    if let Some(own) = own.filter(|_| !deoxy.iter().any(chiral)) {
        let special = DEOXY.iter().find(|(one, _)| size == 6 && first == 0 && deoxy == [6] && *one == own);
        return Some(match special {
            Some((_, short)) => format!("{anomer}{series}-{short}{form}se"),
            None => format!("{}{anomer}{series}-{own}{form}se", lost(deoxy)),
        });
    }
    let stem = STEMS.get(size - 4)?;
    let far: String = words[1..].iter().rev().map(|(series, word)| format!("{series}-{word}-")).collect();
    let ending = if first == 0 { "o".to_owned() } else { "-2-ulo".to_owned() };
    Some(format!("{}{far}{anomer}{series}-{word}-{stem}{ending}{form}se", lost(deoxy)))
}

/// Si en proyección de Fischer el segundo ligando queda a la derecha: el primero a la izquierda, el tercero
/// arriba y el cuarto abajo. `None` es el hidrógeno.
fn side(layout: &Layout, atom: usize, wanted: [Option<usize>; 4]) -> Option<bool> {
    let centre = layout.centres.get(atom)?.as_ref().ok()?;
    let at = |one: Option<usize>| {
        centre.ligands.iter().position(|ligand| match (ligand, one) {
            (Ligand::Atom(seen), Some(one)) => *seen == one,
            (Ligand::Atom(seen), None) => !wanted.contains(&Some(*seen)),
            (_, one) => one.is_none(),
        })
    };
    let order: Vec<usize> = wanted.into_iter().map(at).collect::<Option<_>>()?;
    let swaps = (0..4).flat_map(|a| (a + 1..4).map(move |b| (a, b))).filter(|(a, b)| order[*a] > order[*b]);
    Some((swaps.count() % 2 == 0) == centre.counterclockwise)
}
