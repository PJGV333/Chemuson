//! Moléculas de referencia, escritas en un SMILES mínimo **de prueba** y
//! verificadas por su fórmula, su carga y sus anillos antes de usarse.
#![allow(dead_code)]

pub mod suite;

use chemuson_cpe::stereo::{self, Centre, Layout, Ligand, Planar};
use chemuson_cpe::{Atom, Bond, Molecule, Policy};

/// Un SMILES de juguete: átomos orgánicos, corchetes con isótopo, H y carga,
/// enlaces `-=#`, ramas y cierres de anillo (`%nn`). Sin aromáticas en minúscula: aquí las
/// formas de Kekulé se escriben enteras.
pub fn smiles(text: &str) -> Molecule {
    isomeric(text).0
}

/// Quién está al lado de un átomo, en el orden en que un SMILES lo cuenta.
#[derive(Clone, Copy)]
enum Near {
    Atom(usize),
    Hydrogen,
    /// Un cierre de anillo que aún no se sabe con quién.
    Ring(u32),
}

/// Lo mismo, con la geometría que declaran `@`, `@@`, `/` y `\\`.
pub fn isomeric(text: &str) -> (Molecule, Layout) {
    let s: Vec<char> = text.chars().collect();
    let (mut atoms, mut fixed) = (Vec::<Atom>::new(), Vec::<bool>::new());
    let mut bonds: Vec<(usize, usize, i32)> = vec![];
    let (mut last, mut order, mut stack) = (None::<usize>, 1, vec![]);
    let mut open: std::collections::HashMap<u32, (usize, i32)> = Default::default();
    let mut near: Vec<Vec<Near>> = vec![];
    let mut turns: Vec<Option<bool>> = vec![];
    // `(a, b, sube)`: yendo de a hacia b se sube.
    let mut slopes: Vec<(usize, usize, bool)> = vec![];
    let mut slope: Option<bool> = None;
    let mut half: std::collections::HashMap<u32, bool> = Default::default();
    let mut i = 0;
    while i < s.len() {
        let c = s[i];
        i += 1;
        match c {
            '/' => slope = Some(true),
            '\\' => slope = Some(false),
            '-' => order = 1,
            '=' => order = 2,
            '#' => order = 3,
            '.' => last = None,
            '(' => stack.push(last),
            ')' => last = stack.pop().unwrap(),
            '0'..='9' | '%' => {
                let digit = if c == '%' {
                    i += 2;
                    s[i - 2].to_digit(10).unwrap() * 10 + s[i - 1].to_digit(10).unwrap()
                } else {
                    c.to_digit(10).unwrap()
                };
                let at = last.unwrap();
                match open.remove(&digit) {
                    Some((other, o)) => {
                        bonds.push((other, at, o.max(order)));
                        let mark = near[other]
                            .iter_mut()
                            .find(|n| matches!(n, Near::Ring(d) if *d == digit))
                            .unwrap();
                        *mark = Near::Atom(at);
                        near[at].push(Near::Atom(other));
                        if let Some(up) = half.remove(&digit) {
                            slopes.push((other, at, up));
                        }
                        if let Some(up) = slope.take() {
                            slopes.push((at, other, up));
                        }
                    }
                    None => {
                        open.insert(digit, (at, order));
                        near[at].push(Near::Ring(digit));
                        if let Some(up) = slope.take() {
                            half.insert(digit, up);
                        }
                    }
                }
                order = 1;
            }
            _ => {
                let id = atoms.len() as i64 + 1;
                let mut turn = None;
                let (atom, known) = if c == '[' {
                    let end = i + s[i..].iter().position(|x| *x == ']').unwrap();
                    let inner: String = s[i..end].iter().collect();
                    i = end + 1;
                    turn = inner.contains('@').then(|| !inner.contains("@@"));
                    (bracket(id, &inner.replace('@', "")), true)
                } else {
                    let mut name = c.to_string();
                    if i < s.len() && matches!((c, s[i]), ('C', 'l') | ('B', 'r')) {
                        name.push(s[i]);
                        i += 1;
                    }
                    (Atom::new(id, name), false)
                };
                atoms.push(atom);
                fixed.push(known);
                turns.push(turn);
                near.push(vec![]);
                let here = atoms.len() - 1;
                if let Some(from) = last {
                    bonds.push((from, here, order));
                    near[from].push(Near::Atom(here));
                    near[here].push(Near::Atom(from));
                    if let Some(up) = slope.take() {
                        slopes.push((from, here, up));
                    }
                }
                if known && atoms[here].hydrogens > 0 {
                    near[here].push(Near::Hydrogen);
                }
                last = Some(atoms.len() - 1);
                order = 1;
            }
        }
    }
    assert!(open.is_empty() && stack.is_empty(), "SMILES mal cerrado: {text}");
    for index in 0..atoms.len() {
        if fixed[index] {
            continue;
        }
        let used: i32 = bonds.iter().filter(|b| b.0 == index || b.1 == index).map(|b| b.2).sum();
        let allowed: &[i32] = match atoms[index].element.as_str() {
            "B" => &[3],
            "C" => &[4],
            "N" | "P" => &[3, 5],
            "O" => &[2],
            "S" => &[2, 4, 6],
            _ => &[1, 3, 5, 7],
        };
        let v = allowed.iter().find(|v| **v >= used).unwrap_or_else(|| panic!("valencia en {text}"));
        atoms[index].hydrogens = v - used;
    }
    let bonds = bonds
        .into_iter()
        .enumerate()
        .map(|(i, (a, b, o))| Bond::new(1000 + i as i64, a as i64 + 1, b as i64 + 1, o))
        .collect();
    let m = Molecule::new(atoms, bonds, Policy::Covalent);
    let mut layout = Layout::silent(&m);
    for (atom, turn) in turns.iter().enumerate() {
        let (Some(turn), Some(potential)) = (turn, stereo::ligands(&m, atom)) else { continue };
        let mut ligands: Vec<Ligand> = near[atom]
            .iter()
            .map(|n| match n {
                Near::Atom(other) => Ligand::Atom(*other),
                Near::Hydrogen => Ligand::Hydrogen,
                Near::Ring(_) => unreachable!(),
            })
            .collect();
        // El par libre va donde iría el hidrógeno: detrás del átomo del que se viene.
        if potential.contains(&Ligand::LonePair) {
            let first = near[atom].first().is_some_and(|n| matches!(n, Near::Atom(o) if *o < atom));
            ligands.insert(usize::from(first), Ligand::LonePair);
        }
        layout.centres[atom] = Ok(Centre { ligands: ligands.try_into().unwrap(), counterclockwise: *turn });
    }
    // Hacia dónde queda el primer vecino con barra de cada extremo.
    let lean = |end: usize, other: usize| {
        slopes.iter().find_map(|(from, to, up)| match (*from == end, *to == end) {
            (true, _) if *to != other => Some((*to, *up)),
            (_, true) if *from != other => Some((*from, !up)),
            _ => None,
        })
    };
    for chain in &mut layout.chains {
        let last = chain.atoms.len() - 1;
        let tips = [(chain.atoms[0], chain.atoms[1]), (chain.atoms[last], chain.atoms[last - 1])];
        if !chain.twisted() {
            if let [Some((x, up)), Some((y, also))] = tips.map(|(end, near)| lean(end, near)) {
                chain.seen = Ok(Planar { ligands: [Ligand::Atom(x), Ligand::Atom(y)], together: up == also });
            }
            continue;
        }
        // Un aleno: el `@` va en el átomo de en medio, y los cuatro ligandos de las puntas se
        // cuentan en el orden en que salen, como si las puntas y el centro fueran uno solo.
        let Some(turn) = turns[chain.atoms[last / 2]] else { continue };
        let first = tips.map(|(end, inner)| {
            let mut around: Vec<Ligand> = near[end]
                .iter()
                .filter_map(|n| match n {
                    Near::Atom(other) if *other == inner => None,
                    Near::Atom(other) => Some(Ligand::Atom(*other)),
                    Near::Hydrogen => Some(Ligand::Hydrogen),
                    Near::Ring(_) => unreachable!(),
                })
                .collect();
            if around.len() == 1 {
                // Detrás del átomo del que se viene; si se viene de la cadena, el primero,
                // también delante de un cierre de anillo.
                let from = matches!(near[end][0], Near::Atom(other) if other < end && other != inner);
                around.insert(usize::from(from), Ligand::Hydrogen);
            }
            around[0]
        });
        // Un tetraedro (a, a', b, b') en sentido contrario al reloj visto desde a es, a lo largo
        // del eje, ir de a a b como el reloj.
        chain.seen = Ok(Planar { ligands: first, together: turn });
    }
    for bond in 0..m.bond_count() {
        if m.order(bond) != 2 {
            continue;
        }
        let (a, b) = m.ends(bond);
        if let (Some((x, up)), Some((y, also))) = (lean(a, b), lean(b, a)) {
            layout.bonds[bond] =
                Ok(Planar { ligands: [Ligand::Atom(x), Ligand::Atom(y)], together: up == also });
        }
    }
    (m, layout)
}

fn bracket(id: i64, text: &str) -> Atom {
    let split = text.find(|c: char| !c.is_ascii_digit()).unwrap();
    let isotope = text[..split].parse().ok();
    let rest = &text[split..];
    let long = rest.len() > 1 && rest.as_bytes()[1].is_ascii_lowercase()
        || rest.starts_with('R') && rest.len() > 1 && rest.as_bytes()[1].is_ascii_digit();
    let (name, mut tail) = rest.split_at(if long { 2 } else { 1 });
    let mut atom = Atom { isotope, ..Atom::new(id, name) };
    if let Some(after) = tail.strip_prefix('H') {
        let n: String = after.chars().take_while(char::is_ascii_digit).collect();
        atom.hydrogens = n.parse().unwrap_or(1);
        tail = &after[n.len()..];
    }
    atom.charge = match tail {
        "" => 0,
        "+" => 1,
        "-" => -1,
        other => panic!("no entiendo {other}"),
    };
    atom
}

/// Fórmula de Hill con la carga detrás.
pub fn formula(m: &Molecule) -> String {
    let mut count = std::collections::BTreeMap::<String, i32>::new();
    for atom in m.atoms() {
        *count.entry(atom.element.clone()).or_default() += 1;
        *count.entry("H".into()).or_default() += atom.hydrogens;
    }
    let mut out = String::new();
    let mut put = |name: &str, n: i32| match n {
        0 => {}
        1 => out.push_str(name),
        n => out.push_str(&format!("{name}{n}")),
    };
    put("C", count.remove("C").unwrap_or(0));
    put("H", count.remove("H").unwrap_or(0));
    for (name, n) in count {
        put(&name, n);
    }
    let charge: i32 = m.atoms().iter().map(|atom| atom.charge).sum();
    match charge {
        0 => out,
        q => format!("{out}{q:+}"),
    }
}
