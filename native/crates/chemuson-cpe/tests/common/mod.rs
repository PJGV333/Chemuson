//! Moléculas de referencia, escritas en un SMILES mínimo **de prueba** y
//! verificadas por su fórmula, su carga y sus anillos antes de usarse.
#![allow(dead_code)]

use chemuson_cpe::{Atom, Bond, Molecule, Policy};

/// Un SMILES de juguete: átomos orgánicos, corchetes con isótopo, H y carga,
/// enlaces `-=#`, ramas y cierres de anillo (`%nn`). Sin aromáticas en minúscula ni
/// estereoquímica: aquí las formas de Kekulé se escriben enteras.
pub fn smiles(text: &str) -> Molecule {
    let s: Vec<char> = text.chars().collect();
    let (mut atoms, mut fixed) = (Vec::<Atom>::new(), Vec::<bool>::new());
    let mut bonds: Vec<(usize, usize, i32)> = vec![];
    let (mut last, mut order, mut stack) = (None::<usize>, 1, vec![]);
    let mut open: std::collections::HashMap<u32, (usize, i32)> = Default::default();
    let mut i = 0;
    while i < s.len() {
        let c = s[i];
        i += 1;
        match c {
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
                    Some((other, o)) => bonds.push((other, at, o.max(order))),
                    None => {
                        open.insert(digit, (at, order));
                    }
                }
                order = 1;
            }
            _ => {
                let id = atoms.len() as i64 + 1;
                let (atom, known) = if c == '[' {
                    let end = i + s[i..].iter().position(|x| *x == ']').unwrap();
                    let inner: String = s[i..end].iter().collect();
                    i = end + 1;
                    (bracket(id, &inner), true)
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
                if let Some(from) = last {
                    bonds.push((from, atoms.len() - 1, order));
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
            _ => &[1],
        };
        let v = allowed.iter().find(|v| **v >= used).unwrap_or_else(|| panic!("valencia en {text}"));
        atoms[index].hydrogens = v - used;
    }
    let bonds = bonds
        .into_iter()
        .enumerate()
        .map(|(i, (a, b, o))| Bond::new(1000 + i as i64, a as i64 + 1, b as i64 + 1, o))
        .collect();
    Molecule::new(atoms, bonds, Policy::Covalent)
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
