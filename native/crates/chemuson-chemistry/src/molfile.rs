//! Lectura y escritura directa de MOL V2000.
//!
//! Conserva lo que RDKit cambiaría o rechazaría: pseudoátomos con su etiqueta,
//! enlaces aromáticos tal como vienen y valencias que no se pueden comprobar.

use std::collections::BTreeMap;
use std::fmt::Write;

use chemuson_document::elements::is_element;
use chemuson_document::{Atom, Bond, BondStereo, BondStyle, MolGraph};

use crate::prepare::{flipped, unique_bonds};

/// Símbolos que RDKit entiende además de los elementos.
const QUERY: [&str; 8] = ["*", "A", "Q", "L", "LP", "Du", "R", "R#"];

/// ¿Es una etiqueta que RDKit no reconoce como átomo?
pub(crate) fn is_pseudoatom(symbol: &str) -> bool {
    let symbol = symbol.trim();
    !is_element(symbol) && !QUERY.contains(&symbol)
}

/// Columnas `[from, to)` de una línea de ancho fijo.
fn columns(line: &str, from: usize, to: usize) -> &str {
    line.get(from..to.min(line.len())).unwrap_or("").trim()
}

fn is_counts_line(line: &str) -> bool {
    let number = |text: &str| !text.is_empty() && text.bytes().all(|b| b.is_ascii_digit());
    line.contains("V2000")
        || line.contains("V3000")
        || (number(columns(line, 0, 3)) && number(columns(line, 3, 6)))
}

fn counts(line: &str) -> Option<(usize, usize)> {
    if let (Ok(atoms), Ok(bonds)) = (columns(line, 0, 3).parse(), columns(line, 3, 6).parse()) {
        return Some((atoms, bonds));
    }
    let mut numbers = line.split_whitespace().map_while(|text| text.parse().ok());
    Some((numbers.next()?, numbers.next()?))
}

/// Repone la línea de comentario que algunos programas omiten.
pub fn normalize_header(text: &str) -> String {
    let text = text.replace("\r\n", "\n").replace('\r', "\n");
    let mut lines: Vec<&str> = text.split('\n').collect();
    if lines.len() >= 3 && is_counts_line(lines[2]) && !lines.get(3).is_some_and(|line| is_counts_line(line))
    {
        lines.insert(2, "");
    }
    lines.join("\n")
}

/// ¿Declara el bloque la paridad de algún átomo?
pub(crate) fn has_parities(text: &str) -> bool {
    let lines: Vec<&str> = text.lines().collect();
    let Some(start) = lines.iter().take(8).position(|line| is_counts_line(line)) else { return false };
    let Some((atoms, _)) = counts(lines[start]) else { return false };
    lines
        .iter()
        .skip(start + 1)
        .take(atoms)
        .any(|line| columns(line, 39, 42).parse::<i32>().is_ok_and(|parity| parity != 0))
}

/// Lo que el bloque declara de un átomo además de dónde está: cuántos
/// hidrógenos (campo `hhh`, donde 1 significa ninguno) y qué valencia
/// (campo `vvv`, donde 15 significa valencia cero). Cero es «no lo dice».
fn declared(line: &str) -> (Option<i32>, Option<i32>) {
    let field = |from: usize, to: usize| columns(line, from, to).parse::<i32>().ok().filter(|v| *v > 0);
    let hydrogens = field(42, 45).map(|value| value - 1);
    let valence = field(48, 51).map(|value| if value == 15 { 0 } else { value });
    (hydrogens, valence)
}

fn atom_line(line: &str) -> Option<(f64, f64, String)> {
    let tokens: Vec<&str> = line.split_whitespace().collect();
    if let [x, y, z, symbol, ..] = tokens[..] {
        if let (Ok(x), Ok(y), Ok(_)) = (x.parse(), y.parse(), z.parse::<f64>()) {
            return Some((x, y, symbol.to_owned()));
        }
    }
    let symbol = columns(line, 31, 34);
    let symbol = if symbol.is_empty() { "C" } else { symbol };
    Some((columns(line, 0, 10).parse().ok()?, columns(line, 10, 20).parse().ok()?, symbol.to_owned()))
}

fn bond_line(line: &str) -> Option<[i32; 4]> {
    let fixed = [columns(line, 0, 3), columns(line, 3, 6), columns(line, 6, 9)].map(str::parse::<i32>);
    if let [Ok(a), Ok(b), Ok(kind)] = fixed {
        let stereo = columns(line, 9, 12);
        if let Ok(stereo) = if stereo.is_empty() { Ok(0) } else { stereo.parse() } {
            return Some([a, b, kind, stereo]);
        }
    }
    let mut tokens = line.split_whitespace().map(str::parse::<i32>);
    let mut next = || tokens.next()?.ok();
    Some([next()?, next()?, next()?, next().unwrap_or(0)])
}

/// Pares de una línea de propiedades `M  CHG`, `M  ISO` o `M  RAD`.
fn properties(line: &str) -> Vec<(usize, i32)> {
    let numbers: Vec<i32> = line.split_whitespace().skip(2).map_while(|text| text.parse().ok()).collect();
    let count = numbers.first().copied().unwrap_or(0).max(0) as usize;
    numbers
        .get(1..)
        .unwrap_or_default()
        .chunks_exact(2)
        .take(count)
        .map(|pair| (pair[0] as usize, pair[1]))
        .collect()
}

const INVALID: &str = "El bloque MOL no es válido.";

/// Lee un bloque V2000 sin interpretar su química.
pub fn read(text: &str) -> Result<MolGraph, String> {
    let lines: Vec<&str> = text.lines().collect();
    let start = lines.iter().take(8).position(|line| is_counts_line(line)).ok_or(INVALID)?;
    if lines[start].contains("V3000") {
        // Sus contadores V2000 son 0: leerlo como V2000 daría un dibujo vacío.
        return Err("V3000".into());
    }
    let (atom_count, bond_count) = counts(lines[start]).ok_or(INVALID)?;
    let first_bond = start + 1 + atom_count;
    let end = first_bond + bond_count;
    if end > lines.len() {
        return Err(INVALID.into());
    }
    let mut atoms = Vec::with_capacity(atom_count);
    let mut valences = Vec::with_capacity(atom_count);
    for line in &lines[start + 1..first_bond] {
        let (x, y, symbol) = atom_line(line).ok_or(INVALID)?;
        let mut atom = Atom::new(symbol, x, flipped(y));
        atom.is_explicit = atom.element != "C";
        // El bloque puede decir cuántos hidrógenos lleva el átomo y qué
        // valencia tiene. Una valencia cero declarada —el `15` del formato— es
        // un átomo que se da por cerrado: el cloro atómico, no el hidrácido.
        let (hydrogens, valence) = declared(line);
        if let Some(count) = hydrogens {
            atom.explicit_h = Some(count);
        }
        // «Ac» en la línea de un átomo es el actinio: el formato no admite ahí un acetilo.
        if valence == Some(0) || crate::abbreviations::is_known(&atom.element) {
            atom.no_implicit = true;
        }
        valences.push(valence.filter(|_| hydrogens.is_none()));
        atoms.push(atom);
    }
    // Un enlace por pareja: gana el más informativo.
    let mut unique: BTreeMap<(i32, i32), ((i32, bool), Bond)> = BTreeMap::new();
    for line in &lines[first_bond..end] {
        let [a, b, kind, stereo] = bond_line(line).ok_or(INVALID)?;
        let valid = 1..=atom_count as i32;
        if !valid.contains(&a) || !valid.contains(&b) || a == b {
            continue;
        }
        let mut bond = Bond::new(i64::from(a), i64::from(b));
        bond.is_aromatic = kind == 4;
        bond.order = if matches!(kind, 2 | 3) { kind } else { 1 };
        (bond.style, bond.stereo) = match stereo {
            1 => (BondStyle::Wedge, BondStereo::Up),
            6 => (BondStyle::Hashed, BondStereo::Down),
            3 | 4 => (BondStyle::Wavy, BondStereo::Either),
            _ => (BondStyle::Plain, BondStereo::None),
        };
        let rank = (if bond.is_aromatic { 100 } else { bond.order }, stereo != 0);
        let pair = (a.min(b), a.max(b));
        if unique.get(&pair).is_none_or(|(previous, _)| rank > *previous) {
            unique.insert(pair, (rank, bond));
        }
    }
    let mut rest = lines[end..].iter().take_while(|line| !line.starts_with("M  END"));
    while let Some(line) = rest.next() {
        if line.starts_with("A  ") {
            let index = line[1..].trim().parse::<usize>().unwrap_or(0);
            let label = rest.next().map_or("", |label| label.trim());
            if let Some(atom) = atoms.get_mut(index.wrapping_sub(1)) {
                atom.element = label.to_owned();
                atom.is_explicit = label != "C";
                atom.normalize();
            }
            continue;
        }
        let kind = line.get(..6).unwrap_or("");
        if !matches!(kind, "M  CHG" | "M  ISO" | "M  RAD") {
            continue;
        }
        for (index, value) in properties(line) {
            let Some(atom) = atoms.get_mut(index.wrapping_sub(1)) else { continue };
            match kind {
                "M  CHG" => atom.charge = value,
                "M  ISO" => atom.isotope = Some(value),
                _ => atom.radical_electrons = if matches!(value, 1 | 3) { 2 } else { 1 },
            }
        }
    }
    let mut graph = MolGraph::new();
    for atom in atoms {
        graph.put_atom(atom);
    }
    for (_, bond) in unique.into_values() {
        graph.put_bond(bond);
    }
    for (index, valence) in valences.into_iter().enumerate() {
        if let Some(valence) = valence.filter(|valence| *valence > 0) {
            keep_valence(&mut graph, index as i64 + 1, valence);
        }
    }
    Ok(graph)
}

/// La valencia que el bloque declara de un átomo: los enlaces y, lo que falte, hidrógenos.
///
/// Se guardan sólo si el documento no iba a deducir los mismos. Un `C[PH2]=O` llega con
/// valencia cinco en el fósforo; sin mirarla, el `P=O` parece un fósforo de tres enlaces ya
/// completo y los dos hidrógenos desaparecen.
fn keep_valence(graph: &mut MolGraph, id: i64, valence: i32) {
    let Some(atom) = graph.atom(id).cloned() else { return };
    // Medio enlace no dice cuántos hidrógenos caben: ahí decide el documento.
    if is_pseudoatom(&atom.element) || graph.bonds_of(id).any(|bond| bond.is_aromatic) {
        return;
    }
    keep_hydrogens(graph, id, valence - graph.bond_order_sum(id) as i32);
}

/// Deja un átomo con esos hidrógenos, sin escribir nada si el documento ya deduce los mismos.
pub(crate) fn keep_hydrogens(graph: &mut MolGraph, id: i64, hydrogens: i32) {
    let Some(atom) = graph.atom(id).cloned() else { return };
    if hydrogens < 0 || hydrogens == graph.total_hydrogens(id) {
        return;
    }
    graph.put_atom(Atom { explicit_h: Some(hydrogens), ..atom.clone() });
    // Si aun así el documento añadiría alguno, es que la entrada dice que no.
    if graph.total_hydrogens(id) != hydrogens {
        graph.put_atom(Atom { explicit_h: Some(hydrogens), no_implicit: true, ..atom });
    }
}

/// La valencia que hay que declarar de un átomo para que otro lector le ponga los mismos
/// hidrógenos: el campo `vvv`. Cero si no hace falta decir nada.
fn stated_valence(graph: &MolGraph, atom: &Atom) -> i32 {
    let aromatic = graph.bonds_of(atom.id).any(|bond| bond.is_aromatic);
    if aromatic || crate::prepare::declared_hydrogens(graph, atom).is_none() {
        return 0;
    }
    match graph.bond_order_sum(atom.id) as i32 + graph.total_hydrogens(atom.id) {
        0 => 15,
        valence => valence,
    }
}

/// Escribe un bloque V2000. No puede expresar R/S ni E/Z guardados.
pub fn write(graph: &MolGraph) -> String {
    let index: BTreeMap<i64, usize> = graph.atoms().enumerate().map(|(i, atom)| (atom.id, i + 1)).collect();
    let bonds = unique_bonds(graph);
    let mut text = format!(
        "ChemUSON\n     ChemUSON\n\n{:>3}{:>3}  0  0  0  0  0  0  0  0999 V2000\n",
        index.len(),
        bonds.len()
    );
    let mut aliases = String::new();
    for atom in graph.atoms() {
        let symbol = if atom.element.trim().is_empty() { "C" } else { atom.element.trim() };
        let alias = is_pseudoatom(symbol) || symbol.len() > 3;
        if alias {
            let _ = writeln!(aliases, "A  {:>3}\n{symbol}", index[&atom.id]);
        }
        let _ = writeln!(
            text,
            "{:>10.4}{:>10.4}{:>10.4} {:<3} 0  0  0  0  0{:>3}  0  0  0  0  0  0",
            atom.x,
            flipped(atom.y),
            0.0,
            if alias { "*" } else { symbol },
            if alias { 0 } else { stated_valence(graph, atom) }
        );
    }
    for bond in bonds {
        let kind = if bond.is_aromatic { 4 } else { bond.order.clamp(1, 3) };
        let double = bond.order == 2;
        let ambiguous = double && graph.degree(bond.a1_id) >= 2 && graph.degree(bond.a2_id) >= 2;
        let stereo = match (bond.style, bond.stereo) {
            // El código 4 sólo existe para enlaces sencillos.
            (BondStyle::Wavy, _) | (_, BondStereo::Either) if double => 3,
            // Con 0 el lector usa las coordenadas, que son lo que se dibujó.
            (BondStyle::Plain, BondStereo::None) if ambiguous => 3 * i32::from(!bond.ez_from_drawing),
            (BondStyle::Wedge, _) => 1,
            (BondStyle::Hashed, _) => 6,
            (BondStyle::Wavy, _) => 4,
            (_, BondStereo::Up) => 1,
            (_, BondStereo::Down) => 6,
            (_, BondStereo::Either) => 4,
            _ => 0,
        };
        let _ =
            writeln!(text, "{:>3}{:>3}{kind:>3}{stereo:>3}  0  0  0", index[&bond.a1_id], index[&bond.a2_id]);
    }
    let mut table = |name: &str, value: &dyn Fn(&Atom) -> Option<i32>| {
        let entries: Vec<(usize, i32)> =
            graph.atoms().filter_map(|atom| Some((index[&atom.id], value(atom)?))).collect();
        for chunk in entries.chunks(8) {
            let _ = write!(text, "M  {name}{:>3}", chunk.len());
            for (atom, value) in chunk {
                let _ = write!(text, " {atom:>3} {value:>3}");
            }
            text.push('\n');
        }
    };
    table("CHG", &|atom| Some(atom.charge).filter(|charge| *charge != 0));
    table("ISO", &|atom| atom.isotope);
    table("RAD", &|atom| match atom.radical_electrons {
        ..=0 => None,
        1 => Some(2),
        2 => Some(1),
        _ => Some(3),
    });
    text + &aliases + "M  END\n"
}

/// Bloques MOL de un archivo SDF, sin sus campos de datos.
pub fn split_sdf(text: &str) -> Vec<String> {
    let text = text.replace("\r\n", "\n").replace('\r', "\n");
    let mut blocks = Vec::new();
    let mut current = String::new();
    let mut open = true;
    for line in text.split('\n') {
        if line.starts_with("$$$$") {
            if !current.trim().is_empty() {
                blocks.push(std::mem::take(&mut current));
            }
            current.clear();
            open = true;
        } else if open {
            current.push_str(line);
            current.push('\n');
            open = !line.starts_with("M  END");
        }
    }
    if !current.trim().is_empty() {
        blocks.push(current);
    }
    blocks
}
