//! Comparar el motor con un corpus de descriptores y **fallar** cuando no cuadra.
//!
//! Aquí sólo está el juicio, sin leer archivos ni variables: así se prueba con corpus
//! estropeados a propósito. Cada línea del corpus es `SMILES⇥VSnnn⇥etiquetas⇥…`.
use std::collections::{BTreeMap, BTreeSet};
use std::panic::{catch_unwind, AssertUnwindSafe};

use chemuson_cpe::stereo::{assign, Layout, Site};
use chemuson_cpe::Molecule;

/// Lo que se sabe del corpus antes de mirarlo.
#[derive(Clone, Debug, Default)]
pub struct Inventory {
    /// Los identificadores que tiene que haber. Vacío: no se conoce el alcance.
    pub cases: BTreeSet<String>,
    /// Huella del archivo conocido.
    pub print: Option<u64>,
    /// Abstenciones documentadas: caso y átomo → etiqueta que pide el corpus y motivo.
    pub silent: BTreeMap<(String, usize), (String, String)>,
}

impl Inventory {
    /// `caso⇥átomo⇥etiqueta⇥motivo`, con `# clave valor` para lo demás.
    pub fn read(text: &str) -> Inventory {
        let mut out = Inventory::default();
        for line in text.lines() {
            if let Some(head) = line.strip_prefix("# casos ") {
                let count: usize = head.trim().parse().expect("cuántos casos");
                out.cases = (1..=count).map(|n| format!("VS{n:03}")).collect();
            } else if let Some(print) = line.strip_prefix("# huella ") {
                out.print = Some(u64::from_str_radix(print.trim(), 16).expect("la huella"));
            } else if !line.starts_with('#') && !line.is_empty() {
                let cells: Vec<&str> = line.split('\t').collect();
                let key = (cells[0].to_owned(), cells[1].parse().expect("el átomo"));
                let old = out.silent.insert(key, (cells[2].to_owned(), cells[3].to_owned()));
                assert!(old.is_none(), "repetido en el inventario: {line}");
            }
        }
        out
    }

    /// Sólo los casos que se piden.
    pub fn only(mut self, wanted: impl Fn(&str) -> bool) -> Inventory {
        self.cases.retain(|case| wanted(case));
        self.silent.retain(|(case, _), _| wanted(case));
        self
    }
}

/// FNV-1a de 64 bits: reconoce la versión del archivo, no protege de nadie.
pub fn print_of(bytes: &[u8]) -> u64 {
    bytes
        .iter()
        .fold(0xcbf2_9ce4_8422_2325, |hash, byte| (hash ^ u64::from(*byte)).wrapping_mul(0x100_0000_01b3))
}

#[derive(Debug, Default)]
pub struct Report {
    pub cases: usize,
    pub right: usize,
    /// Abstenciones que estaban en el inventario.
    pub known: usize,
    /// Todo lo que impide dar la validación por buena.
    pub failures: Vec<String>,
}

/// En qué átomos escribe el corpus la etiqueta de un sitio.
fn places(m: &Molecule, layout: &Layout, site: &Site) -> Vec<usize> {
    match site.ends(m, layout)[..] {
        [(a, _), (b, _)] => vec![a, b],
        _ => vec![site.atom],
    }
}

/// Compara el corpus entero. `wanted` elige casos por su identificador.
pub fn check(text: &str, inventory: &Inventory, wanted: impl Fn(&str) -> bool) -> Report {
    let mut out = Report::default();
    let mut seen = BTreeSet::new();
    let mut used = BTreeSet::new();
    for (number, line) in text.lines().enumerate() {
        let cells: Vec<&str> = line.split('\t').collect();
        let name = cells.get(1).copied().unwrap_or_default().to_owned();
        let known = name.len() > 2 && name.starts_with("VS") && name[2..].bytes().all(|b| b.is_ascii_digit());
        if !known || cells.len() < 3 {
            out.failures.push(format!("línea {}: no se entiende", number + 1));
            continue;
        }
        if !wanted(&name) {
            continue;
        }
        if !seen.insert(name.clone()) {
            out.failures.push(format!("{name}: repetido"));
            continue;
        }
        let labels: Option<Vec<(usize, String)>> = cells[2]
            .split_whitespace()
            .map(|label| {
                let cut = label.find(|c: char| !c.is_ascii_digit())?;
                let letter = &label[cut..];
                let atom: usize = label[..cut].parse().ok()?;
                ["R", "S", "r", "s", "Z", "E", "z", "e", "M", "P", "m", "p"]
                    .contains(&letter)
                    .then(|| Some((atom.checked_sub(1)?, letter.to_owned())))?
            })
            .collect();
        let Some(mut wants) = labels else {
            out.failures.push(format!("{name}: etiquetas que no se entienden: {}", cells[2]));
            continue;
        };
        // El lector de prueba entra en pánico con lo que no entiende: aquí es un fallo más.
        let Ok((m, layout)) = catch_unwind(AssertUnwindSafe(|| super::isomeric(cells[0]))) else {
            out.failures.push(format!("{name}: SMILES que no se puede leer"));
            continue;
        };
        out.cases += 1;
        let mut quiet = |atom: usize, want: &str, why: String, failures: &mut Vec<String>| {
            let key = (name.clone(), atom + 1);
            match inventory.silent.get(&key) {
                Some((letter, _)) if letter == want => {
                    used.insert(key);
                    1
                }
                _ => {
                    failures.push(format!("{name} átomo {}: era {want} y calla: {why}", atom + 1));
                    0
                }
            }
        };
        for found in assign(&m, &layout, 0) {
            for end in places(&m, &layout, &found.site) {
                let got = found.letter().map(|letter| match letter {
                    "seqCis" => "z",
                    "seqTrans" => "e",
                    letter => letter,
                });
                let place = wants.iter().position(|(atom, _)| *atom == end);
                match (got, place.map(|place| wants.swap_remove(place).1)) {
                    (Some(got), Some(want)) if got == want => out.right += 1,
                    (Some(got), Some(want)) => {
                        out.failures.push(format!("{name} átomo {}: {got} y es {want}", end + 1))
                    }
                    (Some(got), None) => out.failures.push(format!("{name} átomo {}: {got} de más", end + 1)),
                    (None, Some(want)) => {
                        out.known += quiet(end, &want, format!("{:?}", found.why), &mut out.failures)
                    }
                    (None, None) => {}
                }
            }
        }
        for (atom, want) in wants {
            out.known += quiet(atom, &want, "no se ve".into(), &mut out.failures);
        }
    }
    if out.cases == 0 {
        out.failures.push("no hay ningún caso".into());
    }
    for case in inventory.cases.difference(&seen) {
        out.failures.push(format!("{case}: falta en el corpus"));
    }
    for case in seen.iter().filter(|case| !inventory.cases.is_empty() && !inventory.cases.contains(*case)) {
        out.failures.push(format!("{case}: no está en el inventario"));
    }
    // Una abstención que ya no lo es, o que ahora falla de otra forma, también se dice: el
    // inventario tiene que describir lo que hay.
    for (key, (letter, _)) in &inventory.silent {
        if seen.contains(&key.0) && !used.contains(key) {
            out.failures.push(format!(
                "{} átomo {}: el inventario lo da por callado ({letter}) y no lo está",
                key.0, key.1
            ));
        }
    }
    out
}
