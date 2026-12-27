//! Análisis elemental: composición de una fórmula, porcentajes, comparación con
//! lo encontrado y búsqueda de hidratos y solvatos.

use std::cmp::Ordering;
use std::collections::BTreeMap;

pub const TOLERANCE: f64 = 0.40;
const TINY: f64 = 1e-10;

/// Pesos atómicos medios.
#[rustfmt::skip]
const WEIGHTS: &[(&str, f64)] = &[
    ("H", 1.00794), ("He", 4.002602), ("Li", 6.941), ("Be", 9.012182), ("B", 10.811), ("C", 12.0107),
    ("N", 14.0067), ("O", 15.9994), ("F", 18.9984032), ("Ne", 20.1797), ("Na", 22.98976928),
    ("Mg", 24.3050), ("Al", 26.9815386), ("Si", 28.0855), ("P", 30.973762), ("S", 32.065), ("Cl", 35.453),
    ("Ar", 39.948), ("K", 39.0983), ("Ca", 40.078), ("Sc", 44.955912), ("Ti", 47.867), ("V", 50.9415),
    ("Cr", 51.9961), ("Mn", 54.938045), ("Fe", 55.845), ("Co", 58.933195), ("Ni", 58.6934),
    ("Cu", 63.546), ("Zn", 65.38), ("Ga", 69.723), ("Ge", 72.64), ("As", 74.92160), ("Se", 78.96),
    ("Br", 79.904), ("Kr", 83.798), ("Rb", 85.4678), ("Sr", 87.62), ("Y", 88.90585), ("Zr", 91.224),
    ("Nb", 92.90638), ("Mo", 95.96), ("Tc", 98.0), ("Ru", 101.07), ("Rh", 102.90550), ("Pd", 106.42),
    ("Ag", 107.8682), ("Cd", 112.411), ("In", 114.818), ("Sn", 118.710), ("Sb", 121.760), ("Te", 127.60),
    ("I", 126.90447), ("Xe", 131.293), ("Cs", 132.9054519), ("Ba", 137.327), ("La", 138.90547),
    ("Ce", 140.116), ("Pr", 140.90765), ("Nd", 144.242), ("Pm", 145.0), ("Sm", 150.36), ("Eu", 151.964),
    ("Gd", 157.25), ("Tb", 158.92535), ("Dy", 162.500), ("Ho", 164.93032), ("Er", 167.259),
    ("Tm", 168.93421), ("Yb", 173.054), ("Lu", 174.9668), ("Hf", 178.49), ("Ta", 180.94788),
    ("W", 183.84), ("Re", 186.207), ("Os", 190.23), ("Ir", 192.217), ("Pt", 195.084), ("Au", 196.966569),
    ("Hg", 200.59), ("Tl", 204.3833), ("Pb", 207.2), ("Bi", 208.98040), ("Po", 209.0), ("At", 210.0),
    ("Rn", 222.0), ("Fr", 223.0), ("Ra", 226.0), ("Ac", 227.0), ("Th", 232.03806), ("Pa", 231.03588),
    ("U", 238.02891), ("Np", 237.0), ("Pu", 244.0), ("Am", 243.0), ("Cm", 247.0), ("Bk", 247.0),
    ("Cf", 251.0), ("Es", 252.0), ("Fm", 257.0), ("Md", 258.0), ("No", 259.0), ("Lr", 262.0),
    ("Rf", 267.0), ("Db", 268.0), ("Sg", 271.0), ("Bh", 272.0), ("Hs", 270.0), ("Mt", 276.0),
    ("Ds", 281.0), ("Rg", 280.0), ("Cn", 285.0), ("Nh", 284.0), ("Fl", 289.0), ("Mc", 288.0),
    ("Lv", 293.0), ("Ts", 294.0), ("Og", 294.0),
];

/// Disolventes habituales y su fórmula.
pub const SOLVENTS: &[(&str, &str)] = &[
    ("H2O", "H2O"),
    ("MeOH", "CH4O"),
    ("EtOH", "C2H6O"),
    ("Acetona", "C3H6O"),
    ("MeCN", "C2H3N"),
    ("DMSO", "C2H6OS"),
    ("DMF", "C3H7NO"),
    ("THF", "C4H8O"),
    ("CH2Cl2", "CH2Cl2"),
    ("CHCl3", "CHCl3"),
    ("EtOAc", "C4H8O2"),
    ("Hexano", "C6H14"),
    ("Tolueno", "C7H8"),
    ("Éter dietílico", "C4H10O"),
];

pub fn weight(element: &str) -> Option<f64> {
    WEIGHTS.iter().find(|(symbol, _)| *symbol == element).map(|(_, weight)| *weight)
}

/// Cantidad de cada elemento, en orden de Hill: C, H y el resto por alfabeto.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Composition(Vec<(String, f64)>);

fn hill(a: &str, b: &str) -> Ordering {
    let rank = |s: &str| match s {
        "C" => 0,
        "H" => 1,
        _ => 2,
    };
    rank(a).cmp(&rank(b)).then_with(|| a.cmp(b))
}

impl FromIterator<(String, f64)> for Composition {
    fn from_iter<I: IntoIterator<Item = (String, f64)>>(items: I) -> Self {
        let mut all = Composition::default();
        items.into_iter().for_each(|(element, count)| all.add(&element, count));
        all
    }
}

impl Composition {
    pub fn iter(&self) -> impl Iterator<Item = (&str, f64)> {
        self.0.iter().map(|(element, count)| (element.as_str(), *count))
    }

    fn add(&mut self, element: &str, count: f64) {
        match self.0.iter_mut().find(|(symbol, _)| symbol == element) {
            Some(entry) => entry.1 += count,
            None => {
                self.0.push((element.to_owned(), count));
                self.0.sort_by(|a, b| hill(&a.0, &b.0));
            }
        }
    }

    fn add_all(&mut self, other: &Composition, times: f64) {
        other.iter().for_each(|(element, count)| self.add(element, count * times));
    }

    /// Peso molecular medio.
    pub fn weight(&self) -> f64 {
        self.iter().filter_map(|(element, count)| Some(weight(element)? * count)).sum()
    }

    pub fn percentages(&self) -> Vec<(String, f64)> {
        let total = self.weight();
        self.iter()
            .filter_map(|(element, count)| {
                Some((element.to_owned(), weight(element)? * count / total * 100.0))
            })
            .collect()
    }

    pub fn percent(&self, element: &str) -> f64 {
        self.percentages().into_iter().find(|(symbol, _)| symbol == element).map_or(0.0, |(_, value)| value)
    }

    pub fn formula(&self) -> String {
        self.iter().map(|(element, count)| format!("{element}{}", amount(count))).collect()
    }
}

fn amount(value: f64) -> String {
    if (value - 1.0).abs() <= TINY {
        return String::new();
    }
    let text = format!("{value:.4}");
    text.trim_end_matches('0').trim_end_matches('.').to_owned()
}

/// Lee fórmulas con paréntesis, cantidades decimales y aductos separados por
/// «·», «+» o un punto: `CuSO4·5H2O`, `C20H18N4O2 + 0.25 CH3OH`.
pub fn parse(formula: &str) -> Result<Composition, String> {
    let text: Vec<char> = formula
        .chars()
        .filter(|c| !c.is_whitespace())
        .map(|c| match c {
            '[' | '{' => '(',
            ']' | '}' => ')',
            other => other,
        })
        .collect();
    if text.is_empty() {
        return Err("La fórmula está vacía.".into());
    }
    let mut parts = vec![Vec::new()];
    let mut depth = 0;
    for (i, c) in text.iter().enumerate() {
        depth += i32::from(*c == '(') - i32::from(*c == ')');
        let digit = |at: Option<usize>| at.and_then(|at| text.get(at)).is_some_and(char::is_ascii_digit);
        let decimal = *c == '.' && digit(i.checked_sub(1)) && digit(Some(i + 1));
        if depth == 0 && (matches!(c, '+' | '·' | '•') || (*c == '.' && !decimal && !digit(Some(i + 1)))) {
            parts.push(Vec::new());
        } else {
            parts.last_mut().expect("siempre hay una parte").push(*c);
        }
    }
    let mut total = Composition::default();
    for part in parts {
        let mut at = 0;
        let times = number(&part, &mut at)?.unwrap_or(1.0);
        if at == part.len() {
            return Err("Falta una fórmula junto a un separador.".into());
        }
        let group = group(&part, &mut at, 0)?;
        if at < part.len() {
            return Err("Hay un paréntesis de más.".into());
        }
        total.add_all(&group, times);
    }
    Ok(total)
}

fn number(text: &[char], at: &mut usize) -> Result<Option<f64>, String> {
    let start = *at;
    while text.get(*at).is_some_and(|c| c.is_ascii_digit() || *c == '.') {
        *at += 1;
    }
    if start == *at {
        return Ok(None);
    }
    let digits: String = text[start..*at].iter().collect();
    match digits.parse::<f64>() {
        Ok(value) if value > 0.0 && value.is_finite() => Ok(Some(value)),
        _ => Err(format!("La cantidad «{digits}» no es válida.")),
    }
}

fn group(text: &[char], at: &mut usize, depth: u32) -> Result<Composition, String> {
    let mut all = Composition::default();
    if depth > 50 {
        return Err("Hay demasiados paréntesis.".into());
    }
    while let Some(c) = text.get(*at) {
        match c {
            ')' if depth > 0 => return Ok(all),
            '(' => {
                *at += 1;
                let inner = group(text, at, depth + 1)?;
                if text.get(*at) != Some(&')') {
                    return Err("Falta cerrar un paréntesis.".into());
                }
                *at += 1;
                all.add_all(&inner, number(text, at)?.unwrap_or(1.0));
            }
            c if c.is_ascii_uppercase() => {
                let mut symbol = c.to_string();
                *at += 1;
                if let Some(next) = text.get(*at).filter(|c| c.is_ascii_lowercase()) {
                    symbol.push(*next);
                    *at += 1;
                }
                if weight(&symbol).is_none() {
                    return Err(format!("«{symbol}» no es un elemento."));
                }
                all.add(&symbol, number(text, at)?.unwrap_or(1.0));
            }
            ')' => return Err("Hay un paréntesis de más.".into()),
            other => return Err(format!("No se entiende «{other}» en la fórmula.")),
        }
    }
    if depth > 0 {
        return Err("Falta cerrar un paréntesis.".into());
    }
    Ok(all)
}

pub type Found = BTreeMap<String, f64>;

/// Frase para un artículo, con lo calculado y lo encontrado.
pub fn publication_line(formula: &str, composition: &Composition, found: &Found) -> String {
    let shown: Vec<(String, f64)> = composition
        .percentages()
        .into_iter()
        .filter(|(element, _)| found.is_empty() || found.contains_key(element))
        .collect();
    let join = |value: &dyn Fn(&str, f64) -> f64| {
        shown.iter().map(|(e, calc)| format!("{e}, {:.2}", value(e, *calc))).collect::<Vec<_>>().join("; ")
    };
    let mut line = format!("Anal. Calcd for {formula}: {}.", join(&|_, calc| calc));
    if !found.is_empty() {
        line += &format!(" Found: {}.", join(&|element, _| found[element]));
    }
    line
}

#[derive(Clone, Debug, PartialEq)]
pub struct Solvate {
    pub formula: String,
    pub weight: f64,
    /// Encontrado menos calculado, por elemento.
    pub deltas: Vec<(String, f64)>,
    pub score: f64,
    pub passes: bool,
}

/// Un disolvente de la lista y cuántos pasos de equivalentes lleva.
type Part = (usize, u32);

/// Hidratos y solvatos ordenados por lo bien que explican lo encontrado. Son
/// candidatos: con varios disolventes casi cualquier dato se puede ajustar.
pub fn solvates(
    base: &Composition,
    found: &Found,
    solvents: &[&str],
    max_equivalents: f64,
    step: f64,
    max_components: usize,
    tolerance: f64,
) -> Vec<Solvate> {
    let steps = (max_equivalents / step.max(0.01) + 1e-9).floor() as u32;
    let entries: Vec<(&str, Composition)> =
        solvents.iter().filter_map(|formula| Some((*formula, parse(formula).ok()?))).collect();
    let mut all = Vec::new();
    let mut chosen: Vec<Part> = Vec::new();
    // Recorre las combinaciones en profundidad, sin repetir disolvente.
    fn visit(
        from: usize,
        chosen: &mut Vec<Part>,
        limits: (usize, u32, usize),
        each: &mut dyn FnMut(&[Part]),
    ) {
        each(chosen);
        if chosen.len() == limits.2 {
            return;
        }
        for solvent in from..limits.0 {
            for times in 1..=limits.1 {
                chosen.push((solvent, times));
                visit(solvent + 1, chosen, limits, each);
                chosen.pop();
            }
        }
    }
    visit(0, &mut chosen, (entries.len(), steps, max_components), &mut |parts| {
        let mut composition = base.clone();
        let mut formula = base.formula();
        for (solvent, times) in parts {
            let equivalents = f64::from(*times) * step;
            composition.add_all(&entries[*solvent].1, equivalents);
            formula += &format!("·{}{}", amount(equivalents), entries[*solvent].0);
        }
        let deltas: Vec<(String, f64)> =
            found.iter().map(|(e, value)| (e.clone(), value - composition.percent(e))).collect();
        let square: f64 = deltas.iter().map(|(_, delta)| (delta / tolerance).powi(2)).sum();
        all.push(Solvate {
            formula,
            weight: composition.weight(),
            score: (square / deltas.len().max(1) as f64).sqrt(),
            passes: deltas.iter().all(|(_, delta)| delta.abs() <= tolerance + TINY),
            deltas,
        });
    });
    all.sort_by(|a, b| a.score.total_cmp(&b.score).then(a.weight.total_cmp(&b.weight)));
    all
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn formulas_are_read_like_a_chemist_writes_them() {
        assert_eq!(parse("CuSO4·5H2O").unwrap().formula(), "H10CuO9S");
        assert_eq!(parse("C20H18N4O2 + 0.25 CH3OH").unwrap().formula(), "C20.25H19N4O2.25");
        assert_eq!(parse("Fe(C5H5)2").unwrap().formula(), "C10H10Fe");
        assert!((parse("C6H6").unwrap().weight() - 78.11184).abs() < 1e-9);
        for wrong in ["", "C6H6)", "(C6", "Xx2", "C6H6+", "6", "C0"] {
            assert!(parse(wrong).is_err(), "{wrong}");
        }
    }

    #[test]
    fn a_hydrate_explains_its_own_analysis() {
        let base = parse("C10H12N2O").unwrap();
        let hydrate = parse("C10H12N2O·0.5H2O").unwrap();
        let found: Found =
            hydrate.percentages().into_iter().filter(|(e, _)| ["C", "H", "N"].contains(&&**e)).collect();
        let list = solvates(&base, &found, &["H2O", "CH4O"], 2.0, 0.25, 1, TOLERANCE);
        assert_eq!(list[0].formula, "C10H12N2O·0.5H2O");
        assert!(list[0].passes && list[0].score < 1e-6);
        assert_eq!(list.len(), 17);
        assert!(publication_line("C10H12N2O", &base, &found).contains("Found: C, "));
    }
}
