//! Análisis elemental: composición de una fórmula, porcentajes, comparación con
//! lo encontrado y búsqueda de hidratos y solvatos.

use std::cmp::Ordering;
use std::collections::BTreeMap;

use chemuson_document::{relation, MolGraph, Relation};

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

/// Masa del isótopo más abundante de cada elemento, que es la que mide un
/// espectrómetro de masas de alta resolución. La tabla sale de preguntarle a
/// RDKit átomo por átomo (`tests/masas.rs` la vuelve a comprobar), y llega
/// hasta el lawrencio: de los elementos más pesados no hay masa exacta útil.
const MONOISOTOPIC: &[(&str, f64)] = &[
    ("H", 1.007825),
    ("He", 4.002603),
    ("Li", 7.016005),
    ("Be", 9.012182),
    ("B", 11.009305),
    ("C", 12.000000),
    ("N", 14.003074),
    ("O", 15.994915),
    ("F", 18.998403),
    ("Ne", 19.992440),
    ("Na", 22.989769),
    ("Mg", 23.985042),
    ("Al", 26.981539),
    ("Si", 27.976927),
    ("P", 30.973762),
    ("S", 31.972071),
    ("Cl", 34.968853),
    ("Ar", 39.962383),
    ("K", 38.963707),
    ("Ca", 39.962591),
    ("Sc", 44.955912),
    ("Ti", 47.947946),
    ("V", 50.943959),
    ("Cr", 51.940508),
    ("Mn", 54.938045),
    ("Fe", 55.934937),
    ("Co", 58.933195),
    ("Ni", 57.935343),
    ("Cu", 62.929597),
    ("Zn", 63.929142),
    ("Ga", 68.925574),
    ("Ge", 73.921178),
    ("As", 74.921597),
    ("Se", 79.916521),
    ("Br", 78.918337),
    ("Kr", 83.911507),
    ("Rb", 84.911790),
    ("Sr", 87.905612),
    ("Y", 88.905848),
    ("Zr", 89.904704),
    ("Nb", 92.906378),
    ("Mo", 97.905408),
    ("Tc", 96.906365),
    ("Ru", 101.904349),
    ("Rh", 102.905504),
    ("Pd", 105.903486),
    ("Ag", 106.905097),
    ("Cd", 113.903358),
    ("In", 114.903878),
    ("Sn", 119.902195),
    ("Sb", 120.903816),
    ("Te", 129.906224),
    ("I", 126.904473),
    ("Xe", 131.904154),
    ("Cs", 132.905452),
    ("Ba", 137.905247),
    ("La", 138.906353),
    ("Ce", 139.905439),
    ("Pr", 140.907653),
    ("Nd", 141.907723),
    ("Pm", 144.912749),
    ("Sm", 151.919732),
    ("Eu", 152.921230),
    ("Gd", 157.924104),
    ("Tb", 158.925347),
    ("Dy", 163.929175),
    ("Ho", 164.930322),
    ("Er", 165.930293),
    ("Tm", 168.934213),
    ("Yb", 173.938862),
    ("Lu", 174.940772),
    ("Hf", 179.946550),
    ("Ta", 180.947996),
    ("W", 183.950931),
    ("Re", 186.955753),
    ("Os", 191.961481),
    ("Ir", 192.962926),
    ("Pt", 194.964791),
    ("Au", 196.966569),
    ("Hg", 201.970643),
    ("Tl", 204.974427),
    ("Pb", 207.976652),
    ("Bi", 208.980399),
    ("Po", 208.982430),
    ("At", 209.987148),
    ("Rn", 222.017571),
    ("Fr", 223.019736),
    ("Ra", 226.025403),
    ("Ac", 227.027752),
    ("Th", 232.038055),
    ("Pa", 231.035884),
    ("U", 238.050788),
    ("Np", 236.046570),
    ("Pu", 238.049560),
    ("Am", 241.056829),
    ("Cm", 243.061389),
    ("Bk", 247.070307),
    ("Cf", 249.074853),
    ("Es", 252.082980),
    ("Fm", 257.095105),
    ("Md", 258.098431),
    ("No", 259.101030),
    ("Lr", 262.109630),
];

/// La masa del isótopo más abundante, si se conoce.
pub fn monoisotopic(element: &str) -> Option<f64> {
    MONOISOTOPIC.iter().find(|(symbol, _)| *symbol == element).map(|(_, mass)| *mass)
}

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
pub struct Composition {
    counts: Vec<(String, f64)>,
    /// Los átomos marcados con un isótopo: elemento, cuántos y su masa. Ya están contados en
    /// `counts`; aquí se dice que pesan otra cosa.
    labelled: Vec<(String, f64, f64)>,
}

/// La masa de un electrón, en dalton (CODATA). Es lo que le falta a un catión y le sobra a un
/// anión respecto de la suma de sus átomos.
pub const ELECTRON: f64 = 0.000_548_579_909;

/// Una composición con su carga: lo que RDKit cuenta en una estructura dibujada.
#[derive(Clone, Debug, PartialEq)]
pub struct Species {
    pub composition: Composition,
    pub charge: i32,
}

impl Species {
    /// La de un resumen de [`crate::formats::summary`]. `None` si tiene partes sin definir
    /// —un grupo R, un polímero—: de ésas no hay masa que dar, y cero no es una masa.
    pub fn of_summary(value: &serde_json::Value) -> Option<Species> {
        let mut composition: Composition = value["composition"]
            .as_object()?
            .iter()
            .map(|(element, count)| Some((element.clone(), count.as_f64()?)))
            .collect::<Option<_>>()?;
        for one in value["isotopes"].as_array().into_iter().flatten() {
            let element = one["element"].as_str()?.to_owned();
            composition.labelled.push((element, one["count"].as_f64()?, one["mass"].as_f64()?));
        }
        Some(Species { composition, charge: value["charge"].as_i64()? as i32 })
    }

    /// Las especies que el **documento** ve en un dibujo, un fragmento cada una, contando sus
    /// propios hidrógenos y sin preguntar a RDKit: por eso sirve para contrastarlo. `value` es
    /// el resumen, del que sólo se toma la masa de los isótopos marcados. `None` si hay partes
    /// sin definir.
    pub fn of_drawing(graph: &MolGraph, value: &serde_json::Value) -> Option<Vec<Species>> {
        let graph = &crate::prepare::for_line_notation(graph);
        let mass = |element: &str, isotope: i32| {
            let all = value["isotopes"].as_array()?;
            let found = all.iter().find(|one| one["element"] == element && one["isotope"] == isotope)?;
            found["mass"].as_f64()
        };
        let mut out = Vec::new();
        for part in graph.components() {
            let mut one = Species { composition: Composition::default(), charge: 0 };
            for atom in part.iter().filter_map(|id| graph.atom(*id)) {
                weight(&atom.element)?;
                one.composition.add(&atom.element, 1.0);
                let hydrogens = graph.total_hydrogens(atom.id);
                if hydrogens > 0 {
                    one.composition.add("H", f64::from(hydrogens));
                }
                if let Some(isotope) = atom.isotope {
                    let mass = mass(&atom.element, isotope)?;
                    one.composition.labelled.push((atom.element.clone(), 1.0, mass));
                }
                one.charge += atom.charge;
            }
            out.push(one);
        }
        Some(out)
    }

    /// Todas juntas.
    pub fn together(all: &[Species]) -> Species {
        let mut out = Species { composition: Composition::default(), charge: 0 };
        for one in all {
            out.composition.add_all(&one.composition, 1.0);
            out.composition.labelled.extend(one.composition.labelled.iter().cloned());
            out.charge += one.charge;
        }
        out
    }

    /// La fórmula de una sustancia de varias piezas: los iones juntos, y detrás cada molécula neutra con
    /// cuántas hay, el agua la última: `C2H3NaO2·3H2O`. Es la del dibujo reducida a la menor proporción.
    pub fn adduct_formula(all: &[Species]) -> String {
        fn gcd(a: usize, b: usize) -> usize {
            if b == 0 {
                a
            } else {
                gcd(b, a % b)
            }
        }
        let mut counts: Vec<(String, usize)> = Vec::new();
        for one in all {
            let text = one.formula();
            match counts.iter_mut().find(|(known, _)| *known == text) {
                Some((_, count)) => *count += 1,
                None => counts.push((text, 1)),
            }
        }
        let ions: Vec<&Species> = all.iter().filter(|one| one.charge != 0).collect();
        let ionic = |text: &str| ions.iter().any(|one| one.formula() == text);
        let units = counts.iter().filter(|(text, _)| ionic(text)).fold(0, |all, (_, n)| gcd(*n, all));
        let mut parts: Vec<(String, usize)> = Vec::new();
        if units > 0 {
            let mut salt = Species { composition: Composition::default(), charge: 0 };
            for one in &ions {
                salt.composition.add_all(&one.composition, 1.0 / units as f64);
                salt.charge += one.charge;
            }
            salt.charge /= units as i32;
            parts.push((salt.formula(), units));
        }
        let mut guests: Vec<(String, usize)> = counts.into_iter().filter(|(text, _)| !ionic(text)).collect();
        guests.sort_by_key(|(text, _)| (text == "H2O", !text.starts_with('C'), text.clone()));
        parts.extend(guests);
        let common = parts.iter().fold(0, |all, (_, n)| gcd(*n, all)).max(1);
        let told = |(text, count): &(String, usize)| match count / common {
            1 => text.clone(),
            many => format!("{many}{text}"),
        };
        parts.iter().map(told).collect::<Vec<_>>().join("·")
    }

    /// La fórmula de Hill con la carga detrás: `C2H3O2-`, `Ca+2`.
    pub fn formula(&self) -> String {
        let sign = if self.charge > 0 { "+" } else { "-" };
        let charge = match self.charge.abs() {
            0 => String::new(),
            1 => sign.to_owned(),
            many => format!("{sign}{many}"),
        };
        self.composition.formula() + &charge
    }

    /// La masa monoisotópica de la especie tal como está: a un ion se le descuentan los electrones
    /// que le faltan. `None` si no es discreta o si de algún elemento no se sabe.
    pub fn monoisotopic(&self) -> Option<f64> {
        let (atoms, missing) = self.composition.monoisotopic_weight();
        let known = missing.is_empty() && self.composition.is_discrete();
        known.then(|| atoms - f64::from(self.charge) * ELECTRON)
    }

    /// La masa del ion y su m/z. **Sólo un ion tiene m/z**: de una molécula neutra no se da,
    /// porque depende de cómo se ionice.
    pub fn ion(&self) -> Option<(f64, f64)> {
        let mass = self.monoisotopic().filter(|_| self.charge != 0)?;
        Some((mass, mass / f64::from(self.charge.abs())))
    }

    /// Cuántos electrones tiene. `None` si la composición no es de una especie discreta.
    pub fn electrons(&self) -> Option<i64> {
        let mut total = -i64::from(self.charge);
        for (element, count) in self.composition.iter() {
            let z = chemuson_document::elements::atomic_number(element)?;
            total += i64::from(z) * count.round() as i64;
        }
        self.composition.is_discrete().then_some(total)
    }
}

/// El patrón isotópico de un resumen, diciendo **de qué** es: masas de lo dibujado, o m/z de un ion.
#[derive(Clone, Debug, PartialEq)]
pub struct Pattern {
    /// La fórmula de lo que se ve, con su carga.
    pub species: String,
    pub charge: i32,
    /// Si son m/z. Hace falta una sola pieza y con carga.
    pub mz: bool,
    /// Masa en dalton, o m/z, y tanto por ciento del más alto.
    pub peaks: Vec<(f64, f64)>,
}

impl Pattern {
    pub fn of_summary(value: &serde_json::Value) -> Option<Pattern> {
        let charge = value["charge"].as_i64()? as i32;
        let mz = charge != 0 && value["pieces"].as_u64() == Some(1);
        let key = if mz { "mz" } else { "mass" };
        let peaks = value["peaks"].as_array()?.iter();
        Some(Pattern {
            species: Species::of_summary(value)?.formula(),
            charge,
            mz,
            peaks: peaks.filter_map(|one| Some((one[key].as_f64()?, one["percent"].as_f64()?))).collect(),
        })
    }

    /// De qué es, para ponerlo al lado de los números: «C2H3O2-, ion dibujado, z = −1».
    pub fn about(&self) -> String {
        match self.mz {
            true => format!("{}, ion dibujado, sin aducto, z = {:+}", self.species, self.charge),
            false => self.species.clone(),
        }
    }
}

/// Una parte del dibujo que se pesa junta, según lo que su autor ha declarado.
#[derive(Clone, Debug)]
pub struct Substance {
    pub kind: Option<relation::Kind>,
    pub pieces: usize,
    /// Cada pieza. `None` si alguna tiene partes sin definir.
    pub species: Option<Vec<Species>>,
}

impl Substance {
    /// La de un aducto lleva puntos; sin declarar que es uno, sólo se suman los átomos.
    pub fn formula(&self) -> Option<String> {
        let all = self.species.as_deref()?;
        let one = self.kind.is_some_and(relation::Kind::is_one);
        Some(if one { Species::adduct_formula(all) } else { Species::together(all).formula() })
    }
}

/// Las partes del dibujo según lo declarado, y cuántas declaraciones ya no valen. `value` es el resumen.
pub fn related(
    graph: &MolGraph,
    relations: &[Relation],
    value: &serde_json::Value,
) -> (Vec<Substance>, usize) {
    let (groups, stale) = relation::groups(graph, relations);
    let weigh = |group: relation::Group| {
        let species = Species::of_drawing(&graph.only(&group.atoms()), value);
        Substance { kind: group.kind, pieces: group.pieces.len(), species }
    };
    (groups.into_iter().map(weigh).collect(), stale)
}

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
        self.counts.iter().map(|(element, count)| (element.as_str(), *count))
    }

    fn add(&mut self, element: &str, count: f64) {
        match self.counts.iter_mut().find(|(symbol, _)| symbol == element) {
            Some(entry) => entry.1 += count,
            None => {
                self.counts.push((element.to_owned(), count));
                self.counts.sort_by(|a, b| hill(&a.0, &b.0));
            }
        }
    }

    fn add_all(&mut self, other: &Composition, times: f64) {
        other.iter().for_each(|(element, count)| self.add(element, count * times));
    }

    /// Lo que los isótopos marcados de un elemento pesan de más respecto de `usual`.
    fn extra(&self, element: &str, usual: impl Fn(&str) -> Option<f64>) -> f64 {
        let marked = self.labelled.iter().filter(|(symbol, ..)| symbol == element);
        marked.filter_map(|(symbol, count, mass)| Some(count * (mass - usual(symbol)?))).sum()
    }

    /// Lo que pone un elemento en la masa molar, con sus isótopos marcados.
    fn share(&self, element: &str, count: f64) -> Option<f64> {
        Some(weight(element)? * count + self.extra(element, weight))
    }

    /// Peso molecular medio. Un átomo marcado con un isótopo pesa lo que ese isótopo.
    pub fn weight(&self) -> f64 {
        self.iter().filter_map(|(element, count)| self.share(element, count)).sum()
    }

    /// Si esto describe **una especie molecular discreta**: cada elemento en
    /// número entero de átomos.
    ///
    /// Un hemihidrato —`C20H18N4O2·0.5H2O`— no lo es: describe la
    /// composición media de un sólido en el que por cada dos moléculas hay
    /// una de agua. Esa composición media tiene masa molar, que es lo que
    /// pesa una muestra, pero **no tiene masa monoisotópica**, porque no hay
    /// ninguna molécula con medio oxígeno que pueda aparecer en un espectro.
    pub fn is_discrete(&self) -> bool {
        self.iter().all(|(_, count)| (count - count.round()).abs() <= TINY)
    }

    /// Masa del isótopo más abundante de cada elemento, la que se compara con
    /// un espectro de alta resolución. Devuelve también los elementos de los
    /// que no se tiene esa masa, para no dar un número a medias por bueno.
    pub fn monoisotopic_weight(&self) -> (f64, Vec<String>) {
        let mut total = 0.0;
        let mut missing = Vec::new();
        for (element, amount) in self.iter() {
            match monoisotopic(element) {
                Some(mass) => total += mass * amount + self.extra(element, monoisotopic),
                None => missing.push(element.to_owned()),
            }
        }
        (total, missing)
    }

    pub fn percentages(&self) -> Vec<(String, f64)> {
        let total = self.weight();
        self.iter()
            .filter_map(|(element, count)| {
                Some((element.to_owned(), self.share(element, count)? / total * 100.0))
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

/// La cantidad de un elemento o unos equivalentes, sin ceros de adorno.
pub fn amount(value: f64) -> String {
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
    /// **Índice de desviación normalizada**, no un chi cuadrado:
    ///
    /// ```text
    /// D = √( Σ (δᵢ / tolerancia)² / (n − k) )
    /// ```
    ///
    /// con δᵢ la diferencia encontrado − calculado de cada elemento, n los
    /// elementos medidos y k los equivalentes ajustados. D = 1 quiere decir
    /// que las diferencias son, en conjunto, del tamaño de la tolerancia;
    /// menos de 1, que el candidato queda dentro de ella.
    ///
    /// La tolerancia es **editorial** —lo que una revista admite, ±0,40
    /// puntos por omisión—, no la desviación típica de la medida. Por eso
    /// esto no es un χ² y de aquí no sale ninguna probabilidad: no se puede
    /// decir «este candidato tiene un 95 % de ser el bueno». Para un χ² de
    /// verdad harían falta las incertidumbres experimentales de cada
    /// porcentaje, que un análisis elemental corriente no da. Lo que sí dice
    /// D es cuál de los candidatos se aparta menos, y en qué medida respecto
    /// de lo que se considera admisible.
    pub deviation: f64,
    pub passes: bool,
    /// Cuántos disolventes lleva: cada uno es un parámetro que se ajusta.
    pub components: usize,
    /// Hay más datos que parámetros, así que el ajuste se puede juzgar. Con
    /// tantos disolventes como elementos medidos cualquier dato encaja, y eso
    /// no es una prueba de nada.
    pub decidable: bool,
    /// Otro candidato de la lista da los mismos porcentajes: el análisis
    /// elemental no puede distinguirlos.
    pub twin: Option<String>,
}

/// Un disolvente de la lista y cuántos pasos de equivalentes lleva.
type Part = (usize, u32);

/// Cómo se busca un hidrato o un solvato: con qué disolventes, hasta cuántos
/// equivalentes, de cuánto en cuánto, cuántos disolventes a la vez y con qué
/// tolerancia se juzga cada diferencia.
#[derive(Clone, Debug)]
pub struct Search {
    pub solvents: Vec<String>,
    pub equivalents: f64,
    pub step: f64,
    pub components: usize,
    pub tolerance: f64,
}

impl Default for Search {
    fn default() -> Self {
        Search { solvents: Vec::new(), equivalents: 2.0, step: 0.25, components: 1, tolerance: TOLERANCE }
    }
}

/// Cuántas combinaciones tendría que probar una búsqueda. Se calcula
/// **antes** de probar ninguna: con doce equivalentes, pasos de 0,05 y tres
/// disolventes a la vez, cinco candidatos dan más de ciento treinta millones
/// de combinaciones, y eso ni se empieza.
pub fn combinations(how: &Search, solvents: usize) -> u128 {
    let steps = u128::from((how.equivalents / how.step.max(0.01) + 1e-9).floor().max(0.0) as u64);
    let most = how.components.min(solvents);
    let mut total: u128 = 0;
    // Σ_{k=1..c} C(s,k) · pasos^k, con tope para no desbordar al contarlas.
    let mut choose: u128 = 1;
    for k in 1..=most {
        choose = choose.saturating_mul((solvents - k + 1) as u128) / k as u128;
        total = total.saturating_add(choose.saturating_mul(steps.saturating_pow(k as u32)));
        if total >= LIMIT_COMBINATIONS * 1000 {
            return total;
        }
    }
    total
}

/// Más combinaciones que esto no se prueban: se avisa y se pide acotar la
/// búsqueda. Un millón se recorre en menos de un segundo en un equipo
/// modesto; cien millones no se recorren.
pub const LIMIT_COMBINATIONS: u128 = 1_000_000;

/// Cuántos candidatos se conservan mientras se busca. Pasado el doble, la
/// lista se poda y se queda con los mejores: así la memoria no crece con el
/// tamaño de la búsqueda, sólo con este número.
pub const KEPT: usize = 200;

/// Por qué se paró una búsqueda.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stop {
    /// Habría que probar demasiadas combinaciones: no se probó ninguna.
    TooMany,
    /// Quien buscaba la paró.
    Cancelled,
}

/// Lo que devuelve una búsqueda: los candidatos y qué pasó al buscarlos.
#[derive(Clone, Debug, Default)]
pub struct Hunt {
    pub candidates: Vec<Solvate>,
    /// La composición **sin solvatar**, siempre, aunque no esté entre los
    /// mejores candidatos. Es la que se dibujó, y quien analiza tiene que
    /// poder compararla con lo que midió aunque el ajuste la deje abajo.
    pub base: Option<Solvate>,
    /// Las que había que probar, contadas antes de empezar.
    pub combinations: u128,
    /// Las que se probaron de verdad.
    pub tried: u64,
    pub stopped: Option<Stop>,
}

impl Hunt {
    /// Lo que hay que decirle a quien buscaba, si hay algo que decirle.
    pub fn warning(&self) -> Option<String> {
        match self.stopped {
            Some(Stop::TooMany) => Some(format!(
                "Son demasiadas combinaciones ({}): no se ha probado ninguna.                  Sube el paso, baja los equivalentes o quita disolventes.",
                big(self.combinations)
            )),
            Some(Stop::Cancelled) => Some("Búsqueda cancelada.".to_owned()),
            None if self.candidates.len() == KEPT => {
                Some(format!("Se han probado {} combinaciones y se enseñan las mejores.", big(self.tried.into())))
            }
            None => None,
        }
    }
}

/// Un número grande escrito como se dice.
fn big(value: u128) -> String {
    match value {
        0..=9_999 => value.to_string(),
        10_000..=999_999 => format!("{} mil", value / 1_000),
        1_000_000..=999_999_999 => format!("{} millones", value / 1_000_000),
        _ => format!("{} mil millones", value / 1_000_000_000),
    }
}

/// Hidratos y solvatos ordenados por lo bien que explican lo encontrado. Son
/// candidatos: con varios disolventes casi cualquier dato se puede ajustar.
pub fn solvates(
    base: &Composition,
    found: &Found,
    how: &Search,
    cancel: &crate::client::Cancel,
) -> Vec<Solvate> {
    hunt(base, found, how, cancel).candidates
}

/// La misma búsqueda, contando lo que ha pasado: cuántas combinaciones había,
/// cuántas se probaron y por qué se paró, si se paró.
pub fn hunt(base: &Composition, found: &Found, how: &Search, cancel: &crate::client::Cancel) -> Hunt {
    let (step, tolerance) = (how.step, how.tolerance);
    let max_components = how.components;
    let steps = (how.equivalents / step.max(0.01) + 1e-9).floor() as u32;
    let entries: Vec<(&str, Composition)> =
        how.solvents.iter().filter_map(|formula| Some((&**formula, parse(formula).ok()?))).collect();
    // Antes de probar nada, cuántas habría. Una búsqueda que no cabe no se
    // empieza: ni se reserva memoria ni se deja al equipo pensando.
    let mut out = Hunt { combinations: combinations(how, entries.len()), ..Hunt::default() };
    if out.combinations > LIMIT_COMBINATIONS {
        out.stopped = Some(Stop::TooMany);
        return out;
    }
    let mut all: Vec<Solvate> = Vec::new();
    let mut chosen: Vec<Part> = Vec::new();
    // Recorre las combinaciones en profundidad, sin repetir disolvente.
    // Devuelve si hay que seguir: cancelar corta la recursión de verdad, no
    // se queda recorriendo el resto sin hacer nada.
    fn visit(
        from: usize,
        chosen: &mut Vec<Part>,
        limits: (usize, u32, usize),
        each: &mut dyn FnMut(&[Part]) -> bool,
    ) -> bool {
        if !each(chosen) {
            return false;
        }
        if chosen.len() == limits.2 {
            return true;
        }
        for solvent in from..limits.0 {
            for times in 1..=limits.1 {
                chosen.push((solvent, times));
                let more = visit(solvent + 1, chosen, limits, each);
                chosen.pop();
                if !more {
                    return false;
                }
            }
        }
        true
    }
    let mut tried: u64 = 0;
    let mut cancelled = false;
    let mut unsolvated: Option<Solvate> = None;
    visit(0, &mut chosen, (entries.len(), steps, max_components), &mut |parts| {
        if cancel.is_cancelled() {
            cancelled = true;
            return false;
        }
        tried += 1;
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
        // Grados de libertad: los elementos medidos menos los equivalentes que
        // se han dejado libres. Así un modelo con más disolventes no gana por
        // tener más de donde agarrarse: tiene que explicar bastante mejor.
        let free = deltas.len() as f64 - parts.len() as f64;
        all.push(Solvate {
            formula,
            weight: composition.weight(),
            deviation: if free > 0.0 { (square / free).sqrt() } else { f64::INFINITY },
            passes: deltas.iter().all(|(_, delta)| delta.abs() <= tolerance + TINY),
            components: parts.len(),
            decidable: free > 0.0,
            twin: None,
            deltas,
        });
        if parts.is_empty() {
            unsolvated = all.last().cloned();
        }
        // La lista no crece con la búsqueda: pasado el doble de lo que se
        // conserva, se ordena y se queda con los mejores.
        if all.len() >= KEPT * 2 {
            sort_candidates(&mut all);
            all.truncate(KEPT);
        }
        true
    });
    out.tried = tried;
    if cancelled {
        out.stopped = Some(Stop::Cancelled);
    }
    sort_candidates(&mut all);
    all.truncate(KEPT);
    // Dos composiciones que dan los mismos porcentajes no las separa un
    // análisis elemental, por mucho que una salga antes en la lista. El
    // umbral es la tolerancia en vigor: lo que el método no resuelve, no lo
    // resuelve. Sobre la lista ya acotada, esto son como mucho KEPT²
    // comparaciones.
    for i in 0..all.len() {
        let twin = all[..i].iter().find(|other| {
            other.deltas.iter().zip(&all[i].deltas).all(|((_, a), (_, b))| (a - b).abs() < tolerance)
        });
        all[i].twin = twin.map(|other| other.formula.clone());
    }
    out.candidates = all;
    out.base = unsolvated;
    out
}

fn sort_candidates(all: &mut [Solvate]) {
    all.sort_by(|a, b| {
        b.decidable
            .cmp(&a.decidable)
            .then(a.deviation.total_cmp(&b.deviation))
            .then(a.components.cmp(&b.components))
            .then(a.weight.total_cmp(&b.weight))
            .then(a.formula.cmp(&b.formula))
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    fn formulas(list: &[&str]) -> Vec<String> {
        list.iter().map(|f| (*f).to_owned()).collect()
    }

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
    fn the_unsolvated_composition_is_always_kept() {
        // Lo que pidió el propietario: aunque el ajuste la deje abajo, la
        // composición sin solvatar tiene que seguir a la vista.
        let base = parse("C20H18N4O2").expect("la base");
        // Unos porcentajes que encajan con un hidrato, no con la base.
        let hydrated = parse("C20H18N4O2·2H2O").expect("el hidrato");
        let found: Found = hydrated.percentages().into_iter().filter(|(element, _)| element != "O").collect();
        let how = Search { solvents: formulas(&["H2O"]), ..Search::default() };
        let out = hunt(&base, &found, &how, &crate::client::Cancel::new());
        let kept = out.base.expect("la composición sin solvatar sigue ahí");
        assert_eq!(kept.formula, base.formula(), "y es la base, sin aductos");
        assert_eq!(kept.components, 0);
        assert!(
            out.candidates.first().is_some_and(|best| best.formula != kept.formula),
            "en este caso el mejor candidato es un hidrato, no la base"
        );
    }

    #[test]
    fn a_fractional_solvate_has_no_monoisotopic_mass() {
        // Una molécula discreta sí la tiene.
        let discrete = parse("C6H12O6").expect("glucosa");
        assert!(discrete.is_discrete());
        assert!((discrete.monoisotopic_weight().0 - 180.0634).abs() < 1e-3);
        // Un hemihidrato no es una molécula: es la composición media de un
        // sólido, y ningún espectro ve medio oxígeno.
        let half = parse("C20H18N4O2·0.5H2O").expect("el hemihidrato");
        assert!(!half.is_discrete());
        // Y la masa molar sigue teniendo sentido, porque eso sí se pesa.
        assert!(half.weight() > 0.0);
    }

    #[test]
    fn a_fit_with_more_solvents_does_not_win_for_being_looser() {
        // Un hemihidrato limpio frente a mezclas de dos disolventes que
        // también cuadran: con tres elementos medidos y dos equivalentes
        // libres no queda nada que comprobar, así que esas van detrás.
        let base = parse("C10H12N2O").unwrap();
        let hydrate = parse("C10H12N2O·0.5H2O").unwrap();
        let found: Found =
            hydrate.percentages().into_iter().filter(|(e, _)| ["C", "H", "N"].contains(&&**e)).collect();
        let how = Search {
            solvents: formulas(&["H2O", "CH4O", "C2H6O"]),
            step: 0.5,
            components: 3,
            ..Search::default()
        };
        let list = solvates(&base, &found, &how, &Default::default());
        assert_eq!(list[0].formula, "C10H12N2O·0.5H2O");
        assert_eq!(list[0].components, 1);
        assert!(list[0].decidable && list[0].twin.is_none());
        let undecidable = list.iter().filter(|s| !s.decidable).count();
        assert!(undecidable > 0, "con tres disolventes y tres elementos no hay nada que juzgar");
        assert!(list.iter().position(|s| !s.decidable).unwrap() > 0, "van al final");
    }

    #[test]
    fn two_compositions_that_look_alike_are_said_to_look_alike() {
        // El análisis elemental no separa lo que da los mismos porcentajes.
        let base = parse("C60H60").unwrap();
        let found: Found = parse("C60H60·H2O").unwrap().percentages().into_iter().collect();
        // Pasos de 0,02 equivalentes sobre una molécula grande: entre un
        // candidato y el siguiente no hay ni medio punto de porcentaje.
        let how = Search { solvents: formulas(&["H2O"]), equivalents: 0.2, step: 0.02, ..Search::default() };
        let list = solvates(&base, &found, &how, &Default::default());
        let near: Vec<&Solvate> = list.iter().filter(|s| s.twin.is_some()).collect();
        assert!(!near.is_empty(), "alguna composición tiene que parecerse a otra");
        assert!(near.iter().all(|s| s.twin.as_deref() != Some(&*s.formula)));
    }

    #[test]
    fn the_search_stops_when_it_is_told_to() {
        let base = parse("C10H12N2O").unwrap();
        let found: Found = base.percentages().into_iter().collect();
        let cancel = crate::client::Cancel::new();
        cancel.cancel();
        let how = Search {
            solvents: formulas(&["H2O", "CH4O"]),
            equivalents: 4.0,
            components: 2,
            ..Search::default()
        };
        let list = solvates(&base, &found, &how, &cancel);
        assert!(list.is_empty(), "no debería haber mirado ni un candidato");
    }

    /// Una búsqueda que no cabe no se empieza: se cuenta antes y se dice.
    #[test]
    fn an_impossible_search_is_counted_before_it_is_run() {
        let base = parse("C10H12N2O").unwrap();
        let found: Found = base.percentages().into_iter().collect();
        // Doce equivalentes, pasos de 0,05 y tres disolventes a la vez sobre
        // cinco: ciento treinta y ocho millones de combinaciones.
        let how = Search {
            solvents: formulas(&["H2O", "CH4O", "C2H6O", "C3H6O", "C2H3N"]),
            equivalents: 12.0,
            step: 0.05,
            components: 3,
            ..Search::default()
        };
        // 5·240 + 10·240² + 10·240³ = 138 817 200.
        assert_eq!(combinations(&how, 5), 138_817_200, "el recuento previo");
        let started = std::time::Instant::now();
        let out = hunt(&base, &found, &how, &Default::default());
        assert_eq!(out.stopped, Some(Stop::TooMany));
        assert_eq!(out.tried, 0, "no se probó ninguna");
        assert!(out.candidates.is_empty(), "ni se reservó memoria para ellas");
        assert!(started.elapsed().as_millis() < 200, "y se contestó enseguida");
        let warning = out.warning().expect("tiene que avisar");
        assert!(warning.contains("millones") && warning.contains("paso"), "{warning}");
    }

    /// Una búsqueda grande pero posible no se queda con todo en memoria.
    #[test]
    fn a_big_search_keeps_only_the_best_candidates() {
        let base = parse("C10H12N2O").unwrap();
        let found: Found = base.percentages().into_iter().collect();
        let how = Search {
            solvents: formulas(&["H2O", "CH4O", "C2H6O"]),
            equivalents: 6.0,
            step: 0.25,
            components: 3,
            ..Search::default()
        };
        let out = hunt(&base, &found, &how, &Default::default());
        assert_eq!(out.stopped, None);
        assert!(out.tried > 10_000, "se probaron muchas: {}", out.tried);
        assert_eq!(out.candidates.len(), KEPT, "pero se guardan las mejores y nada más");
        // El mejor sigue siendo el que explica el dato: la poda no se lleva
        // por delante al bueno.
        assert_eq!(out.candidates[0].formula, base.formula());
        assert!(out.candidates[0].deviation < 1e-9);
        // Y el aviso dice que se enseñan las mejores.
        assert!(out.warning().unwrap().contains("mejores"));
    }

    /// Cancelar corta la recursión, no la deja dando vueltas en balde.
    #[test]
    fn cancelling_really_stops_the_walk() {
        let base = parse("C10H12N2O").unwrap();
        let found: Found = base.percentages().into_iter().collect();
        let how = Search {
            solvents: formulas(&["H2O", "CH4O", "C2H6O"]),
            equivalents: 6.0,
            step: 0.25,
            components: 3,
            ..Search::default()
        };
        let cancel = crate::client::Cancel::new();
        cancel.cancel();
        let started = std::time::Instant::now();
        let out = hunt(&base, &found, &how, &cancel);
        assert_eq!(out.stopped, Some(Stop::Cancelled));
        assert_eq!(out.tried, 0);
        assert!(started.elapsed().as_millis() < 100, "no siguió recorriendo nada");
    }

    /// El índice de desviación es lo que dice ser: la media cuadrática de
    /// las diferencias medidas en tolerancias, no un chi cuadrado.
    #[test]
    fn the_deviation_index_is_what_it_says_it_is() {
        let base = parse("C10H12N2O").unwrap();
        // Un dato exacto da cero; uno desviado justo una tolerancia en cada
        // elemento da uno, sea cual sea la tolerancia.
        let exact: Found = base.percentages().into_iter().collect();
        let how = Search { solvents: formulas(&["H2O"]), equivalents: 0.0, ..Search::default() };
        let out = hunt(&base, &exact, &how, &Default::default());
        assert!(out.candidates[0].deviation < 1e-12);
        for tolerance in [0.2, 0.4, 1.0] {
            let off: Found = base.percentages().into_iter().map(|(e, v)| (e, v + tolerance)).collect();
            let how = Search { tolerance, ..how.clone() };
            let out = hunt(&base, &off, &how, &Default::default());
            let d = out.candidates[0].deviation;
            assert!((d - 1.0).abs() < 1e-9, "tolerancia {tolerance}: {d}");
            assert!(out.candidates[0].passes, "justo en el borde, pasa");
        }
    }

    #[test]
    fn the_formula_of_an_adduct_keeps_its_pieces() {
        let one = |formula: &str, charge: i32| Species { composition: parse(formula).unwrap(), charge };
        let acetate = [one("Na", 1), one("C2H3O2", -1), one("H2O", 0), one("H2O", 0), one("H2O", 0)];
        assert_eq!(Species::adduct_formula(&acetate), "C2H3NaO2·3H2O");
        // Dos sales y diez aguas son la misma sustancia que una y cinco.
        let blue = [one("Cu", 2), one("O4S", -2)];
        let twice: Vec<Species> =
            blue.iter().chain(&blue).cloned().chain((0..10).map(|_| one("H2O", 0))).collect();
        assert_eq!(Species::adduct_formula(&twice), "CuO4S·5H2O");
        let pair = [one("HCl", 0), one("CH5N", 0)];
        assert_eq!(Species::adduct_formula(&pair), "CH5N·HCl");
        let hemi = [one("C6H6", 0), one("H2O", 0), one("C6H6", 0)];
        assert_eq!(Species::adduct_formula(&hemi), "2C6H6·H2O");
        // Y se vuelve a leer con la misma masa.
        let read = parse("C2H3NaO2·3H2O").unwrap();
        assert!((read.weight() - Species::together(&acetate).composition.weight()).abs() < 1e-9);
    }

    #[test]
    fn a_hydrate_explains_its_own_analysis() {
        let base = parse("C10H12N2O").unwrap();
        let hydrate = parse("C10H12N2O·0.5H2O").unwrap();
        let found: Found =
            hydrate.percentages().into_iter().filter(|(e, _)| ["C", "H", "N"].contains(&&**e)).collect();
        let how = Search { solvents: formulas(&["H2O", "CH4O"]), ..Search::default() };
        let list = solvates(&base, &found, &how, &Default::default());
        assert_eq!(list[0].formula, "C10H12N2O·0.5H2O");
        assert!(list[0].passes && list[0].deviation < 1e-6);
        assert_eq!(list.len(), 17);
        assert!(publication_line("C10H12N2O", &base, &found).contains("Found: C, "));
    }
}
