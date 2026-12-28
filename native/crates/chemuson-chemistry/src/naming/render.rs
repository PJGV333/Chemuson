//! Composición del nombre y criterio para elegir la numeración.

use std::collections::BTreeMap;

use super::substituents;
use super::view::{Named, Unsupported, View};

/// Sustituyente y su posición.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Sub {
    pub name: String,
    pub locant: usize,
}

impl Sub {
    pub fn new(name: impl Into<String>, locant: usize) -> Self {
        Self { name: name.into(), locant }
    }
}

/// Entre dos numeraciones gana la de clave menor.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct Key {
    primary: Vec<usize>,
    secondary: Vec<usize>,
    /// Posiciones de todos los sustituyentes; la versión en Python las omitía.
    together: Vec<usize>,
    alphabetical: Vec<(String, usize)>,
}

impl Key {
    pub fn new(view: &View, mut primary: Vec<usize>, mut secondary: Vec<usize>, subs: &[Sub]) -> Self {
        primary.sort_unstable();
        secondary.sort_unstable();
        let mut alphabetical: Vec<_> = subs.iter().map(|sub| (sub.name.clone(), sub.locant)).collect();
        alphabetical.sort();
        let mut together = Vec::new();
        if !view.legacy {
            alphabetical.sort_by_key(|(name, locant)| (initial(name).to_owned(), *locant));
            together.extend(subs.iter().map(|sub| sub.locant));
            together.sort_unstable();
        }
        Self { primary, secondary, together, alphabetical }
    }

    /// Manda la posición de los sustituyentes.
    pub fn by_locants(view: &View, subs: &[Sub]) -> Self {
        Self::new(view, subs.iter().map(|sub| sub.locant).collect(), Vec::new(), subs)
    }
}

/// Lo que cuenta al ordenar: `tert-butyl` va en la be.
fn initial(name: &str) -> &str {
    name.trim_start_matches("sec-").trim_start_matches("tert-")
}

pub fn multiplier(count: usize) -> Named<&'static str> {
    const NAMES: [&str; 9] = ["di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca"];
    count.checked_sub(2).and_then(|i| NAMES.get(i)).copied().ok_or(Unsupported)
}

/// Átomos distintos del hidrógeno que describe el nombre de un sustituyente.
fn size(name: &str) -> Option<usize> {
    let alkyl = |name: &str| (1..=20).find(|n| substituents::alkyl(*n) == Some(name));
    let alkane = |stem: &str| (1..=20).find(|n| alkyl(&format!("{stem}yl")) == Some(*n));
    if let Some(length) = alkyl(name) {
        return Some(length);
    }
    // Los unidos por doble o triple enlace cuentan como su alquilo.
    for (ending, instead) in [("ylidene", "yl"), ("ylidyne", "yl")] {
        if let Some(stem) = name.strip_suffix(ending) {
            return alkyl(&format!("{stem}{instead}")).or_else(|| size(&format!("{stem}{instead}")));
        }
    }
    Some(match name {
        "fluoro" | "chloro" | "bromo" | "iodo" | "hydroxy" | "amino" | "mercapto" | "oxo" | "oxyl" => 1,
        "deuterio" | "tritio" => 0,
        "cyano" => 2,
        "nitro" | "azido" | "isopropyl" | "formyloxy" | "carboxy" => 3,
        "sulfo" | "acetoxy" => 4,
        "isoamyl" | "neopentyl" | "propionyloxy" => 5,
        "phenyl" | "cyclohexyl" | "butyryloxy" => 6,
        "benzyl" | "valeryloxy" => 7,
        "benzoyloxy" => 9,
        _ if name.starts_with('(') => 0,
        _ => {
            let bare = name.trim_start_matches("sec-").trim_start_matches("tert-").trim_start_matches("iso");
            if let Some(length) = alkyl(bare) {
                length
            } else if let Some(stem) = name.strip_suffix("sulfonyl") {
                alkyl(stem)? + 3
            } else if let Some(stem) = name.strip_suffix("sulfinyl") {
                alkyl(stem)? + 2
            } else if let Some(stem) = name.strip_suffix("anoyloxy") {
                alkane(stem)? + 2
            } else if let Some(stem) = name.strip_suffix("oxy") {
                alkane(stem)? + 1
            } else if name.ends_with("methyl") {
                2
            } else {
                return None;
            }
        }
    })
}

/// Cuándo se escriben los localizadores de los sustituyentes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Show {
    /// Siempre: `1-chloroethane`.
    Always,
    /// Sólo si hacen falta: `chlorobenzene`, pero `1,2-dichlorobenzene`.
    WhenNeeded,
    /// Nunca, porque la estructura principal tiene una sola posición:
    /// `nitromethane`, `dichloromethane`.
    Never,
}

impl From<bool> for Show {
    fn from(always: bool) -> Self {
        if always {
            Self::Always
        } else {
            Self::WhenNeeded
        }
    }
}

/// Compone el nombre. Si no describe todos los átomos, lo anota como vago;
/// `parent_size` son los que cuentan la estructura principal y su sufijo.
pub fn render(
    view: &View,
    subs: &[Sub],
    (parent, parent_size): (&str, usize),
    locants_when: impl Into<Show>,
    stereo: &[String],
) -> Named<String> {
    let locants_when = locants_when.into();
    let total: Option<usize> = subs.iter().map(|sub| size(&sub.name)).sum();
    if total.map(|n| n + parent_size) != Some(view.atoms().filter(|atom| !view.is(*atom, "H")).count()) {
        view.vaguely(());
    }
    let mut tokens: Vec<&String> = stereo.iter().collect();
    tokens.sort_by_key(|token| stereo_key(token));
    let tokens: Vec<&str> = tokens.into_iter().map(String::as_str).collect();
    let prefix = if tokens.is_empty() { String::new() } else { format!("({})-", tokens.join(",")) };
    let mut groups: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
    for sub in subs {
        groups.entry(&sub.name).or_default().push(sub.locant);
    }
    let alone = groups.len() == 1;
    let mut blocks = Vec::new();
    let mut groups: Vec<(&str, Vec<usize>)> = groups.into_iter().collect();
    if !view.legacy {
        groups.sort_by_key(|(name, _)| initial(name));
    }
    for (name, mut locants) in groups {
        locants.sort_unstable();
        blocks.push(match locants.as_slice() {
            [_] if locants_when == Show::Never => name.to_owned(),
            many if locants_when == Show::Never => format!("{}{name}", multiplier(many.len())?),
            [1] if alone && locants_when == Show::WhenNeeded => name.to_owned(),
            [one] => format!("{one}-{name}"),
            many => {
                let places: Vec<String> = many.iter().map(usize::to_string).collect();
                format!("{}-{}{name}", places.join(","), multiplier(many.len())?)
            }
        });
    }
    // Sin localizadores no hay nada que separar: «bromochloromethane».
    let glue = if locants_when == Show::Never { "" } else { "-" };
    Ok(format!("{prefix}{}{parent}", blocks.join(glue)))
}

fn stereo_key(token: &str) -> (usize, usize, usize, String) {
    let digits = token.len() - token.trim_start_matches(|c: char| c.is_ascii_digit()).len();
    let (place, label) = token.split_at(digits);
    let place = place.parse().unwrap_or(0);
    let families: [&[&str]; 4] =
        [&["M", "P"], &["R_a", "S_a"], &["E", "Z", "R", "S"], &["endo", "exo", "si", "re"]];
    for (family, labels) in families.iter().enumerate() {
        if let Some(order) = labels.iter().position(|known| *known == label) {
            return (family, place, order, token.to_owned());
        }
    }
    (4, 0, 0, token.to_owned())
}
