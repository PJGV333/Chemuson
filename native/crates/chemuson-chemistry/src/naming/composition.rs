//! Lo que se compone de varias especies: sales, hidratos y aductos, y las especies inorgánicas
//! sencillas que entran en ellos.
//!
//! Una sal es lo que el dibujo **dice** que es: iones sueltos cuyas cargas se compensan (P-65.6.2,
//! P-77). Dos moléculas neutras en la misma hoja no son un aducto por estar juntas: sólo lo son si
//! quien pregunta lo declara ([`Together::Adduct`]). Aquí no se mueve un protón, no se completa una
//! carga y no se redondea una proporción: se cuenta lo que hay.

use std::collections::BTreeMap;

use chemuson_cpe::Molecule;

use super::systematic::words::{alphabetical, enclosed, number, times_complex};
use super::systematic::{nuclides, Nuclide};
use super::{Coverage, Name, Part, Preference, Report, Status};

/// Qué son, unas con otras, las especies neutras del dibujo.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Together {
    /// Lo que el dibujo diga: los iones se juntan y lo neutro acompaña a una sal; sin sal, no hay
    /// nada que una a dos moléculas.
    #[default]
    AsDrawn,
    /// Quien pregunta declara que forman un aducto o un solvato (P-14.8).
    Adduct,
}

/// Una especie inorgánica de nombre retenido o preseleccionado, por su composición: un átomo central,
/// lo que lleva unido, sus hidrógenos y su carga. Son nombres de la IUPAC (P-12.2, P-72.2.2.1, y las
/// tablas de la nomenclatura inorgánica, IR-5 e IR-8), no moléculas con respuesta.
type Species = (&'static str, u8, &'static [(u8, usize)], i32, i32);

#[rustfmt::skip]
const SPECIES: &[Species] = &[
    ("water", 8, &[], 2, 0), ("ammonia", 7, &[], 3, 0), ("hydrogen sulfide", 16, &[], 2, 0),
    ("hydrogen fluoride", 9, &[], 1, 0), ("hydrogen chloride", 17, &[], 1, 0),
    ("hydrogen bromide", 35, &[], 1, 0), ("hydrogen iodide", 53, &[], 1, 0), ("hydrogen peroxide", 8, &[(8, 1)], 2, 0),
    ("dinitrogen", 7, &[(7, 1)], 0, 0), ("dioxygen", 8, &[(8, 1)], 0, 0),
    ("carbon monoxide", 6, &[(8, 1)], 0, 0), ("carbon dioxide", 6, &[(8, 2)], 0, 0),
    ("carbon disulfide", 6, &[(16, 2)], 0, 0), ("sulfur dioxide", 16, &[(8, 2)], 0, 0),
    ("sulfur trioxide", 16, &[(8, 3)], 0, 0),
    // P-67.1.1.1, y P-68.3.1.1.1 para la hidroxilamina.
    ("nitric acid", 7, &[(8, 3)], 1, 0), ("nitrous acid", 7, &[(8, 2)], 1, 0), ("hydroxylamine", 7, &[(8, 1)], 3, 0),
    ("hypofluorous acid", 9, &[(8, 1)], 1, 0), ("hypochlorous acid", 17, &[(8, 1)], 1, 0),
    ("chlorous acid", 17, &[(8, 2)], 1, 0), ("chloric acid", 17, &[(8, 3)], 1, 0), ("perchloric acid", 17, &[(8, 4)], 1, 0),
    ("hypobromous acid", 35, &[(8, 1)], 1, 0), ("bromous acid", 35, &[(8, 2)], 1, 0),
    ("bromic acid", 35, &[(8, 3)], 1, 0), ("perbromic acid", 35, &[(8, 4)], 1, 0),
    ("hypoiodous acid", 53, &[(8, 1)], 1, 0), ("iodous acid", 53, &[(8, 2)], 1, 0),
    ("iodic acid", 53, &[(8, 3)], 1, 0), ("periodic acid", 53, &[(8, 4)], 1, 0),
    ("ammonium", 7, &[], 4, 1), ("oxidanium", 8, &[], 3, 1),
    ("fluoride", 9, &[], 0, -1), ("chloride", 17, &[], 0, -1), ("bromide", 35, &[], 0, -1),
    ("iodide", 53, &[], 0, -1), ("oxide", 8, &[], 0, -2), ("sulfide", 16, &[], 0, -2),
    ("selenide", 34, &[], 0, -2), ("hydroxide", 8, &[], 1, -1), ("hydroperoxide", 8, &[(8, 1)], 1, -1),
    ("peroxide", 8, &[(8, 1)], 0, -2), ("cyanide", 6, &[(7, 1)], 0, -1),
    ("cyanate", 6, &[(7, 1), (8, 1)], 0, -1), ("thiocyanate", 6, &[(7, 1), (16, 1)], 0, -1),
    ("azide", 7, &[(7, 2)], 0, -1),
    ("carbonate", 6, &[(8, 3)], 0, -2), ("hydrogen carbonate", 6, &[(8, 3)], 1, -1),
    ("nitrate", 7, &[(8, 3)], 0, -1), ("nitrite", 7, &[(8, 2)], 0, -1),
    ("hypochlorite", 17, &[(8, 1)], 0, -1), ("chlorite", 17, &[(8, 2)], 0, -1),
    ("chlorate", 17, &[(8, 3)], 0, -1), ("perchlorate", 17, &[(8, 4)], 0, -1),
    ("bromate", 35, &[(8, 3)], 0, -1), ("perbromate", 35, &[(8, 4)], 0, -1),
    ("iodate", 53, &[(8, 3)], 0, -1), ("periodate", 53, &[(8, 4)], 0, -1),
    ("permanganate", 25, &[(8, 4)], 0, -1),
];

/// Los metales, que dan el nombre de su catión tal cual.
#[rustfmt::skip]
const METALS: &[(u8, &str)] = &[
    (3, "lithium"), (4, "beryllium"), (11, "sodium"), (12, "magnesium"), (13, "aluminium"),
    (19, "potassium"), (20, "calcium"), (21, "scandium"), (22, "titanium"), (23, "vanadium"),
    (24, "chromium"), (25, "manganese"), (26, "iron"), (27, "cobalt"), (28, "nickel"), (29, "copper"),
    (30, "zinc"), (31, "gallium"), (32, "germanium"), (37, "rubidium"), (38, "strontium"),
    (39, "yttrium"), (40, "zirconium"), (41, "niobium"), (42, "molybdenum"), (43, "technetium"),
    (44, "ruthenium"), (45, "rhodium"), (46, "palladium"), (47, "silver"), (48, "cadmium"),
    (49, "indium"), (50, "tin"), (51, "antimony"), (55, "caesium"), (56, "barium"), (57, "lanthanum"),
    (58, "cerium"), (59, "praseodymium"), (60, "neodymium"), (61, "promethium"), (62, "samarium"),
    (63, "europium"), (64, "gadolinium"), (65, "terbium"), (66, "dysprosium"), (67, "holmium"),
    (68, "erbium"), (69, "thulium"), (70, "ytterbium"), (71, "lutetium"), (72, "hafnium"),
    (73, "tantalum"), (74, "tungsten"), (75, "rhenium"), (76, "osmium"), (77, "iridium"),
    (78, "platinum"), (79, "gold"), (80, "mercury"), (81, "thallium"), (82, "lead"), (83, "bismuth"),
    (88, "radium"), (89, "actinium"), (90, "thorium"), (91, "protactinium"), (92, "uranium"),
    (93, "neptunium"), (94, "plutonium"), (95, "americium"), (96, "curium"),
];

/// Los gases nobles: con los metales, los elementos que se dibujan como un átomo suelto.
const NOBLE: &[(u8, &str)] =
    &[(2, "helium"), (10, "neon"), (18, "argon"), (36, "krypton"), (54, "xenon"), (86, "radon")];

/// Los que dan un solo catión, y cuál: ése no hace falta decirlo.
#[rustfmt::skip]
const FIXED: [(u8, i32); 13] = [
    (3, 1), (4, 2), (11, 1), (12, 2), (13, 3), (19, 1), (20, 2), (30, 2), (37, 1), (38, 2), (55, 1), (56, 2), (88, 2),
];

/// Los aniones que con «di» delante serían otro: el dicarbonato es uno solo, condensado (IR-5.4.2.3).
const CONDENSED: [&str; 4] = ["carbonate", "sulfide", "selenide", "peroxide"];

/// El agua y el amoniaco con isótopos: «(2H2)water». Lo que lleven va delante, sin más (P-82.2.1).
fn labelled(m: &Molecule, heavy: &[usize]) -> Option<String> {
    let [center] = heavy[..] else { return None };
    let seen = m.atom(center);
    let (name, held) = match seen.z {
        8 => ("water", 2),
        7 => ("ammonia", 3),
        _ => return None,
    };
    let tagged = m.isotopic_hydrogens(center);
    let mass = seen.isotope.filter(|mass| *mass != 0);
    let whole = m.implicit_hydrogens(center) + tagged.len() as i32 == held;
    let own = m.neighbors(center).len() + 1 == m.atom_count();
    if (tagged.is_empty() && mass.is_none()) || !whole || !own || seen.charge != 0 || seen.radical {
        return None;
    }
    let mut marks: Vec<Nuclide> = tagged.iter().map(|mass| Nuclide::bare(1, "H", *mass, true)).collect();
    marks.extend(mass.map(|mass| Nuclide::bare(seen.z, &seen.element, mass, false)));
    Some(format!("({}){name}", nuclides(marks)))
}

/// Los oxoácidos de varios átomos centrales en fila, unidos por oxígenos o entre sí: «difosfórico»,
/// «trisulfúrico», «hipodiarsonoso» (P-67.2.1). Todo él, sin nada que sustituya a sus hidrógenos.
pub fn polynuclear(m: &Molecule) -> Option<String> {
    let all: Vec<usize> = (0..m.atom_count()).filter(|a| !m.is_drawn_hydrogen(*a)).collect();
    let z = all.iter().map(|a| m.atom(*a).z).find(|z| *z != 8)?;
    let plain = |a: &usize| {
        let seen = m.atom(*a);
        (seen.z == 8 || seen.z == z) && seen.charge == 0 && !seen.radical && seen.isotope.is_none()
    };
    if !all.iter().all(plain) || !m.isotopic_hydrogens(all[0]).is_empty() {
        return None;
    }
    let near = |a: usize| m.neighbors(a).iter().filter(|n| !m.is_drawn_hydrogen(n.atom));
    let centers: Vec<usize> = all.iter().copied().filter(|a| m.atom(*a).z == z).collect();
    // De cada centro: dobles, hidroxilos, hidrógenos propios, y uniones a otro centro.
    let mut seen = Vec::new();
    let (mut direct, mut bridges) = (0, 0);
    for &c in &centers {
        let (mut doubles, mut hydroxyls, mut links) = (0, 0, 0);
        for n in near(c) {
            let far = near(n.atom).count();
            match (m.atom(n.atom).z == z, m.order(n.bond), far, m.implicit_hydrogens(n.atom)) {
                (true, 1, ..) => (links, direct) = (links + 1, direct + 1),
                (false, 2, 1, 0) => doubles += 1,
                (false, 1, 1, 1) => hydroxyls += 1,
                (false, 1, 2, 0) if near(n.atom).all(|o| m.atom(o.atom).z == z) => {
                    (links, bridges) = (links + 1, bridges + 1);
                }
                _ => return None,
            }
        }
        seen.push((doubles, hydroxyls, m.implicit_hydrogens(c), links));
    }
    let count = centers.len();
    let hypo = direct > 0;
    let row =
        seen.iter().filter(|one| one.3 == 1).count() == 2 && seen.iter().all(|one| (1..=2).contains(&one.3));
    if count < 2 || !row || direct + bridges != 2 * (count - 1) || (hypo && (bridges > 0 || count > 2)) {
        return None;
    }
    let (doubles, _, own, _) = *seen.iter().find(|one| one.3 == 1)?;
    let valence = match z {
        15 | 33 | 51 => 3 + 2 * doubles,
        16 => 2 + 2 * doubles,
        5 => 3,
        14 => 4,
        _ => return None,
    };
    // Todos iguales: lo que no es unión ni hidrógeno suyo, hidroxilo. Los de en medio no llevan hidrógeno.
    let same = |one: &(i32, i32, i32, i32)| {
        let held = if one.3 == 1 { own } else { 0 };
        one.0 == doubles
            && one.2 == held
            && one.1 == valence - 2 * doubles - held - one.3
            && (one.3 == 2 || one.1 > 0)
    };
    if !seen.iter().all(same) {
        return None;
    }
    let (stem, ending) = match (z, own, doubles) {
        (15, 0, 0 | 1) => ("phosphor", doubles),
        (15, 1, 0 | 1) => ("phosphon", doubles),
        (33, 0, 0 | 1) => ("arsor", doubles),
        (33, 1, 0 | 1) => ("arson", doubles),
        (51, 0, 0 | 1) => ("stibor", doubles),
        (51, 1, 0 | 1) => ("stibon", doubles),
        (5, 0, 0) if count == 2 => ("bor", 1),
        (14, 0, 0) if !hypo && count == 2 => ("silic", 1),
        (16, 0, 2) if !hypo => ("sulfur", 1),
        (16, 0, 2) => return Some("dithionic acid".into()),
        (16, 0, 1) if hypo => return Some("dithionous acid".into()),
        _ => return None,
    };
    let ending = ["ous", "ic"][ending as usize];
    Some(format!("{}{}{stem}{ending} acid", if hypo { "hypo" } else { "" }, number(count)))
}

/// El nombre de una especie inorgánica sencilla. `None` si lleva radicales, isótopos que no sepa poner, o no está.
pub fn species(m: &Molecule) -> Option<String> {
    let heavy: Vec<usize> = (0..m.atom_count()).filter(|a| !m.atom(*a).is_hydrogen()).collect();
    if let Some(name) = labelled(m, &heavy) {
        return Some(name);
    }
    // Un hidrógeno dibujado como átomo —el HCl lo lleva así— cuenta como el que no se dibuja.
    let drawn = |atom: usize| heavy.contains(&atom) || m.is_drawn_hydrogen(atom);
    let odd = m.atoms().iter().any(|atom| atom.radical);
    // Sólo el átomo del centro puede llevar isótopo: «(13C)carbonate».
    let tagged: Vec<usize> = heavy.iter().copied().filter(|a| m.atom(*a).isotope.is_some()).collect();
    let center = match tagged[..] {
        [] => None,
        [one] if m.neighbors(one).len() + 1 == m.atom_count() && heavy.len() > 1 => Some(one),
        _ => return None,
    };
    if odd || heavy.is_empty() || !(0..m.atom_count()).all(drawn) {
        return None;
    }
    let charge: i32 = m.atoms().iter().map(|atom| atom.charge).sum();
    // «Estaño»: el elemento, un átomo suelto sin carga ni hidrógenos.
    if let ([atom], 0) = (&heavy[..], charge) {
        let z = m.atom(*atom).z;
        let named = METALS.iter().chain(NOBLE).find(|one| one.0 == z);
        if let (Some((_, name)), 1) = (named, m.atom_count()) {
            return (m.implicit_hydrogens(*atom) == 0).then(|| (*name).to_owned());
        }
    }
    let hydrogens: i32 = heavy.iter().map(|atom| m.implicit_hydrogens(*atom)).sum();
    if let [metal] = heavy[..] {
        let named = METALS.iter().find(|one| one.0 == m.atom(metal).z);
        if let (Some((_, name)), true, 0) = (named, charge > 0, hydrogens) {
            // «Sodio(1+)», «hierro(3+)»: la carga se calla en la sal, si no hace falta (IR-5.4.2.2).
            return Some(format!("{name}({charge}+)"));
        }
    }
    let near = |atom: usize| -> Vec<usize> {
        m.neighbors(atom).iter().map(|n| n.atom).filter(|n| heavy.contains(n)).collect()
    };
    let fits = |one: &&Species| {
        let (_, center, around, held, total) = **one;
        let size = 1 + around.iter().map(|(_, count)| count).sum::<usize>();
        if size != heavy.len() || held != hydrogens || total != charge {
            return false;
        }
        heavy.iter().any(|&c| {
            let links = near(c);
            // Una estrella de verdad: nada unido entre sí, y los hidrógenos en su sitio.
            let star = links.len() + 1 == size && heavy.iter().all(|a| *a == c || near(*a).len() == 1);
            let on_center = m.implicit_hydrogens(c);
            let placed = match (center, around) {
                (7, [(8, 1)]) if held == 3 => on_center == 2,
                (6, [(8, 3)]) | (7 | 9 | 17 | 35 | 53, [_, ..]) => on_center == 0,
                _ => true,
            };
            let counted = |z: u8| links.iter().filter(|a| m.atom(**a).z == z).count();
            m.atom(c).z == center && star && placed && around.iter().all(|(z, n)| counted(*z) == *n)
        })
    };
    // Lo mismo con un enlace de menos es un radical, y no tiene este nombre.
    let open = heavy.iter().any(|atom| super::unfilled(m, *atom));
    let found = SPECIES.iter().find(fits).filter(|one| !open || one.0 == "carbon monoxide")?;
    let Some(atom) = center.map(|center| m.atom(center)) else { return Some(found.0.to_owned()) };
    if found.1 != atom.z || found.0.starts_with("hydrogen ") || found.0.starts_with("dihydrogen ") {
        return None;
    }
    Some(format!("({}{}){}", atom.isotope?, atom.element, found.0))
}

/// Una de las especies del dibujo, ya nombrada.
pub struct Component {
    pub report: Report,
    pub charge: i32,
    /// Si lleva carbono y no es una de las inorgánicas: va antes que ellas (P-14.8.2).
    pub organic: bool,
    /// Su clase en P-41; lo que no la tiene, detrás.
    pub rank: (u8, u8),
}

/// Las iguales, juntas: el texto de cada una y cuántas hay.
struct Counted {
    text: String,
    count: usize,
    organic: bool,
    rank: (u8, u8),
}

fn counted<'a>(all: impl Iterator<Item = &'a Component>) -> Vec<Counted> {
    let mut out: BTreeMap<&str, Counted> = BTreeMap::new();
    for one in all {
        let text = one.report.name.as_ref().map_or("", |name| name.text.as_str());
        let new = || Counted { text: text.to_owned(), count: 0, organic: one.organic, rank: one.rank };
        out.entry(text).or_insert_with(new).count += 1;
    }
    out.into_values().collect()
}

fn gcd(a: usize, b: usize) -> usize {
    if b == 0 {
        a
    } else {
        gcd(b, a % b)
    }
}

/// «Disodio», «diacetato», pero «bis(metanaminio)», «bis(cloroacetato)» y «bis(hidrogenosulfato)»: lo
/// que ya es compuesto, o lleva dentro algo que un «di» cambiaría, va entre paréntesis (P-14.2.3).
pub(super) fn repeated(text: &str, count: usize) -> String {
    if count < 2 {
        return text.to_owned();
    }
    const PLAIN: [&str; 9] = [
        "acetate",
        "formate",
        "benzoate",
        "oxalate",
        "propanoate",
        "butanoate",
        "methoxide",
        "ethoxide",
        "phenoxide",
    ];
    let known = SPECIES.iter().any(|one| one.0 == text && !text.contains(' ')) && !CONDENSED.contains(&text);
    if known
        || PLAIN.contains(&text)
        || METALS.iter().any(|one| one.1 == text.split('(').next().unwrap_or(text))
    {
        return format!("{}{text}", number(count));
    }
    format!("{}{}", times_complex(count), enclosed(text, depth(text)))
}

/// «(piridina)», «bis(etano-1,2-diamina)».
pub(super) fn enclosing(text: &str, count: usize) -> String {
    let times = if count > 1 { times_complex(count) } else { String::new() };
    format!("{times}{}", enclosed(text, depth(text)))
}

/// El nombre de un metal.
pub(super) fn metal(z: u8) -> Option<&'static str> {
    METALS.iter().find(|one| one.0 == z).map(|one| one.1)
}

/// Con qué paréntesis toca encerrarlo: uno más que los que lleva (P-16.5.4).
fn depth(text: &str) -> usize {
    let (mut open, mut deepest) = (0usize, 0);
    let mut before = ' ';
    for c in text.chars() {
        let raised = before == '^' || (c == '}' && open == 0);
        before = c;
        match c {
            // La marca de un superíndice, «κ^{2}N», no es un paréntesis.
            '{' | '}' if raised => {}
            '(' | '[' | '{' => open += 1,
            ')' | ']' | '}' => open = open.saturating_sub(1),
            _ => {}
        }
        deepest = deepest.max(open);
    }
    deepest
}

/// Junta las especies en un nombre, o dice por qué no lo hay.
pub fn together(all: Vec<Component>, how: Together) -> Report {
    let pieces = || {
        let names: Vec<String> = counted(all.iter()).into_iter().map(|one| one.text).collect();
        names.join("», «")
    };
    let balance: i32 = all.iter().map(|one| one.charge).sum();
    let ionic = all.iter().any(|one| one.charge != 0);
    if balance != 0 {
        let why =
            format!("son varias especies y sus cargas no se compensan (suman {balance:+}): «{}»", pieces());
        return Report::without(Status::Unsupported, why);
    }
    if !ionic && how == Together::AsDrawn {
        let why = format!("son varias moléculas neutras y el dibujo no dice qué las une: «{}»", pieces());
        return Report::without(Status::Unsupported, why);
    }
    if !ionic && counted(all.iter()).len() == 1 {
        let why = format!("son {} moléculas iguales, y juntas no son otra cosa: «{}»", all.len(), pieces());
        return Report::without(Status::Unsupported, why);
    }
    let signed = |positive: bool| {
        let mut ions = counted(all.iter().filter(|one| one.charge != 0 && (one.charge > 0) == positive));
        ions.sort_by_cached_key(|one| (alphabetical(&one.text), one.text.clone()));
        ions
    };
    let (mut cations, mut anions) = (signed(true), signed(false));
    // Cuántas unidades de sal hay de verdad: 2 Na⁺ y 2 AcO⁻ son dos acetatos de sodio.
    let units = cations.iter().chain(&anions).fold(0, |all, one| gcd(one.count, all));
    for one in cations.iter_mut().chain(&mut anions) {
        one.count /= units;
    }
    // Con un solo catión la proporción ya dice su carga: «tetraacetato de germanio» (P-65.6.2.1). Los que
    // sólo dan uno la callan siempre que sea la suya.
    let alone = cations.len() == 1;
    for one in &mut cations {
        let metal = METALS.iter().find(|metal| one.text.starts_with(&format!("{}(", metal.1)));
        let usual = |(z, name): &&(u8, &str)| {
            FIXED.iter().any(|(own, charge)| own == z && one.text == format!("{name}({charge}+)"))
        };
        if let Some((_, name)) = metal.filter(|metal| alone || usual(metal)) {
            one.text = (*name).to_owned();
        }
    }
    let said: Vec<String> = cations.iter().chain(&anions).map(|one| repeated(&one.text, one.count)).collect();
    let salt = said.join(" ");
    let mut guests = counted(all.iter().filter(|one| one.charge == 0));
    let tied = {
        let mut ranks: Vec<(u8, u8)> = guests.iter().filter(|one| one.organic).map(|one| one.rank).collect();
        let before = ranks.len();
        ranks.sort_unstable();
        ranks.dedup();
        ranks.len() < before
    };
    // Lo orgánico por su clase, lo inorgánico después y el agua la última (P-14.8).
    guests.sort_by_cached_key(|one| {
        let rank = if one.organic { one.rank } else { (0, 0) };
        (!one.organic, one.text == "water", rank, alphabetical(&one.text), one.text.clone())
    });
    let text = if guests.is_empty() {
        salt
    } else {
        let mut names = Vec::new();
        let mut counts = Vec::new();
        if ionic {
            let apart = guests[0].organic;
            names.push(if apart { enclosed(&salt, depth(&salt).max(2)) } else { salt });
            counts.push(units);
        }
        names.extend(guests.iter().map(|one| one.text.clone()));
        counts.extend(guests.iter().map(|one| one.count));
        let common = counts.iter().fold(0, |all, one| gcd(*one, all));
        let ratio: Vec<String> = counts.iter().map(|one| (one / common).to_string()).collect();
        format!("{} ({})", names.join("—"), ratio.join("/"))
    };
    // Un aducto con algo inorgánico no tiene nombre preferido todavía (P-14.8.2).
    let mixed = guests.iter().any(|one| !one.organic);
    let mut coverage = Coverage { atoms: 0, covered_atoms: 0, bonds: 0, covered_bonds: 0, wrong: Vec::new() };
    let mut whole = Report::without(Status::Complete, "");
    let (mut locants, mut parts) = (BTreeMap::new(), Vec::new());
    for one in all {
        let report = one.report;
        whole.preference = whole.preference.max(report.preference);
        whole.principal.extend(report.principal);
        if let Some(seen) = report.coverage {
            coverage.atoms += seen.atoms;
            coverage.covered_atoms += seen.covered_atoms;
            coverage.bonds += seen.bonds;
            coverage.covered_bonds += seen.covered_bonds;
        }
        locants.extend(report.name.into_iter().flat_map(|name| name.locants));
        parts.extend(report.parts);
    }
    whole.why = None;
    if mixed || tied {
        whole.preference = whole.preference.max(Preference::Pending);
    }
    whole.coverage = Some(coverage);
    let covers = parts.iter().flat_map(|part| part.covers.iter().copied()).collect();
    whole.parts = Some(Part { text: text.clone(), at: String::new(), atoms: Vec::new(), covers, parts });
    whole.name = Some(Name { text, omits: Vec::new(), locants });
    whole
}

#[cfg(test)]
mod tests {
    use super::*;
    use chemuson_cpe::examples::drawn;

    #[test]
    fn a_simple_species_is_known_by_all_it_has() {
        let named =
            |atoms: &[(&'static str, i32, i32)], bonds: &[(i64, i64, i32)]| species(&drawn(atoms, bonds));
        assert_eq!(named(&[("O", 2, 0)], &[]).as_deref(), Some("water"));
        assert_eq!(named(&[("Cl", 0, -1)], &[]).as_deref(), Some("chloride"));
        assert_eq!(named(&[("Na", 0, 1)], &[]).as_deref(), Some("sodium(1+)"));
        assert_eq!(named(&[("Fe", 0, 3)], &[]).as_deref(), Some("iron(3+)"));
        let nitrate = [("N", 0, 1), ("O", 0, 0), ("O", 0, -1), ("O", 0, -1)];
        let star = [(1, 2, 2), (1, 3, 1), (1, 4, 1)];
        assert_eq!(named(&nitrate, &star).as_deref(), Some("nitrate"));
        // El elemento no es su catión.
        assert_eq!(named(&[("Na", 0, 0)], &[]).as_deref(), Some("sodium"));
        // Los mismos átomos en otro orden, un oxígeno solo y un formiato.
        assert_eq!(
            named(&[("N", 0, 0), ("O", 0, 0), ("O", 0, 0), ("O", 0, -1)], &[(1, 2, 2), (2, 3, 1), (3, 4, 1)]),
            None
        );
        assert_eq!(named(&[("O", 0, 0)], &[]), None);
        assert_eq!(named(&[("C", 1, 0), ("O", 0, 0), ("O", 0, -1)], &[(1, 2, 2), (1, 3, 1)]), None);
    }

    #[test]
    fn what_a_plain_multiplier_would_change_goes_in_brackets() {
        for (text, count, expected) in [
            ("sodium", 2, "disodium"),
            ("iron(3+)", 2, "diiron(3+)"),
            ("acetate", 3, "triacetate"),
            ("hydrogen sulfate", 2, "bis(hydrogen sulfate)"),
            ("methanaminium", 2, "bis(methanaminium)"),
            ("chloroacetate", 4, "tetrakis(chloroacetate)"),
            ("4-(acetyloxy)benzoate", 2, "bis[4-(acetyloxy)benzoate]"),
            ("benzoate", 1, "benzoate"),
        ] {
            assert_eq!(repeated(text, count), expected);
        }
    }
}
