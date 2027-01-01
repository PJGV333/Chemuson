//! Los esqueletos que pueden ser progenitor, con las numeraciones que su nombre permite.
//!
//! Un nombre de anillo trae la suya: los heteroátomos ya tienen el localizador más bajo al nombrarlo.
//! Lo que queda libre —por dónde se empieza en el benceno, hacia qué lado se cuenta una cadena— sale
//! aquí como varias numeraciones, y quien construye el nombre elige con sufijos y prefijos delante.

use std::collections::BTreeMap;
use std::sync::OnceLock;

use chemuson_cpe::hydrides::{kind, Kind};
use chemuson_cpe::Molecule;

use super::bridged;
use super::build::lonely;
use super::cover::Order;
use super::fusion::Namer;
use super::layout::{Fused, Numbering};
use super::spiro;
use super::words::{listed, number, root, times, without_e, Label};

/// Cómo se nombra lo que no lleva sustituyentes.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Hydride {
    /// Con terminaciones «ano», «eno», «ino»: cadenas, cicloalcanos, von Baeyer, espiranos y
    /// macrociclos. El texto es lo que va delante de la raíz, y el número, cuántos átomos la dan.
    Endings { before: String, length: usize },
    /// Con el máximo de dobles no acumulados en el nombre: lo que falte se dice con «hidro». Si está
    /// saturado del todo y tiene nombre propio, ése.
    Mancude { name: String, saturated: Option<String> },
    /// Un hidruro sin dobles ni esqueleto de carbono: silano, hidracina.
    Whole { name: &'static str },
    /// Varios sistemas en fila, cada uno con su nombre y unido al siguiente por un átomo (P-24.3 a
    /// P-24.6): el segundo lleva primas, el tercero, dos.
    Spiro { parts: Vec<Frame>, atoms: Vec<usize> },
    /// Varios sistemas iguales en fila, unidos por enlaces (P-28): el segundo lleva primas; con tres o
    /// más, cada uno su número.
    Assembly { parts: Vec<Frame>, links: Vec<(usize, usize)> },
}

/// Un esqueleto numerado.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Frame {
    pub atoms: Vec<(usize, Label)>,
    pub hydride: Hydride,
    pub ring: bool,
    /// Si todas sus posiciones valen lo mismo mientras no haya nada puesto.
    pub uniform: bool,
    /// Si el nombre del esqueleto es correcto pero la norma prefiere otro.
    pub alternative: bool,
    /// Los átomos de sus puentes, que dicen ellos mismos qué enlaces tienen.
    pub fixed: Fixed,
}

/// Lo que cuentan los puentes de un sistema fusionado: no entran en el reparto de dobles del resto.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Fixed {
    pub atoms: Vec<usize>,
    /// Los enlaces que no son sencillos.
    pub orders: Vec<(usize, usize, Order)>,
    /// Los que llevan un doble de un benceno.
    pub shared: Vec<usize>,
}

impl Frame {
    pub fn label(&self, atom: usize) -> Option<&Label> {
        self.atoms.iter().find(|(one, _)| *one == atom).map(|(_, label)| label)
    }

    pub fn has(&self, atom: usize) -> bool {
        self.label(atom).is_some()
    }

    pub fn is_benzene(&self) -> bool {
        matches!(&self.hydride, Hydride::Mancude { name, .. } if name == "benzene")
    }

    /// Si el nombre de su hidruro lleva localizadores: entonces hay que escribirlos todos (P-14.3.3).
    pub fn numbered_name(&self) -> bool {
        match &self.hydride {
            Hydride::Mancude { name, .. } => name.contains(|c: char| c.is_ascii_digit()),
            Hydride::Endings { before, .. } => {
                before.contains(|c: char| c.is_ascii_digit()) && before.contains('-')
            }
            Hydride::Assembly { .. } => true,
            _ => false,
        }
    }

    /// Una cadena en el sentido en que viene.
    pub fn chain(path: &[usize]) -> Frame {
        Frame {
            atoms: path.iter().enumerate().map(|(at, atom)| (*atom, Label::new(at + 1))).collect(),
            hydride: Hydride::Endings { before: String::new(), length: path.len() },
            ring: false,
            uniform: path.len() == 1,
            alternative: false,
            fixed: Fixed::default(),
        }
    }

    pub fn whole(path: &[usize], name: &'static str) -> Frame {
        let mut frame = Frame { hydride: Hydride::Whole { name }, ..Frame::chain(path) };
        // Un solo átomo que no es carbono se cita con su letra: «S,S-dietil-N-fenil-λ⁴-sulfanimina».
        let letter = match name {
            "phosphane" => "P",
            "arsane" => "As",
            "stibane" => "Sb",
            "bismuthane" => "Bi",
            "sulfane" => "S",
            "selane" => "Se",
            "tellane" => "Te",
            _ => "",
        };
        if let ([one], false) = (&mut frame.atoms[..], letter.is_empty()) {
            one.1 = Label::lettered(letter);
        }
        frame
    }

    /// Una cadena de reemplazo: «2,5,8,11-tetraoxadodecano».
    pub fn is_replaced(&self) -> bool {
        !self.ring && self.numbered_name()
    }

    /// Una cadena de carbonos.
    pub fn is_carbon_chain(&self) -> bool {
        !self.ring && matches!(&self.hydride, Hydride::Endings { before, .. } if before.is_empty())
    }
}

/// Las numeraciones de una cadena cualquiera: de carbono, de un heteroátomo, de dos que se alternan
/// (P-21.2.2, P-21.2.3.1) o de reemplazo, que trae la suya fijada (P-15.4.3.2).
pub fn chain_frames(m: &Molecule, atoms: &[usize]) -> Vec<Frame> {
    let back: Vec<usize> = atoms.iter().rev().copied().collect();
    let both = |before: String, length: usize| {
        let hydride = Hydride::Endings { before, length };
        let one = Frame { hydride: hydride.clone(), ..Frame::chain(atoms) };
        vec![one, Frame { hydride, ..Frame::chain(&back) }]
    };
    let term = |z: u8| REPLACEMENT.iter().find(|(one, _)| *one == z).map_or("", |(_, word)| *word);
    match kind(m, atoms) {
        Kind::Carbon => both(String::new(), atoms.len()),
        Kind::Same(z) if atoms.len() == 1 => {
            lonely(z).map(|name| vec![Frame::whole(atoms, name)]).unwrap_or_default()
        }
        Kind::Same(7) if atoms.len() == 2 => {
            let double = m.bond_between(atoms[0], atoms[1]).is_some_and(|bond| m.order(bond) == 2);
            let name = if double { "diazene" } else { "hydrazine" };
            vec![Frame::whole(atoms, name), Frame::whole(&back, name)]
        }
        Kind::Same(z) => {
            let stem = match z {
                7 => "az",
                8 => "oxid",
                14 => "sil",
                15 => "phosph",
                16 => "sulf",
                32 => "germ",
                33 => "ars",
                34 => "sel",
                50 => "stann",
                51 => "stib",
                52 => "tell",
                82 => "plumb",
                83 => "bismuth",
                _ => return Vec::new(),
            };
            both(format!("{}{stem}", times(atoms.len())), 0)
        }
        Kind::Alternating(outer, middle) => {
            let (outer, middle) = (term(outer), term(middle).trim_end_matches('a'));
            let outer = if middle.starts_with('o') { outer.trim_end_matches('a') } else { outer };
            both(format!("{}{outer}{middle}", times(atoms.len().div_ceil(2))), 0)
        }
        Kind::Replaced => {
            let web = Web::new(m, atoms);
            let order: Vec<usize> = (0..atoms.len()).collect();
            let back: Vec<usize> = order.iter().rev().copied().collect();
            let ways = lowest(vec![(web.hetero(&order), order), (web.hetero(&back), back)]);
            let named = ways.iter().map(|order| {
                let hydride = Hydride::Endings { before: web.replaced(order), length: order.len() };
                Frame { ring: false, ..web.frame(order, hydride) }
            });
            named.collect()
        }
    }
}

/// El prefijo de sustitución de cada elemento, en el orden de P-22.2.2.1.1.
pub const REPLACEMENT: [(u8, &str); 22] = [
    (9, "fluora"),
    (17, "chlora"),
    (35, "broma"),
    (53, "ioda"),
    (8, "oxa"),
    (16, "thia"),
    (34, "selena"),
    (52, "tellura"),
    (7, "aza"),
    (15, "phospha"),
    (33, "arsa"),
    (51, "stiba"),
    (83, "bisma"),
    (14, "sila"),
    (32, "germa"),
    (50, "stanna"),
    (82, "plumba"),
    (5, "bora"),
    (13, "aluma"),
    (31, "galla"),
    (49, "indiga"),
    (81, "thalla"),
];

fn rank(z: u8) -> Option<usize> {
    REPLACEMENT.iter().position(|(one, _)| *one == z)
}

/// Las numeraciones de un sistema de anillos entero, o nada si no se sabe nombrar.
///
/// `None` si se acabó el trabajo: entonces no se sabe si tiene nombre, que no es lo mismo que no tenerlo.
pub fn ring_frames(m: &Molecule, atoms: &[usize]) -> Option<Vec<Frame>> {
    if atoms.iter().any(|a| m.atom(*a).z != 6 && rank(m.atom(*a).z).is_none()) {
        return Some(Vec::new());
    }
    let near = Web::new(m, atoms);
    let rings = near.edges + 1 - atoms.len();
    match rings {
        1 => Some(monocycle(&near)),
        _ => {
            let known = fused(m, &near);
            if !known.is_empty() {
                return Some(known);
            }
            if near.near.iter().any(|n| n.len() == 4) {
                let joined = spiro::frames(m, &near);
                if !joined.is_empty() {
                    return Some(joined);
                }
            }
            let order = |a: usize, b: usize| {
                m.bond_between(near.atoms[a], near.atoms[b]).map_or(0, |bond| m.order(bond))
            };
            let rings = own_rings(m, &near);
            let bridged = bridged::frames(&near, &bridged::Bonds { order: &order, rings: &rings });
            if !bridged.is_empty() {
                return Some(bridged);
            }
            von_baeyer(&near)
        }
    }
}

/// El sistema con índices propios: lo que se recorre muchas veces.
pub struct Web {
    pub atoms: Vec<usize>,
    pub z: Vec<u8>,
    pub near: Vec<Vec<usize>>,
    pub edges: usize,
}

impl Web {
    pub fn new(m: &Molecule, atoms: &[usize]) -> Web {
        let place: BTreeMap<usize, usize> = atoms.iter().enumerate().map(|(at, atom)| (*atom, at)).collect();
        let near: Vec<Vec<usize>> = atoms
            .iter()
            .map(|atom| m.neighbors(*atom).iter().filter_map(|n| place.get(&n.atom).copied()).collect())
            .collect();
        Web {
            z: atoms.iter().map(|atom| m.atom(*atom).z).collect(),
            edges: near.iter().map(Vec::len).sum::<usize>() / 2,
            atoms: atoms.to_vec(),
            near,
        }
    }

    pub fn len(&self) -> usize {
        self.atoms.len()
    }

    /// Los localizadores de los heteroátomos en este orden: todos juntos, y luego por antigüedad.
    pub fn hetero(&self, order: &[usize]) -> (Vec<usize>, Vec<Vec<usize>>) {
        let at = |z: u8| -> Vec<usize> {
            order.iter().enumerate().filter(|(_, a)| self.z[**a] == z).map(|(at, _)| at + 1).collect()
        };
        let all = order.iter().enumerate().filter(|(_, a)| self.z[**a] != 6).map(|(at, _)| at + 1).collect();
        // Vacío es peor que cualquiera, pero todas las numeraciones tienen los mismos elementos.
        (all, REPLACEMENT.iter().map(|(z, _)| at(*z)).collect())
    }

    /// `3-oxa-1-aza`, para poner delante de «biciclo».
    pub fn replaced(&self, order: &[usize]) -> String {
        let (_, each) = self.hetero(order);
        let parts = REPLACEMENT.iter().zip(each).filter(|(_, at)| !at.is_empty());
        let texts: Vec<String> = parts
            .map(|((_, word), at)| {
                let labels: Vec<Label> = at.iter().map(|at| Label::new(*at)).collect();
                format!("{}-{}{word}", listed(&labels), times(at.len()))
            })
            .collect();
        texts.join("-")
    }

    pub fn frame(&self, order: &[usize], hydride: Hydride) -> Frame {
        let atoms = order.iter().enumerate().map(|(at, a)| (self.atoms[*a], Label::new(at + 1))).collect();
        Frame { atoms, hydride, ring: true, uniform: false, alternative: false, fixed: Fixed::default() }
    }
}

pub fn lowest<K: Ord, T>(items: Vec<(K, T)>) -> Vec<T> {
    let mut best: Option<K> = None;
    let mut out = Vec::new();
    for (key, item) in items {
        match best.as_ref().map(|old| key.cmp(old)) {
            Some(std::cmp::Ordering::Greater) => continue,
            Some(std::cmp::Ordering::Equal) => {}
            _ => {
                best = Some(key);
                out.clear();
            }
        }
        out.push(item);
    }
    out
}

pub fn monocycle(web: &Web) -> Vec<Frame> {
    let size = web.len();
    let mut round = vec![0];
    while round.len() < size {
        let last = round[round.len() - 1];
        let Some(next) = web.near[last].iter().find(|n| !round.contains(n)) else { return Vec::new() };
        round.push(*next);
    }
    let mut ways = Vec::new();
    for start in 0..size {
        let forward: Vec<usize> = (0..size).map(|step| round[(start + step) % size]).collect();
        let back: Vec<usize> = (0..size).map(|step| round[(start + size - step) % size]).collect();
        ways.extend([forward, back]);
    }
    let hetero: Vec<u8> = web.z.iter().copied().filter(|z| *z != 6).collect();
    if hetero.is_empty() {
        let hydride = Hydride::Endings { before: "cyclo".into(), length: size };
        let frames = ways.iter().map(|order| Frame { uniform: true, ..web.frame(order, hydride.clone()) });
        return frames.collect();
    }
    if size > 10 {
        // El 1 es del más antiguo, aunque otro reparto dé un conjunto más bajo (P-22.2.3.2).
        let first = |order: &[usize]| rank(web.z[order[0]]).unwrap_or(usize::MAX);
        let ways =
            lowest(ways.into_iter().map(|order| ((first(&order), web.hetero(&order)), order)).collect());
        let named = |order: &Vec<usize>| {
            let before = format!("{}cyclo", web.replaced(order));
            web.frame(order, Hydride::Endings { before, length: size })
        };
        return ways.iter().map(named).collect();
    }
    // P-22.2.2.1.3: el 1 es del más antiguo; luego, todos lo más bajo posible.
    let key = |order: &[usize]| {
        let (all, each) = web.hetero(order);
        let first = each.iter().find(|at| !at.is_empty()).map(|at| at[0]);
        (first, all, each)
    };
    let ways = lowest(ways.into_iter().map(|order| (key(&order), order)).collect());
    let Some(hydride) = ways.first().and_then(|order| hantzsch_widman(web, order)) else { return Vec::new() };
    ways.iter().map(|order| web.frame(order, hydride.clone())).collect()
}

/// El benceno: el único carbociclo de un anillo que se nombra con sus dobles puestos.
pub fn benzene(mut frame: Frame) -> Frame {
    frame.hydride = Hydride::Mancude { name: "benzene".into(), saturated: None };
    frame
}

fn hantzsch_widman(web: &Web, order: &[usize]) -> Option<Hydride> {
    let size = order.len();
    let (all, each) = web.hetero(order);
    let elements: Vec<(u8, usize)> = REPLACEMENT
        .iter()
        .zip(&each)
        .filter(|(_, at)| !at.is_empty())
        .map(|((z, _), at)| (*z, at.len()))
        .collect();
    let mancude = |name: &str, saturated: &str| {
        Some(Hydride::Mancude { name: name.into(), saturated: Some(saturated.into()) })
    };
    // Los que conservan su nombre (P-22.2.1).
    match (size, &elements[..], &all[..]) {
        (5, [(8, 1)], _) => return mancude("furan", "oxolane"),
        (5, [(16, 1)], _) => return mancude("thiophene", "thiolane"),
        (5, [(34, 1)], _) => return mancude("selenophene", "selenolane"),
        (5, [(7, 1)], _) => return mancude("pyrrole", "pyrrolidine"),
        (5, [(7, 2)], [1, 3]) => return mancude("imidazole", "imidazolidine"),
        (5, [(7, 2)], [1, 2]) => return mancude("pyrazole", "pyrazolidine"),
        (6, [(7, 1)], _) => return mancude("pyridine", "piperidine"),
        (6, [(7, 2)], [1, 2]) => return mancude("pyridazine", "1,2-diazinane"),
        (6, [(7, 2)], [1, 3]) => return mancude("pyrimidine", "1,3-diazinane"),
        (6, [(7, 2)], [1, 4]) => return mancude("pyrazine", "piperazine"),
        (6, [(8, 1)], _) => return mancude("pyran", "oxane"),
        (6, [(16, 1)], _) => return mancude("thiopyran", "thiane"),
        (6, [(34, 1)], _) => return mancude("selenopyran", "selenane"),
        (6, [(52, 1)], _) => return mancude("telluropyran", "tellurane"),
        (5, [(52, 1)], _) => return mancude("tellurophene", "tellurolane"),
        (6, [(8, 1), (7, 1)], [1, 4]) => return mancude("1,4-oxazine", "morpholine"),
        (6, [(16, 1), (7, 1)], [1, 4]) => return mancude("1,4-thiazine", "thiomorpholine"),
        _ => {}
    }
    let mut stem = String::new();
    for (z, count) in &elements {
        let word = REPLACEMENT[rank(*z)?].1;
        // La «a» se pierde ante vocal: oxaza → oxaz + ole.
        for part in [times(*count), word.to_owned()] {
            if part.starts_with(['a', 'e', 'i', 'o', 'u']) && stem.ends_with('a') {
                stem.pop();
            }
            stem.push_str(&part);
        }
    }
    let nitrogen = elements.iter().any(|(z, _)| *z == 7);
    let last = elements.last()?.0;
    let (open, full) = match (size, nitrogen) {
        (3, true) if elements.len() == 1 => ("irine", "iridine"),
        (3, _) => ("irene", "irane"),
        (4, true) => ("ete", "etidine"),
        (4, _) => ("ete", "etane"),
        (5, true) => ("ole", "olidine"),
        (5, _) => ("ole", "olane"),
        (6, _) => match last {
            8 | 16 | 34 | 52 | 83 => ("ine", "ane"),
            7 | 14 | 32 | 50 | 82 => ("ine", "inane"),
            _ => ("inine", "inane"),
        },
        (7, _) => ("epine", "epane"),
        (8, _) => ("ocine", "ocane"),
        (9, _) => ("onine", "onane"),
        (10, _) => ("ecine", "ecane"),
        _ => return None,
    };
    stem.pop();
    // Con un solo heteroátomo no hay nada que decir, ni con cuatro de cinco iguales.
    let implied = all.len() == 1 || (size == 5 && all.len() == 4 && elements.len() == 1);
    // Los localizadores se citan en el orden de los prefijos.
    let labels: Vec<Label> = each.iter().flatten().map(|at| Label::new(*at)).collect();
    let locants = if implied { String::new() } else { format!("{}-", listed(&labels)) };
    Some(Hydride::Mancude {
        name: format!("{locants}{stem}{open}"),
        saturated: Some(format!("{locants}{stem}{full}")),
    })
}

/// Un sistema de la tabla: sus localizadores, elementos y uniones.
pub struct Template {
    pub name: &'static str,
    /// Si su numeración es la tradicional y no la de las reglas.
    pub special: bool,
    pub labels: Vec<Label>,
    pub z: Vec<u8>,
    pub near: Vec<Vec<usize>>,
    edges: usize,
}

pub fn templates() -> &'static [Template] {
    static ALL: OnceLock<Vec<Template>> = OnceLock::new();
    ALL.get_or_init(|| {
        include_str!("rings.txt").lines().filter(|line| !line.starts_with('#')).filter_map(read).collect()
    })
}

pub fn read(line: &'static str) -> Option<Template> {
    let (name, walks) = line.split_once('|')?;
    let mut out = Template {
        name: name.trim().trim_start_matches(['!', '~']),
        special: name.starts_with('!'),
        labels: Vec::new(),
        z: Vec::new(),
        near: Vec::new(),
        edges: 0,
    };
    for walk in walks.split(';') {
        let mut before: Option<usize> = None;
        for token in walk.split_whitespace() {
            let digits = token.trim_start_matches(|c: char| c.is_ascii_alphabetic());
            let label = Label::read(digits);
            let at = out.labels.iter().position(|one| *one == label).unwrap_or_else(|| {
                out.z.push(match &token[..token.len() - digits.len()] {
                    "N" => 7,
                    "O" => 8,
                    "S" => 16,
                    "Se" => 34,
                    "Te" => 52,
                    _ => 6,
                });
                out.labels.push(label);
                out.near.push(Vec::new());
                out.labels.len() - 1
            });
            if let Some(before) = before.replace(at) {
                out.near[before].push(at);
                out.near[at].push(before);
                out.edges += 1;
            }
        }
    }
    Some(out)
}

impl Template {
    /// Si puede ser este sistema: los mismos átomos y enlaces, contados.
    pub fn may_be(&self, web: &Web) -> bool {
        let count = |z: &[u8]| {
            let mut sorted = z.to_vec();
            sorted.sort_unstable();
            sorted
        };
        self.labels.len() == web.len() && self.edges == web.edges && count(&self.z) == count(&web.z)
    }
}

/// Los anillos de la molécula que son de este sistema.
fn own_rings(m: &Molecule, web: &Web) -> Vec<Vec<usize>> {
    let place = |atom: &usize| web.atoms.iter().position(|one| one == atom);
    m.rings().rings.iter().filter_map(|ring| ring.atoms.iter().map(place).collect()).collect()
}

/// Un sistema fusionado con sus numeraciones (P-25). Hacen falta dos anillos de cinco o más
/// (P-52.2.4.1); los heteroátomos que no dejan nombrarlo se dicen por reemplazo (P-52.2.4.4.2).
fn fused(m: &Molecule, web: &Web) -> Vec<Frame> {
    let rings = own_rings(m, web);
    if rings.len() != web.edges + 1 - web.len() || rings.iter().filter(|ring| ring.len() > 4).count() < 2 {
        return Vec::new();
    }
    let named = |z: Vec<u8>| {
        let system = Fused::new(z, web.near.clone(), rings.clone())?;
        Namer::new(&system).name()
    };
    let (name, ways) = match named(web.z.clone()) {
        Some(found) => found,
        None if web.z.iter().all(|z| *z == 6) => return Vec::new(),
        None => {
            let Some((name, ways)) = named(vec![6; web.len()]) else { return Vec::new() };
            let of = |way: &Numbering, z: u8| way.of((0..web.len()).filter(|a| web.z[*a] == z));
            let key = |way: &Numbering| {
                let each: Vec<Vec<Label>> = REPLACEMENT.iter().map(|(z, _)| of(way, *z)).collect();
                (way.of((0..web.len()).filter(|a| web.z[*a] != 6)), each)
            };
            let ways = lowest(ways.into_iter().map(|way| (key(&way), way)).collect());
            let Some(first) = ways.first() else { return Vec::new() };
            let words = REPLACEMENT.iter().map(|(z, word)| (of(first, *z), word));
            let words = words.filter(|(at, _)| !at.is_empty());
            let words: Vec<String> =
                words.map(|(at, word)| format!("{}-{}{word}", listed(&at), times(at.len()))).collect();
            (format!("{}{name}", words.join("-")), ways)
        }
    };
    let hydride = Hydride::Mancude { name, saturated: None };
    let frames = ways.into_iter().map(|way| {
        let atoms = way.labels.into_iter().map(|(at, label)| (web.atoms[at], label)).collect();
        Frame {
            atoms,
            hydride: hydride.clone(),
            ring: true,
            uniform: false,
            alternative: false,
            fixed: Fixed::default(),
        }
    });
    frames.collect()
}

/// Todas las maneras de poner la plantilla encima. Los átomos de la plantilla se siguen por su
/// recorrido, así que cada uno tiene ya un vecino puesto y hay muy poco donde elegir.
pub fn place(template: &Template, web: &Web, placed: &mut Vec<usize>, found: &mut Vec<Vec<usize>>) {
    let at = placed.len();
    if at == template.labels.len() {
        found.push(placed.clone());
        return;
    }
    let before: Vec<usize> = template.near[at].iter().copied().filter(|near| *near < at).collect();
    let options: Vec<usize> = match before.first() {
        Some(near) => web.near[placed[*near]].clone(),
        None => (0..web.len()).collect(),
    };
    for option in options {
        if placed.contains(&option)
            || web.z[option] != template.z[at]
            || web.near[option].len() != template.near[at].len()
            || !before.iter().all(|near| web.near[option].contains(&placed[*near]))
        {
            continue;
        }
        placed.push(option);
        place(template, web, placed, found);
        placed.pop();
    }
}

/// Cuántos pasos se dan como mucho buscando el anillo principal y repartiendo puentes.
const STEPS: usize = 200_000;

/// Lo que lleva gastado la búsqueda de von Baeyer.
#[derive(Default)]
struct Work {
    steps: usize,
    /// Si se dejó sin mirar algún reparto de puentes: el nombre vale, pero puede no ser el preferido.
    cut: bool,
}

impl Work {
    fn spent(&mut self) -> bool {
        self.steps += 1;
        self.steps >= STEPS
    }
}

/// La nomenclatura de von Baeyer (P-23.2): anillo principal, puente principal y puentes secundarios.
/// `None` si se acabó el trabajo.
pub fn von_baeyer(web: &Web) -> Option<Vec<Frame>> {
    let mut work = Work::default();
    let best = main_rings(web, &mut work);
    let mut ways = Vec::new();
    for ring in &best {
        bridged(web, ring, &mut ways, &mut work);
    }
    if work.steps >= STEPS {
        return None;
    }
    let fusible = fusible(web);
    let mut frames: Vec<Frame> = Vec::new();
    for (order, descriptor) in lowest(ways) {
        let plain = web.z.iter().all(|z| *z == 6);
        if plain && order.len() == 10 && descriptor == "tricyclo[3.3.1.1^{3,7}]" {
            // Conserva su nombre: es un hidruro retenido de P-23.7.
            frames.push(web.frame(&order, Hydride::Endings { before: "adamant".into(), length: 0 }));
            continue;
        }
        if plain && order.len() == 8 && descriptor == "pentacyclo[4.2.0.0^{2,5}.0^{3,8}.0^{4,7}]" {
            frames.push(web.frame(&order, Hydride::Endings { before: "cub".into(), length: 0 }));
            continue;
        }
        let before = format!("{}{descriptor}", web.replaced(&order));
        let frame = web.frame(&order, Hydride::Endings { before, length: order.len() });
        frames.push(Frame { alternative: fusible || work.cut, ..frame });
    }
    Some(frames)
}

/// Si hay dos anillos de cinco o más unidos por **un** enlace: entonces la norma prefiere el nombre de
/// fusión, con sus puentes si los hay, al de von Baeyer (P-52.2.4.3).
fn fusible(web: &Web) -> bool {
    // El camino más corto de un vecino a otro sin pasar por el enlace compartido.
    let around = |from: usize, to: usize, without: &[usize]| -> Option<Vec<usize>> {
        let mut before = vec![usize::MAX; web.len()];
        let mut queue = std::collections::VecDeque::from([from]);
        before[from] = from;
        while let Some(at) = queue.pop_front() {
            if at == to {
                let mut path = vec![to];
                while path[path.len() - 1] != from {
                    path.push(before[path[path.len() - 1]]);
                }
                return Some(path);
            }
            for &next in &web.near[at] {
                if before[next] == usize::MAX && !without.contains(&next) {
                    before[next] = at;
                    queue.push_back(next);
                }
            }
        }
        None
    };
    let others = |atom: usize, than: usize| web.near[atom].iter().copied().filter(move |o| *o != than);
    (0..web.len()).flat_map(|a| web.near[a].iter().map(move |b| (a, *b))).filter(|(a, b)| a < b).any(
        |(a, b)| {
            let mut rings: Vec<Vec<usize>> = Vec::new();
            for (x, y) in others(a, b).flat_map(|x| others(b, a).map(move |y| (x, y))) {
                rings.extend(around(x, y, &[a, b]).filter(|path| path.len() >= 3));
            }
            let apart = |one: &Vec<usize>, two: &Vec<usize>| !one.iter().any(|atom| two.contains(atom));
            rings.iter().enumerate().any(|(i, one)| rings[..i].iter().any(|two| apart(one, two)))
        },
    )
}

/// Un tramo entre dos átomos con más de dos vecinos.
struct Span {
    ends: [usize; 2],
    inner: Vec<usize>,
}

/// Los ciclos simples más largos, cada uno una vez (P-23.2.5.1.1).
///
/// Se buscan en el grafo de los átomos ramificados, con cada tramo de átomos de paso como un solo
/// enlace: una ciclodextrina son doce cruces, aunque tenga cuarenta y ocho átomos de anillo.
fn main_rings(web: &Web, work: &mut Work) -> Vec<Vec<usize>> {
    let branched = |atom: usize| web.near[atom].len() > 2;
    let mut spans: Vec<Span> = Vec::new();
    for head in (0..web.len()).filter(|atom| branched(*atom)) {
        for first in &web.near[head] {
            let (mut before, mut at, mut inner) = (head, *first, Vec::new());
            while !branched(at) {
                inner.push(at);
                let Some(next) = web.near[at].iter().find(|next| **next != before) else { break };
                (before, at) = (at, *next);
            }
            // Cada tramo se recorre dos veces, una por cabeza: vale la primera.
            let twin = spans.iter().any(|one| {
                let ends = one.ends == [at, head];
                ends && one.inner.len() == inner.len() && one.inner.iter().eq(inner.iter().rev())
            });
            if !twin {
                spans.push(Span { ends: [head, at], inner });
            }
        }
    }
    let mut near: Vec<Vec<usize>> = vec![Vec::new(); web.len()];
    for (at, span) in spans.iter().enumerate() {
        near[span.ends[0]].push(at);
        if span.ends[1] != span.ends[0] {
            near[span.ends[1]].push(at);
        }
    }
    let mut search = Rings { spans: &spans, near: &near, best: Vec::new(), longest: 0, size: web.len() };
    for first in (0..web.len()).filter(|atom| branched(*atom)) {
        let mut seen = vec![false; web.len()];
        seen[first] = true;
        search.walk(first, first, &mut Vec::new(), &mut seen, 1, work);
    }
    let atoms = |path: &Vec<usize>| {
        let mut out = Vec::new();
        let mut at = spans[path[0]].ends[0];
        // El primero se empieza por la cabeza que no comparte con el segundo.
        if let [one, two, ..] = path[..] {
            if spans[two].ends.contains(&at)
                && !(spans[two].ends.contains(&spans[one].ends[1]) && path.len() == 2)
            {
                at = spans[one].ends[1];
            }
        }
        for one in path {
            let span = &spans[*one];
            out.push(at);
            if span.ends[0] == at {
                out.extend(&span.inner);
                at = span.ends[1];
            } else {
                out.extend(span.inner.iter().rev());
                at = span.ends[0];
            }
        }
        out
    };
    search.best.iter().map(atoms).collect()
}

struct Rings<'a> {
    spans: &'a [Span],
    near: &'a [Vec<usize>],
    best: Vec<Vec<usize>>,
    longest: usize,
    size: usize,
}

impl Rings<'_> {
    /// Sigue un camino que salió de `first` y va por `last`, con `count` átomos puestos.
    fn walk(
        &mut self,
        first: usize,
        last: usize,
        path: &mut Vec<usize>,
        seen: &mut Vec<bool>,
        count: usize,
        work: &mut Work,
    ) {
        if work.spent() {
            return;
        }
        for &one in &self.near[last] {
            let span = &self.spans[one];
            if path.last() == Some(&one) || path.contains(&one) {
                continue;
            }
            let next = if span.ends[0] == last { span.ends[1] } else { span.ends[0] };
            let length = count + span.inner.len();
            if next == first {
                // Cada ciclo sale en los dos sentidos: vale el que empieza por el tramo menor.
                let whole = path.is_empty() || path[0] < one;
                if whole && length >= self.longest && length > 2 {
                    if length > self.longest {
                        self.best.clear();
                        self.longest = length;
                    }
                    self.best.push([&path[..], &[one]].concat());
                }
            } else if next > first && !seen[next] && self.hope(first, next, seen, length + 1) >= self.longest
            {
                seen[next] = true;
                path.push(one);
                self.walk(first, next, path, seen, length + 1, work);
                path.pop();
                seen[next] = false;
            }
        }
    }

    /// Cuánto podría llegar a medir: lo puesto y todo lo que aún se alcanza sin volver a pasar.
    fn hope(&self, first: usize, from: usize, seen: &[bool], count: usize) -> usize {
        if self.longest == 0 {
            return self.size;
        }
        let mut reached = seen.to_vec();
        reached[from] = true;
        let (mut open, mut more, mut home) = (vec![from], 0, false);
        let mut used = vec![false; self.spans.len()];
        while let Some(at) = open.pop() {
            for &one in self.near[at].iter() {
                let span = &self.spans[one];
                let next = if span.ends[0] == at { span.ends[1] } else { span.ends[0] };
                home |= next == first;
                if next < first || (reached[next] && next != first && !open.contains(&next)) || used[one] {
                    continue;
                }
                used[one] = true;
                more += span.inner.len();
                if !reached[next] {
                    reached[next] = true;
                    more += 1;
                    open.push(next);
                }
            }
        }
        if home {
            count + more
        } else {
            0
        }
    }
}

type Baeyer = (Vec<usize>, String);
/// Los criterios de P-23.2.5.1 y P-23.3.1, en su orden; lo mayor va en negativo.
type BaeyerKey = (isize, usize, Vec<isize>, Vec<usize>, Vec<Vec<usize>>, Vec<usize>, Vec<Vec<usize>>);

/// Un puente: sus átomos y las cabezas de las que sale, en el mismo sentido.
#[derive(Clone)]
struct Bridge {
    inner: Vec<usize>,
    ends: [usize; 2],
}

/// Los caminos más largos por átomos sin poner que unen dos ya puestos.
fn longest_bridges(web: &Web, placed: &[bool], work: &mut Work) -> Vec<Bridge> {
    let mut best: Vec<Bridge> = Vec::new();
    for head in (0..web.len()).filter(|a| placed[*a]) {
        for first in web.near[head].iter().filter(|a| !placed[**a]) {
            let mut open = vec![vec![*first]];
            while let Some(path) = open.pop() {
                if work.spent() {
                    return Vec::new();
                }
                for next in &web.near[path[path.len() - 1]] {
                    if placed[*next] {
                        let longest = best.first().map_or(1, |one| one.inner.len());
                        // Cada puente se encuentra dos veces, una por cabeza: vale una.
                        if *next <= head || path.len() < longest {
                            continue;
                        }
                        if path.len() > longest {
                            best.clear();
                        }
                        best.push(Bridge { inner: path.clone(), ends: [head, *next] });
                    } else if !path.contains(next) {
                        open.push([&path[..], &[*next]].concat());
                    }
                }
            }
        }
    }
    best
}

/// Reparte los átomos que quedan en puentes secundarios, los más largos primero.
fn shared_out(
    web: &Web,
    placed: &mut Vec<bool>,
    bridges: &mut Vec<Bridge>,
    found: &mut Vec<Vec<Bridge>>,
    work: &mut Work,
) {
    if placed.iter().all(|one| *one) {
        found.push(bridges.clone());
        return;
    }
    let mut options = longest_bridges(web, placed, work);
    if options.is_empty() || work.spent() || found.len() >= 64 {
        work.cut |= found.len() >= 64;
        return;
    }
    let clash = |one: &Bridge, two: &Bridge| one.inner.iter().any(|atom| two.inner.contains(atom));
    // Uno que no comparte átomos con ningún otro tiene que estar, y da igual cuándo: se ponen todos
    // juntos. Si no hay ninguno, o está el primero o está uno de los que lo impiden.
    let free: Vec<Bridge> = (0..options.len())
        .filter(|at| (0..options.len()).all(|other| other == *at || !clash(&options[*at], &options[other])))
        .map(|at| options[at].clone())
        .collect();
    let choices: Vec<Vec<Bridge>> = if free.is_empty() {
        let first = options[0].clone();
        options.retain(|one| clash(one, &first));
        options.into_iter().map(|one| vec![one]).collect()
    } else {
        vec![free]
    };
    for choice in choices {
        let count = choice.len();
        choice.iter().flat_map(|one| &one.inner).for_each(|atom| placed[*atom] = true);
        bridges.extend(choice);
        shared_out(web, placed, bridges, found, work);
        for one in bridges.drain(bridges.len() - count..) {
            one.inner.iter().for_each(|atom| placed[*atom] = false);
        }
    }
}

fn bridged(web: &Web, ring: &[usize], out: &mut Vec<(BaeyerKey, Baeyer)>, work: &mut Work) {
    let mut placed = vec![false; web.len()];
    ring.iter().for_each(|atom| placed[*atom] = true);
    let mut mains = longest_bridges(web, &placed, work);
    let next_in_ring = |a: usize, b: usize| {
        let at = |atom: usize| ring.iter().position(|one| *one == atom).unwrap_or(0);
        let (one, two) = (at(a).min(at(b)), at(a).max(at(b)));
        two - one == 1 || (one == 0 && two == ring.len() - 1)
    };
    if mains.is_empty() {
        for a in ring {
            for b in web.near[*a].iter().filter(|b| *b > a && placed[**b] && !next_in_ring(*a, **b)) {
                mains.push(Bridge { inner: Vec::new(), ends: [*a, *b] });
            }
        }
    }
    for main in &mains {
        main.inner.iter().for_each(|atom| placed[*atom] = true);
        let mut plans = Vec::new();
        shared_out(web, &mut placed, &mut Vec::new(), &mut plans, work);
        main.inner.iter().for_each(|atom| placed[*atom] = false);
        for plan in plans {
            numbered(web, ring, main, &plan, out);
            work.steps += 4;
            if work.steps >= STEPS {
                return;
            }
        }
    }
}

/// Las cuatro numeraciones de un reparto: por cada cabeza y en cada sentido.
fn numbered(web: &Web, ring: &[usize], main: &Bridge, plan: &[Bridge], out: &mut Vec<(BaeyerKey, Baeyer)>) {
    let size = ring.len();
    let spot =
        |order: &[usize], atom: usize| order.iter().position(|one| *one == atom).map_or(0, |at| at + 1);
    // Los enlaces que no van por ningún puente son puentes sin átomos.
    let mut used: Vec<(usize, usize)> = Vec::new();
    let mut walk = |path: &[usize]| used.extend(path.windows(2).map(|w| (w[0].min(w[1]), w[0].max(w[1]))));
    walk(&[ring, &ring[..1]].concat());
    for one in plan.iter().chain([main]) {
        walk(&[&one.ends[..1], &one.inner, &one.ends[1..]].concat());
    }
    let mut plan = plan.to_vec();
    for a in 0..web.len() {
        for b in web.near[a].iter().filter(|b| **b > a && !used.contains(&(a, **b))) {
            plan.push(Bridge { inner: Vec::new(), ends: [a, *b] });
        }
    }
    for flip in [false, true] {
        for forward in [false, true] {
            let ends = if flip { [main.ends[1], main.ends[0]] } else { main.ends };
            let start = spot(ring, ends[0]) - 1;
            let step = |by: usize| if forward { (start + by) % size } else { (start + size - by) % size };
            let mut order: Vec<usize> = (0..size).map(|by| ring[step(by)]).collect();
            let far = spot(&order, ends[1]) - 1;
            let (long, short) = (far - 1, size - far - 1);
            if long < short {
                continue;
            }
            // Los del puente principal siguen desde la cabeza 1.
            let mut inner = main.inner.clone();
            if flip {
                inner.reverse();
            }
            order.extend(inner);
            let core = order.len();
            // En qué sitio va cada átomo ya puesto; el cero es que aún no lo está.
            let mut spots = vec![0; web.len()];
            order.iter().enumerate().for_each(|(at, atom)| spots[*atom] = at + 1);
            // Primero los independientes, desde la cabeza de número más alto; luego, los que salen
            // de otro puente secundario.
            let mut waiting: Vec<&Bridge> = plan.iter().collect();
            let mut cited: Vec<(bool, usize, [usize; 2])> = Vec::new();
            while !waiting.is_empty() {
                let ready = |one: &&Bridge| one.ends.iter().all(|end| spots[*end] > 0);
                let at = |one: &Bridge| {
                    let mut at = one.ends.map(|end| spots[end]);
                    at.sort_unstable();
                    at
                };
                let next = waiting.iter().enumerate().filter(|(_, one)| ready(one)).max_by_key(|(_, one)| {
                    let at = at(one);
                    (at[1] <= core, at[1], at[0], one.inner.len())
                });
                let Some((index, one)) = next.map(|(index, one)| (index, *one)) else { return };
                waiting.remove(index);
                let heads = at(one);
                let mut inner = one.inner.clone();
                if spots[one.ends[0]] != heads[1] {
                    inner.reverse();
                }
                inner.iter().enumerate().for_each(|(at, atom)| spots[*atom] = order.len() + at + 1);
                order.extend(inner);
                cited.push((heads[1] > core, one.inner.len(), heads));
            }
            cited.sort_by_key(|(dependent, length, at)| (*dependent, std::cmp::Reverse(*length), *at));
            let mut supers: Vec<usize> = cited.iter().flat_map(|(_, _, at)| *at).collect();
            supers.sort_unstable();
            let (all, each) = web.hetero(&order);
            let key = (
                -(main.inner.len() as isize),
                long - short,
                cited.iter().map(|(_, length, _)| -(*length as isize)).collect(),
                supers,
                cited.iter().map(|(_, _, at)| at.to_vec()).collect(),
                all,
                each,
            );
            // Sólo queda la mejor, y sus empates: de un fulereno abierto salen decenas de miles.
            match out.first().map(|(best, _)| key.cmp(best)) {
                Some(std::cmp::Ordering::Greater) => continue,
                Some(std::cmp::Ordering::Less) => out.clear(),
                _ => {}
            }
            let secondary: String =
                cited.iter().map(|(_, length, at)| format!(".{length}^{{{},{}}}", at[0], at[1])).collect();
            let rings = web.edges + 1 - web.len();
            let word = if rings == 2 { "bi".into() } else { number(rings) };
            let descriptor = format!("{word}cyclo[{long}.{short}.{}{secondary}]", main.inner.len());
            out.push((key, (order, descriptor)));
        }
    }
}

/// La raíz con sus terminaciones: `hex-2-eno`, `hexa-1,3-dieno`, `pent-1-en-3-ino`.
pub fn endings(before: &str, length: usize, bonds: &[(Label, Label, i32)], locate: bool) -> String {
    let stem = format!("{before}{}", root(length));
    let round = before.ends_with("cyclo").then_some(length);
    ended(&stem, bonds, locate, round).unwrap_or_else(|| format!("{stem}ane"))
}

/// Las de un espirano, detrás del corchete: «espiro[fluoreno-9,1'-ciclohexan]-2'-eno» (P-31.1.5.2).
pub fn endings_after(stem: &str, bonds: &[(Label, Label, i32)]) -> String {
    let one = bonds.iter().filter(|(_, _, order)| *order == 2).count() == 1;
    let only = bonds.len() == 1;
    let cut = if one || only { without_e(stem) } else { stem.to_owned() };
    match ended(&cut, bonds, true, None) {
        // «…nonano]-6,6'-dieno»: aquí no hay «a» de enlace.
        Some(text) => text.replacen(&format!("{cut}a-"), &format!("{cut}-"), 1),
        None => stem.to_owned(),
    }
}

fn ended(stem: &str, bonds: &[(Label, Label, i32)], locate: bool, round: Option<usize>) -> Option<String> {
    let of = |order: i32| -> Vec<String> {
        let some = bonds.iter().filter(|(_, _, o)| *o == order);
        some.map(|(low, high, _)| {
            let round = round.is_some_and(|length| low.is_one() && *high == Label::new(length));
            if low.next_is(high) || round {
                low.to_string()
            } else {
                format!("{low}({high})")
            }
        })
        .collect()
    };
    let (doubles, triples) = (of(2), of(3));
    if doubles.is_empty() && triples.is_empty() {
        return None;
    }
    let part = |at: &[String], word: &str| {
        let locants = if locate { format!("-{}-", at.join(",")) } else { String::new() };
        format!("{locants}{}{word}", times(at.len()))
    };
    let several = doubles.len() > 1 || (doubles.is_empty() && triples.len() > 1);
    let link = if several { "a" } else { "" };
    Some(match (doubles.is_empty(), triples.is_empty()) {
        (false, true) => format!("{stem}{link}{}", part(&doubles, "ene")),
        (true, false) => format!("{stem}{link}{}", part(&triples, "yne")),
        // La «e» sólo cae si lo que sigue empieza por vocal: «-en-4-ino», «-eno-5,11-diino».
        _ => {
            let double = if triples.len() == 1 { "en" } else { "ene" };
            format!("{stem}{link}{}{}", part(&doubles, double), part(&triples, "yne"))
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_table_is_read_whole_and_every_skeleton_is_a_ring_system() {
        let all = templates();
        // Los que se deducen ya no están aquí: los comprueba `fusion` contra `fused_check.txt`.
        let rows =
            include_str!("rings.txt").lines().filter(|line| line.contains('|') && !line.starts_with('#'));
        assert_eq!(all.len(), rows.count());
        for one in all {
            assert!(one.edges > one.labels.len(), "{}", one.name);
            assert!(one.near.iter().all(|near| (2..=3).contains(&near.len())), "{}", one.name);
            let mut labels = one.labels.clone();
            labels.sort();
            labels.dedup();
            assert_eq!(labels.len(), one.labels.len(), "{}", one.name);
            // Sólo el carbono de fusión lleva letra: un heteroátomo tiene número propio, como en la
            // indolizina.
            let lettered = |label: &Label| label.to_string().ends_with(|c: char| c.is_ascii_lowercase());
            assert!(one.labels.iter().zip(&one.z).all(|(l, z)| *z == 6 || !lettered(l)), "{}", one.name);
        }
    }

    /// Dos plantillas con el mismo esqueleto serían dos nombres para una misma molécula.
    #[test]
    fn no_two_templates_are_the_same_skeleton() {
        for (at, one) in templates().iter().enumerate() {
            let web = Web {
                atoms: (0..one.labels.len()).collect(),
                z: one.z.clone(),
                near: one.near.clone(),
                edges: one.edges,
            };
            for other in &templates()[at + 1..] {
                if (other.labels.len(), other.edges) == (one.labels.len(), one.edges) {
                    let mut found = Vec::new();
                    place(other, &web, &mut Vec::new(), &mut found);
                    assert!(found.is_empty(), "{} y {}", one.name, other.name);
                }
            }
        }
    }

    #[test]
    fn the_endings_say_where_the_multiple_bonds_are() {
        let bond = |low, high, order| (Label::new(low), Label::new(high), order);
        assert_eq!(endings("", 6, &[], true), "hexane");
        assert_eq!(endings("", 6, &[bond(1, 2, 2), bond(3, 4, 2)], true), "hexa-1,3-diene");
        assert_eq!(endings("", 5, &[bond(1, 2, 2), bond(3, 4, 3)], true), "pent-1-en-3-yne");
        assert_eq!(endings("bicyclo[4.4.0]", 10, &[bond(1, 6, 2)], true), "bicyclo[4.4.0]dec-1(6)-ene");
        assert_eq!(endings("cyclo", 6, &[bond(1, 6, 2)], true), "cyclohex-1-ene");
    }
}
