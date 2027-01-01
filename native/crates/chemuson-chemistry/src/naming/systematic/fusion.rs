//! Nombres de los sistemas de anillos fusionados (P-25.1 a P-25.3, P-52.2.4).
//!
//! Se buscan en el sistema todos los trozos que tienen nombre por sí solos; el más antiguo es el
//! progenitor y los demás se le unen, cada uno con los números y las letras de los lados que comparten.
//! Lo que no se puede decir así se deja sin decir: quien llama tiene la nomenclatura de von Baeyer.

use std::cell::RefCell;
use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use super::layout::{around, Fused, Numbering};
use super::skeleton::{monocycle, place, templates, Hydride, Web, REPLACEMENT};
use super::words::{listed, number, root, times, times_complex, Label};

/// Los criterios de P-25.3.2.4 en su orden; lo mayor, al revés. El nombre sólo separa lo que empata.
type Seniority = (
    (usize, Reverse<usize>, Vec<Reverse<usize>>, Reverse<usize>, Reverse<usize>, Vec<Reverse<usize>>),
    (Reverse<usize>, Vec<Label>, Vec<Vec<Label>>, Vec<Label>, String),
);

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    Benzo,
    Carbocycle,
    Heterocycle,
    System,
}

/// Un trozo con nombre propio.
#[derive(Clone, Debug)]
struct Component {
    mask: u32,
    kind: Kind,
    name: String,
    prefix: String,
    key: Seniority,
    ways: Vec<Numbering>,
}

/// El orden de P-25.3.2.4 (a), que no es el de los prefijos: el nitrógeno va el primero.
const FIRST: [u8; 22] = [7, 9, 17, 35, 53, 8, 16, 34, 52, 15, 33, 51, 83, 14, 32, 50, 82, 5, 13, 31, 49, 81];

/// Las raíces que se acortan delante (P-25.3.2.2.3).
const SHORT: [(&str, &str); 8] = [
    ("anthracene", "anthra"),
    ("naphthalene", "naphtho"),
    ("phenanthrene", "phenanthro"),
    ("furan", "furo"),
    ("imidazole", "imidazo"),
    ("pyridine", "pyrido"),
    ("pyrimidine", "pyrimido"),
    ("thiophene", "thieno"),
];

/// Con P o As en el sitio del N (tabla 2.9).
const SWAPPED: [(&str, &str, &str); 8] = [
    ("acridine", "acridophosphine", "acridarsine"),
    ("indole", "phosphindole", "arsindole"),
    ("indolizine", "phosphindolizine", "arsindolizine"),
    ("isoindole", "isophosphindole", "isoarsindole"),
    ("isoquinoline", "isophosphinoline", "isoarsinoline"),
    ("phenanthridine", "phosphanthridine", "arsanthridine"),
    ("quinoline", "phosphinoline", "arsinoline"),
    ("quinolizine", "phosphinolizine", "arsinolizine"),
];

/// Las letras de un nombre sin lo que lleva entre corchetes: por ellas se alfabetiza.
fn bare(text: &str) -> String {
    let mut depth = 0;
    let kept = text.chars().filter(|c| {
        match c {
            '[' => depth += 1,
            ']' => depth -= 1,
            _ => return depth == 0 && c.is_ascii_lowercase(),
        }
        false
    });
    kept.collect()
}

/// Por qué orden se citan: las letras, y si son las mismas, los números de sus heteroátomos.
fn cited_by(head: &str) -> (String, String) {
    (bare(head), head.to_owned())
}

/// `1,3-tiazol` → (`1,3`, `tiazol`).
fn split(name: &str) -> (Option<&str>, &str) {
    match name.split_once('-') {
        Some((at, rest)) if at.starts_with(|c: char| c.is_ascii_digit()) => (Some(at), rest),
        _ => (None, name),
    }
}

/// Dentro de un nombre de fusión, los números de un componente van entre corchetes: `[1,3]tiazol`.
pub fn boxed(name: &str) -> String {
    match split(name) {
        (Some(at), rest) => format!("[{at}]{rest}"),
        _ => name.to_owned(),
    }
}

fn prefix(name: &str) -> String {
    let (_, word) = split(name);
    if let Some((_, short)) = SHORT.iter().find(|(long, _)| *long == word) {
        return (*short).to_owned();
    }
    let name = boxed(name);
    for (long, short) in [("benzofuran", "benzofuro"), ("benzothiophene", "benzothieno")] {
        if word == long {
            return name.replace(long, short);
        }
    }
    format!("{}o", name.strip_suffix('e').unwrap_or(&name))
}

fn is_vowel(text: &str) -> bool {
    text.starts_with(['a', 'e', 'i', 'o', 'u'])
}

pub struct Namer<'a> {
    web: &'a Fused<'a>,
    /// Por dónde se tocan dos trozos, ya mirado.
    links: RefCell<BTreeMap<(u32, u32), Link>>,
}

/// Los átomos que comparten dos componentes, seguidos; nada si no se tocan, y error si se tocan por más
/// de un sitio.
type Link = Result<Option<Rc<Vec<usize>>>, ()>;

/// Cuántos repartos de los anillos se miran como mucho.
const SPLITS: usize = 20_000;

impl<'a> Namer<'a> {
    pub fn new(web: &'a Fused<'a>) -> Namer<'a> {
        Namer { web, links: RefCell::default() }
    }

    fn sub(&self, mask: u32) -> Web<'_> {
        let atoms = self.web.atoms(mask);
        let inside = |a: usize, b: usize| {
            let of = &self.web.of_bond[&super::layout::pair(a, b)];
            of.iter().any(|(ring, _)| mask >> ring & 1 == 1)
        };
        let near: Vec<Vec<usize>> = atoms
            .iter()
            .map(|a| {
                let all = self.web.near[*a].iter().filter(|b| inside(*a, **b));
                all.filter_map(|b| atoms.iter().position(|one| one == b)).collect()
            })
            .collect();
        Web {
            z: atoms.iter().map(|a| self.web.z[*a]).collect(),
            edges: near.iter().map(Vec::len).sum::<usize>() / 2,
            atoms,
            near,
            stop: self.web.stop,
        }
    }

    /// El contorno desde el 1 y hacia donde está el 2.
    fn outlined(&self, mask: u32, labels: BTreeMap<usize, Label>) -> Numbering {
        let mut outline = self.web.outline(mask, false);
        let at = |label: &Label| outline.iter().position(|atom| labels[atom] == *label);
        let (one, two) = (at(&Label::new(1)).unwrap_or(0), at(&Label::new(2)).unwrap_or(1));
        outline.rotate_left(one);
        if (two + outline.len() - one) % outline.len() != 1 {
            outline[1..].reverse();
        }
        Numbering { outline, labels }
    }

    fn rings_of(&self, mask: u32) -> Vec<usize> {
        Fused::members(mask).collect()
    }

    fn is_carbon(&self, mask: u32) -> bool {
        self.web.atoms(mask).iter().all(|a| self.web.z[*a] == 6)
    }

    fn size(&self, ring: usize) -> usize {
        self.web.rings[ring].len()
    }

    /// Los lados de un anillo por los que toca a otros de este conjunto, y a cuál.
    fn touching(&self, mask: u32, ring: usize) -> Vec<(usize, usize)> {
        let sides = around(&self.web.rings[ring]).enumerate().filter_map(|(at, (a, b))| {
            let of = &self.web.of_bond[&super::layout::pair(a, b)];
            of.iter().find(|(one, _)| *one != ring && mask >> one & 1 == 1).map(|(one, _)| (at, *one))
        });
        sides.collect()
    }

    /// Si los anillos van en cadena sin tocarse de otra manera, los giros de los de en medio: 0 recto,
    /// 1 y -1 a un lado y a otro. Sólo para anillos de seis.
    fn turns(&self, mask: u32) -> Option<Vec<i32>> {
        let rings = self.rings_of(mask);
        if rings.iter().any(|ring| self.size(*ring) != 6) {
            return None;
        }
        let ends: Vec<usize> =
            rings.iter().copied().filter(|ring| self.touching(mask, *ring).len() == 1).collect();
        if ends.len() != 2 {
            return None;
        }
        let (mut out, mut before, mut at) = (Vec::new(), ends[0], self.touching(mask, ends[0])[0].1);
        let mut count = 2;
        while at != ends[1] {
            let sides = self.touching(mask, at);
            let [one, two] = sides[..] else { return None };
            let (from, to) = if one.1 == before { (one, two) } else { (two, one) };
            out.push(match (to.0 + 6 - from.0) % 6 {
                3 => 0,
                2 => 1,
                4 => -1,
                _ => return None,
            });
            (before, at) = (at, to.1);
            count += 1;
        }
        (count == rings.len()).then_some(out)
    }

    /// Los hidrocarburos que se nombran por su forma (P-25.1.2).
    fn shaped(&self, mask: u32) -> Option<String> {
        let rings = self.rings_of(mask);
        let count = rings.len();
        if !self.is_carbon(mask) {
            return None;
        }
        if let [one, two] = rings[..] {
            let (one, two) = (self.size(one), self.size(two));
            return (one == two && one != 6 && one > 4).then(|| format!("{}alene", root(one)));
        }
        if let Some(turns) = self.turns(mask).filter(|_| count >= 4) {
            let bent: Vec<usize> = (0..turns.len()).filter(|at| turns[*at] != 0).collect();
            let stem = number(count);
            if bent.is_empty() {
                return Some(format!("{}cene", stem));
            }
            if let [at] = bent[..] {
                // Cada brazo cuenta el anillo del codo.
                let (one, two) = (at + 2, count - at - 1);
                return (one.abs_diff(two) <= 1).then(|| format!("{stem}phene"));
            }
            let same = turns.iter().all(|turn| *turn == turns[0]);
            return (count >= 6 && same).then(|| format!("{stem}helicene"));
        }
        // Un anillo par con bencenos, o naftalenos, en lados alternos.
        let center = *rings.iter().max_by_key(|ring| self.touching(mask, **ring).len())?;
        let arms = self.touching(mask, center);
        if self.size(center) != 2 * arms.len() || rings.iter().any(|r| *r != center && self.size(*r) != 6) {
            return None;
        }
        let next = |ring: usize| -> Vec<(usize, usize)> { self.touching(mask, ring) };
        if arms.iter().all(|(_, ring)| next(*ring).len() == 1) && count == arms.len() + 1 {
            return Some(if arms.len() == 2 {
                "biphenylene".into()
            } else {
                format!("{}phenylene", times(arms.len()))
            });
        }
        let straight = arms.iter().all(|(_, ring)| {
            let sides = next(*ring);
            matches!(sides[..], [a, b] if (a.0 + 6 - b.0) % 6 == 3)
        });
        (straight && arms.len() >= 3 && count == 2 * arms.len() + 1)
            .then(|| format!("{}naphthylene", times(arms.len())))
    }

    /// Dos bencenos a los lados de un anillo con dos heteroátomos enfrentados (P-25.2.2.2 y .3).
    fn flanked(&self, mask: u32) -> Option<String> {
        if self.rings_of(mask).len() != 3 || self.turns(mask)? != [0] {
            return None;
        }
        let middle = self.rings_of(mask).into_iter().find(|r| self.touching(mask, *r).len() == 2)?;
        let atoms = &self.web.rings[middle];
        let all: Vec<u8> = self.web.atoms(mask).iter().map(|a| self.web.z[*a]).filter(|z| *z != 6).collect();
        let own: Vec<u8> = atoms.iter().map(|a| self.web.z[*a]).filter(|z| *z != 6).collect();
        let free = atoms.iter().filter(|a| self.web.shared(mask, **a) == 1);
        if all.len() != 2 || own.len() != 2 || free.filter(|a| self.web.z[**a] != 6).count() != 2 {
            return None;
        }
        let word = |z: u8| REPLACEMENT.iter().find(|(one, _)| *one == z).map(|(_, word)| *word);
        let pair = [own[0].min(own[1]), own[0].max(own[1])];
        if own[0] == own[1] {
            return [8, 16, 34, 52, 15, 33, 14, 5]
                .contains(&own[0])
                .then(|| word(own[0]).map(|word| format!("{}anthrene", word.trim_end_matches('a'))))?;
        }
        // Las parejas que da la norma; con otras no consta que el nombre valga.
        const PAIRS: [[u8; 2]; 14] = [
            [7, 8],
            [7, 16],
            [7, 34],
            [7, 52],
            [7, 15],
            [7, 33],
            [8, 16],
            [8, 34],
            [8, 52],
            [8, 15],
            [8, 33],
            [8, 51],
            [16, 33],
            [15, 16],
        ];
        if !PAIRS.contains(&pair) {
            return None;
        }
        let name = self.ring_name(1 << middle)?;
        let (_, stem) = split(&name);
        Some(format!("phen{}{stem}", if is_vowel(stem) { "" } else { "o" }))
    }

    /// El nombre de un anillo con heteroátomos, como componente.
    fn ring_name(&self, mask: u32) -> Option<String> {
        let web = self.sub(mask);
        let frames = monocycle(&web);
        let size = web.atoms.len();
        if size > 10 {
            // P-25.2.2.1.2: «1,8-dioxaciclooctadecina», con los números juntos delante.
            let labels = &frames.first()?.atoms;
            let of = |z: u8| -> Vec<Label> {
                let mut all: Vec<Label> =
                    labels.iter().filter(|(a, _)| self.web.z[*a] == z).map(|(_, l)| l.clone()).collect();
                all.sort();
                all
            };
            let each: Vec<(&str, Vec<Label>)> = REPLACEMENT.iter().map(|(z, word)| (*word, of(*z))).collect();
            let words: String =
                each.iter().filter(|(_, at)| !at.is_empty()).map(|(w, at)| times(at.len()) + w).collect();
            let at: Vec<Label> = each.into_iter().flat_map(|(_, at)| at).collect();
            return Some(format!("{}-{words}cyclo{}ine", listed(&at), root(size)));
        }
        match &frames.first()?.hydride {
            Hydride::Mancude { name, .. } => Some(name.clone()),
            _ => None,
        }
    }

    fn component(&self, mask: u32, pairs: &[u32]) -> Option<Component> {
        let rings = self.rings_of(mask);
        let carbon = self.is_carbon(mask);
        let mut row = None;
        let (kind, name, ways) = if let [ring] = rings[..] {
            let atoms = &self.web.rings[ring];
            let size = atoms.len();
            if carbon {
                let mut ways = Vec::new();
                for start in 0..size {
                    for back in [false, true] {
                        let step = |by: usize| if back { start + size - by } else { start + by };
                        let outline: Vec<usize> = (0..size).map(|by| atoms[step(by) % size]).collect();
                        let labels = outline.iter().enumerate().map(|(at, a)| (*a, Label::new(at + 1)));
                        ways.push(Numbering { labels: labels.collect(), outline });
                    }
                }
                let kind = if size == 6 { Kind::Benzo } else { Kind::Carbocycle };
                (kind, format!("[{size}]annulene"), ways)
            } else {
                let frames = monocycle(&self.sub(mask));
                let ways =
                    frames.into_iter().map(|frame| self.outlined(mask, frame.atoms.into_iter().collect()));
                (Kind::Heterocycle, self.ring_name(mask)?, ways.collect())
            }
        } else if let Some((name, ways)) = self.retained(mask) {
            (Kind::System, name, ways)
        } else {
            let mut name = self.shaped(mask).or_else(|| self.flanked(mask));
            let hetero = name.is_none().then(|| self.paired_nitrogens(mask)).flatten();
            let benzo = (name.is_none() && pairs.contains(&mask)).then(|| self.benzo(mask)).flatten();
            if name.is_none() && hetero.is_none() && benzo.is_none() {
                return None;
            }
            let found = self.web.numbered(mask)?;
            row = Some(found.row);
            let first = found.ways.first()?;
            if let Some(word) = hetero {
                let all = self.web.atoms(mask).into_iter().filter(|a| self.web.z[*a] != 6);
                name = Some(format!("{}-{word}", listed(&first.of(all))));
            } else if let Some(word) = benzo {
                let all = self.web.atoms(mask);
                let each = REPLACEMENT
                    .iter()
                    .flat_map(|(z, _)| first.of(all.iter().copied().filter(|a| self.web.z[*a] == *z)));
                name = Some(format!("{}-{word}", listed(&each.collect::<Vec<_>>())));
            }
            (Kind::System, name?, found.ways)
        };
        let row = match row {
            Some(row) => row,
            None if rings.len() == 1 => 1,
            None => self.web.numbered(mask)?.row,
        };
        let atoms = self.web.atoms(mask);
        let first = ways.first()?;
        let of = |z: u8| first.of(atoms.iter().copied().filter(|a| self.web.z[*a] == z));
        let hetero = first.of(atoms.iter().copied().filter(|a| self.web.z[*a] != 6));
        let each: Vec<Vec<Label>> = REPLACEMENT.iter().map(|(z, _)| of(*z)).collect();
        let mut sizes: Vec<Reverse<usize>> = rings.iter().map(|ring| Reverse(self.size(*ring))).collect();
        sizes.sort();
        let fused = atoms.iter().copied().filter(|a| self.web.z[*a] == 6 && self.web.shared(mask, *a) > 1);
        let key = (
            (
                FIRST.iter().position(|z| atoms.iter().any(|a| self.web.z[*a] == *z)).unwrap_or(usize::MAX),
                Reverse(rings.len()),
                sizes,
                Reverse(hetero.len()),
                Reverse(each.iter().filter(|at| !at.is_empty()).count()),
                each.iter().map(|at| Reverse(at.len())).collect(),
            ),
            (Reverse(row), hetero, each, first.of(fused.filter(|a| first.outline.contains(a))), name.clone()),
        );
        let prefix = match kind {
            Kind::Benzo => "benzo".into(),
            Kind::Carbocycle => format!("cyclo{}a", root(atoms.len())),
            _ => prefix(&name),
        };
        Some(Component { mask, kind, name, prefix, key, ways })
    }

    /// Los que conservan su nombre, de la tabla; con P o As donde la tabla 2.9 lo deja.
    fn retained(&self, mask: u32) -> Option<(String, Vec<Numbering>)> {
        let mut web = self.sub(mask);
        let odd: Vec<usize> = (0..web.z.len()).filter(|a| [15, 33].contains(&web.z[*a])).collect();
        let swapped = match odd[..] {
            [] => None,
            [one] if web.z.iter().filter(|z| **z != 6).count() == 1 => {
                Some(std::mem::replace(&mut web.z[one], 7))
            }
            _ => return None,
        };
        for template in templates() {
            // «Ciclopenta[a]fenantreno» se numera a su manera, pero no es un componente.
            if !template.may_be(&web) || (template.name.contains('[') && mask != self.web.whole()) {
                continue;
            }
            let mut found = Vec::new();
            place(template, &web, &mut Vec::new(), &mut found);
            if found.is_empty() {
                continue;
            }
            let name = match swapped {
                None => template.name,
                Some(z) => {
                    let row = SWAPPED.iter().find(|(name, _, _)| *name == template.name)?;
                    if z == 15 {
                        row.1
                    } else {
                        row.2
                    }
                }
            };
            if !template.special || swapped.is_some() {
                return Some((name.to_owned(), self.web.numbered(mask)?.ways));
            }
            let ways = found.into_iter().map(|order| {
                let atoms = order.iter().map(|at| web.atoms[*at]).zip(template.labels.iter().cloned());
                self.outlined(mask, atoms.collect())
            });
            return Some((name.to_owned(), ways.collect()));
        }
        None
    }

    /// Naftiridina y fenantrolina: un nitrógeno en cada anillo de los extremos.
    fn paired_nitrogens(&self, mask: u32) -> Option<&'static str> {
        let rings = self.rings_of(mask);
        let word = match (rings.len(), &self.turns(mask)?[..]) {
            (2, []) => "naphthyridine",
            (3, [1 | -1]) => "phenanthroline",
            _ => return None,
        };
        let odd: Vec<usize> = self.web.atoms(mask).into_iter().filter(|a| self.web.z[*a] != 6).collect();
        let ends = rings.iter().filter(|ring| self.touching(mask, **ring).len() == 1);
        let each = ends.map(|ring| odd.iter().filter(|a| self.web.rings[*ring].contains(a)).count());
        let free = odd.iter().all(|a| self.web.z[*a] == 7 && self.web.shared(mask, *a) == 1);
        (odd.len() == 2 && free && each.into_iter().all(|count| count == 1)).then_some(word)
    }

    /// Un benceno con un heterociclo de cinco o más (P-25.2.2.4), sin sus números.
    fn benzo(&self, mask: u32) -> Option<String> {
        let rings = self.rings_of(mask);
        let [one, two] = rings[..] else { return None };
        let other = match (self.is_benzene(one), self.is_benzene(two)) {
            (true, false) => two,
            (false, true) => one,
            _ => return None,
        };
        if self.size(other) < 5 || self.is_carbon(1 << other) {
            return None;
        }
        let name = self.ring_name(1 << other)?;
        let (_, stem) = split(&name);
        Some(format!("benz{}{stem}", if is_vowel(stem) { "" } else { "o" }))
    }

    fn is_benzene(&self, ring: usize) -> bool {
        self.size(ring) == 6 && self.is_carbon(1 << ring)
    }

    /// Los trozos de anillos que se tocan.
    fn connected(&self) -> BTreeSet<u32> {
        let count = self.web.rings.len();
        let most = if count <= 12 { 10 } else { 5 };
        let near: Vec<u32> = (0..count)
            .map(|ring| {
                self.touching(self.web.whole(), ring).iter().fold(0, |mask, (_, other)| mask | 1 << other)
            })
            .collect();
        let mut all: BTreeSet<u32> = (0..count).map(|ring| 1 << ring).collect();
        let mut open: Vec<u32> = all.iter().copied().collect();
        while let Some(mask) = open.pop() {
            if mask.count_ones() as usize >= most {
                continue;
            }
            let around = Fused::members(mask).fold(0, |all, ring| all | near[ring]) & !mask;
            for ring in Fused::members(around) {
                if all.insert(mask | 1 << ring) {
                    open.push(mask | 1 << ring);
                }
            }
        }
        all
    }

    /// El nombre del sistema entero y sus numeraciones.
    pub fn name(&self) -> Option<(String, Vec<Numbering>)> {
        let whole = self.web.whole();
        if let Some(one) = self.component(whole, &[whole]) {
            return Some((one.name, one.ways));
        }
        // Los bencenos sueltos que quedan junto a un heterociclo forman con él una sola pieza, si no
        // estropean un nombre con varios progenitores o un prefijo multiplicado (P-25.3.5, P-25.3.6).
        let masks = self.connected();
        let plain: Vec<Component> = masks.iter().filter_map(|mask| self.component(*mask, &[])).collect();
        let first = self.solve(&plain);
        let pairs: Vec<u32> = match &first {
            Some(found) => found.loose.clone(),
            None => masks.iter().copied().filter(|mask| self.benzo(*mask).is_some()).collect(),
        };
        let found = if pairs.is_empty() {
            first
        } else {
            let mut all = plain;
            let known: Vec<u32> = all.iter().map(|one| one.mask).collect();
            let new = pairs.iter().filter(|pair| !known.contains(pair));
            all.extend(new.filter_map(|pair| self.component(*pair, &pairs)).collect::<Vec<_>>());
            // Si no caben todos emparejados —dos bencenos en un furano—, los que se pueda.
            let alone = |one: &Component| one.kind == Kind::Benzo && pairs.iter().any(|p| p & one.mask != 0);
            let strict: Vec<Component> = all.iter().filter(|one| !alone(one)).cloned().collect();
            self.solve(&strict).or_else(|| self.solve(&all)).or(first)
        };
        let named = (found?.text, self.web.numbered(whole)?.ways);
        self.web.spend(0).then_some(named)
    }

    fn link(&self, one: u32, two: u32) -> Link {
        let pair = (one.min(two), one.max(two));
        if let Some(known) = self.links.borrow().get(&pair) {
            return known.clone();
        }
        let found = self.touch(one, two);
        self.links.borrow_mut().insert(pair, found.clone());
        found
    }

    fn touch(&self, one: u32, two: u32) -> Link {
        let of = |rings: &[(usize, usize)], mask: u32| rings.iter().any(|(ring, _)| mask >> ring & 1 == 1);
        let bonds = self.web.of_bond.iter().filter(|(_, rings)| of(rings, one) && of(rings, two));
        let mut left: Vec<(usize, usize)> = bonds.map(|(bond, _)| *bond).collect();
        let Some((a, b)) = left.pop() else { return Ok(None) };
        let mut path = vec![a, b];
        while let Some(at) = left
            .iter()
            .position(|(a, b)| [path[0], path[path.len() - 1]].iter().any(|end| a == end || b == end))
        {
            let (a, b) = left.remove(at);
            let last = path[path.len() - 1];
            if a == last || b == last {
                path.push(if a == last { b } else { a });
            } else {
                path.insert(0, if a == path[0] { b } else { a });
            }
        }
        let once: BTreeSet<&usize> = path.iter().collect();
        if left.is_empty() && once.len() == path.len() {
            Ok(Some(Rc::new(path)))
        } else {
            Err(())
        }
    }
}

/// Un reparto del sistema: los progenitores, lo que los une si son varios, y lo demás.
struct Tree {
    nodes: Vec<usize>,
    /// De cada uno, de cuál cuelga y por qué átomos.
    from: Vec<Option<(usize, Rc<Vec<usize>>)>>,
    depth: Vec<usize>,
    parents: usize,
}

struct Found {
    text: String,
    /// Los pares de benceno y heterociclo que deben ir juntos.
    loose: Vec<u32>,
}

/// Un componente unido, con sus números ya elegidos.
#[derive(Clone)]
struct Block {
    part: usize,
    own: Vec<Label>,
    /// Los del componente al que se une; si es el progenitor, sus letras.
    lower: Vec<Label>,
    letters: Vec<usize>,
    /// A cuál de los progenitores.
    of: usize,
    children: Vec<Block>,
    key: Vec<Vec<Label>>,
}

fn letter(at: usize) -> String {
    let one = (b'a' + (at % 26) as u8) as char;
    if at < 26 {
        one.to_string()
    } else {
        format!("{one}{}", at / 26)
    }
}

/// Los lados, cada uno con sus primas: «c'd'».
fn sides(letters: &[usize], primes: usize) -> String {
    letters.iter().map(|at| format!("{}{}", letter(*at), "'".repeat(primes))).collect()
}

fn primed(labels: &[Label], primes: usize) -> String {
    let more = |label: &Label| (0..primes).fold(label.clone(), |label, _| label.primed());
    listed(&labels.iter().map(more).collect::<Vec<_>>())
}

fn sorted<T: Ord + Clone>(items: &[T]) -> Vec<T> {
    let mut out = items.to_vec();
    out.sort();
    out
}

type Rank = (bool, Vec<Reverse<usize>>, Reverse<usize>, usize, Vec<Vec<usize>>);

impl Namer<'_> {
    fn solve(&self, parts: &[Component]) -> Option<Found> {
        let mut kinds: Vec<&Seniority> = parts.iter().map(|one| &one.key).collect();
        kinds.sort();
        kinds.dedup();
        let rank: Vec<usize> = parts.iter().map(|one| kinds.binary_search(&&one.key).unwrap_or(0)).collect();
        // Varios anillos iguales alrededor de un benceno, sin tocarse entre sí, y nada más: el nombre de
        // varios progenitores va antes que el de dos componentes, aunque uno de éstos tenga nombre propio:
        // «benzo[1,2-c:4,5-c']dipirrol», y no «pirrolo[3,4-f]isoindol» (P-25.3.5.3, P-25.3.7).
        let around = |kind: &usize| {
            let same = (0..parts.len()).filter(|at| rank[*at] == *kind);
            let rings: Vec<&Component> = same.map(|at| &parts[at]).collect();
            let atoms: Vec<usize> = rings.iter().flat_map(|one| self.web.atoms(one.mask)).collect();
            let once: BTreeSet<&usize> = atoms.iter().collect();
            let all = rings.iter().fold(0, |all, one| all | one.mask);
            rings.len() > 1
                && rings[0].kind == Kind::Heterocycle
                && once.len() == atoms.len()
                && parts.iter().any(|one| one.kind == Kind::Benzo && one.mask | all == self.web.whole())
        };
        let mut turns: Vec<usize> = (0..kinds.len()).collect();
        turns.sort_by_key(|kind| !around(kind));
        for kind in turns {
            let places: Vec<usize> = (0..parts.len()).filter(|at| rank[*at] == kind).collect();
            let one = &parts[places[0]];
            let size = self.size(one.mask.trailing_zeros() as usize);
            if one.kind == Kind::Benzo || (one.kind == Kind::Carbocycle && size < 7) {
                continue;
            }
            let mut steps = 0;
            for count in (1..=places.len().min(6)).rev() {
                let mut best: Option<(Rank, Vec<Tree>)> = None;
                let mut sets = Vec::new();
                choose(parts, &places, count, 0, &mut Vec::new(), &mut sets);
                for set in sets {
                    if !self.web.spend(parts.len()) {
                        return None;
                    }
                    let taken = set.iter().fold(0, |mask, at| mask | parts[*at].mask);
                    let middles: Vec<Option<usize>> = if count == 1 {
                        vec![None]
                    } else {
                        let touches = |one: &usize| {
                            parts[*one].mask & taken == 0
                                && set.iter().all(|p| {
                                    matches!(self.link(parts[*one].mask, parts[*p].mask), Ok(Some(_)))
                                })
                        };
                        (0..parts.len()).filter(touches).map(Some).collect()
                    };
                    for middle in middles {
                        let fixed: Vec<usize> = set.iter().copied().chain(middle).collect();
                        let mut trees = Vec::new();
                        let apart = fixed.iter().try_fold((Vec::new(), Vec::new()), |(nodes, groups), at| {
                            let groups = self.joined_to(parts, &nodes, &groups, *at)?;
                            Some(([nodes, vec![*at]].concat(), groups))
                        });
                        let Some((mut nodes, groups)) = apart else { continue };
                        self.share_out(parts, count, &mut nodes, &groups, &mut trees, &mut steps);
                        let keyed = trees.into_iter().map(|tree| (attached(&tree, &rank, count), tree));
                        let mut keyed: Vec<(Vec<Vec<usize>>, Tree)> = keyed.collect();
                        let Some(first) = keyed.iter().map(|(key, _)| key.clone()).min() else { continue };
                        keyed.retain(|(key, _)| *key == first);
                        for (key, tree) in keyed {
                            let deepest = tree.depth.iter().copied().max().unwrap_or(0);
                            let at = |depth: usize| tree.depth.iter().filter(|d| **d == depth).count();
                            let place = (
                                deepest > 1,
                                (1..=deepest).map(|depth| Reverse(at(depth))).collect(),
                                Reverse(alike(&tree, &rank)),
                                middle.map_or(0, |at| rank[at]),
                                key,
                            );
                            match &mut best {
                                Some((old, _)) if *old < place => {}
                                Some((old, trees)) if *old == place => trees.push(tree),
                                _ => best = Some((place, vec![tree])),
                            }
                        }
                    }
                }
                // Con el reparto a medias, el mejor de los vistos no es el mejor.
                if steps > SPLITS {
                    self.web.exhaust();
                    return None;
                }
                let Some((_, trees)) = best else { continue };
                if !self.web.spend(trees.len() * parts.len()) {
                    return None;
                }
                let named = trees.iter().map(|tree| (self.written(parts, tree), tree));
                let ((_, text), tree) = named.min_by(|a, b| a.0.cmp(&b.0))?;
                return Some(Found { text, loose: self.loose(parts, tree, &rank) });
            }
        }
        None
    }

    /// A qué grupo queda cada componente si se pone uno más. Nada si con él ya no puede salir un árbol:
    /// se toca con alguno por dos sitios, o cierra una vuelta. Poner más no lo arregla.
    fn joined_to(
        &self,
        parts: &[Component],
        nodes: &[usize],
        groups: &[usize],
        at: usize,
    ) -> Option<Vec<usize>> {
        let mut near = Vec::new();
        for (node, group) in nodes.iter().zip(groups) {
            if self.link(parts[*node].mask, parts[at].mask).ok()?.is_some() {
                if near.contains(group) {
                    return None;
                }
                near.push(*group);
            }
        }
        let new = nodes.len();
        let merged = groups.iter().map(|group| if near.contains(group) { new } else { *group });
        Some(merged.chain([new]).collect())
    }

    /// Reparte en componentes los anillos que faltan, de todas las maneras que dan un árbol.
    fn share_out(
        &self,
        parts: &[Component],
        parents: usize,
        nodes: &mut Vec<usize>,
        groups: &[usize],
        out: &mut Vec<Tree>,
        steps: &mut usize,
    ) {
        *steps += 1;
        if *steps > SPLITS || !self.web.spend(parts.len()) {
            return;
        }
        let taken = nodes.iter().fold(0, |mask, at| mask | parts[*at].mask);
        let left = self.web.whole() & !taken;
        if left == 0 {
            out.extend(self.tree(parts, parents, nodes));
            return;
        }
        let ring = 1 << left.trailing_zeros();
        for (at, part) in parts.iter().enumerate() {
            if part.mask & ring != 0 && part.mask & taken == 0 {
                let Some(groups) = self.joined_to(parts, nodes, groups, at) else { continue };
                nodes.push(at);
                self.share_out(parts, parents, nodes, &groups, out, steps);
                nodes.pop();
            }
        }
    }

    fn tree(&self, parts: &[Component], parents: usize, nodes: &[usize]) -> Option<Tree> {
        let count = nodes.len();
        let mut links: Vec<Vec<Option<Rc<Vec<usize>>>>> = vec![vec![None; count]; count];
        let mut edges = 0;
        for one in 0..count {
            for two in one + 1..count {
                let link = self.link(parts[nodes[one]].mask, parts[nodes[two]].mask).ok()?;
                edges += usize::from(link.is_some());
                links[one][two] = link.clone();
                links[two][one] = link;
            }
        }
        if edges + 1 != count {
            return None;
        }
        // Con varios progenitores, el que los une es de primer orden, y lo suyo, de segundo.
        let mut from: Vec<Option<(usize, Rc<Vec<usize>>)>> = vec![None; count];
        let mut depth = vec![usize::MAX; count];
        depth[..parents].iter_mut().for_each(|one| *one = 0);
        let mut open: Vec<usize> = (0..parents).collect();
        if parents > 1 {
            depth[parents] = 1;
            open.push(parents);
        }
        while let Some(at) = open.pop() {
            for next in 0..count {
                if let (Some(path), usize::MAX) = (&links[at][next], depth[next]) {
                    depth[next] = depth[at] + 1;
                    from[next] = Some((at, path.clone()));
                    open.push(next);
                }
            }
        }
        if parents > 1 {
            for one in 0..parents {
                from[one] = Some((parents, links[parents][one].clone()?));
            }
        }
        depth.iter().all(|one| *one != usize::MAX).then(|| Tree {
            nodes: nodes.to_vec(),
            from,
            depth,
            parents,
        })
    }

    /// Los bencenos de este reparto que van pegados a un heterociclo de un anillo.
    fn loose(&self, parts: &[Component], tree: &Tree, rank: &[usize]) -> Vec<u32> {
        let mut out = Vec::new();
        for (at, node) in tree.nodes.iter().enumerate() {
            if parts[*node].kind != Kind::Benzo || (tree.parents > 1 && at == tree.parents) {
                continue;
            }
            let twins = (0..tree.nodes.len()).filter(|other| {
                let same = match (&tree.from[*other], &tree.from[at]) {
                    (Some((a, _)), Some((b, _))) => a == b,
                    _ => false,
                };
                same && *other >= tree.parents
                    && rank[tree.nodes[*other]] == rank[*node]
                    && self.is_leaf(tree, *other)
            });
            if self.is_leaf(tree, at) && twins.count() > 1 {
                continue;
            }
            for (other, its) in tree.nodes.iter().enumerate() {
                let tied = |a: usize, b: usize| tree.from[a].as_ref().is_some_and(|(from, _)| *from == b);
                let big = self.size(parts[*its].mask.trailing_zeros() as usize) >= 5;
                if parts[*its].kind == Kind::Heterocycle && big && (tied(at, other) || tied(other, at)) {
                    out.push(parts[*node].mask | parts[*its].mask);
                }
            }
        }
        out
    }

    fn is_leaf(&self, tree: &Tree, at: usize) -> bool {
        !tree.from.iter().flatten().any(|(from, _)| *from == at)
    }

    /// Los números de un camino en esta numeración: los carbonos de fusión de en medio no se citan
    /// (P-25.3.8.4).
    fn cited(way: &Numbering, path: &[usize]) -> Vec<Label> {
        let ends = [0, path.len() - 1];
        let kept =
            path.iter().enumerate().filter(|(at, atom)| ends.contains(at) || !way.labels[atom].is_fusion());
        kept.map(|(_, atom)| way.labels[atom].clone()).collect()
    }

    /// Los lados del progenitor, por sus letras, y el camino en el sentido de las letras.
    fn lettered(way: &Numbering, path: &[usize]) -> (Vec<usize>, Vec<usize>) {
        let size = way.outline.len();
        let at = |atom: usize| way.outline.iter().position(|one| *one == atom).unwrap_or(0);
        let mut path = path.to_vec();
        if (at(path[0]) + 1) % size != at(path[1]) {
            path.reverse();
        }
        let letters = path[..path.len() - 1].iter().map(|atom| at(*atom)).collect();
        (letters, path)
    }

    fn children(tree: &Tree, at: usize) -> Vec<(usize, &[usize])> {
        let all = tree.from.iter().enumerate().skip(tree.parents);
        all.filter_map(|(child, from)| {
            from.as_ref().filter(|(one, _)| *one == at).map(|(_, p)| (child, &p[..]))
        })
        .collect()
    }

    /// Los de un componente cuyos hijos se citan con sus números.
    fn hung(&self, parts: &[Component], tree: &Tree, at: usize, way: &Numbering) -> Vec<Block> {
        let mut out: Vec<Block> = Self::children(tree, at)
            .into_iter()
            .map(|(child, path)| {
                let back: Vec<usize> = path.iter().rev().copied().collect();
                let (one, two) = (Self::cited(way, path), Self::cited(way, &back));
                let (lower, path) = if one <= two { (one, path) } else { (two, &back[..]) };
                Block { lower, ..self.block(parts, tree, child, path) }
            })
            .collect();
        out.sort_by_cached_key(|one| (cited_by(&head(parts, one, 0)), one.lower.clone()));
        out
    }

    /// Un componente unido por este camino, con la numeración que le da los números más bajos
    /// (P-25.3.4.2.4, de la (c) a la (h)).
    fn block(&self, parts: &[Component], tree: &Tree, at: usize, path: &[usize]) -> Block {
        let part = tree.nodes[at];
        let ways = parts[part].ways.iter().map(|way| {
            let own = Self::cited(way, path);
            let children = self.hung(parts, tree, at, way);
            let all: Vec<Label> = children.iter().flat_map(|one| one.lower.clone()).collect();
            let mut key = vec![sorted(&own), own.clone(), sorted(&all), all];
            key.extend(children.iter().flat_map(|one| one.key.clone()));
            Block { part, own, lower: Vec::new(), letters: Vec::new(), of: 0, children, key }
        });
        ways.min_by(|a, b| a.key.cmp(&b.key)).expect("un componente tiene numeración")
    }

    /// El nombre de un reparto, y lo que decide entre él y otros iguales.
    fn written(&self, parts: &[Component], tree: &Tree) -> (Vec<Vec<Vec<Label>>>, String) {
        if tree.parents > 1 {
            return self.written_many(parts, tree);
        }
        let parent = &parts[tree.nodes[0]];
        let as_label =
            |letters: &[usize]| -> Vec<Label> { letters.iter().map(|at| Label::new(at + 1)).collect() };
        let ways = parent.ways.iter().map(|way| {
            let blocks = self.attached_to(parts, tree, 0, way);
            let letters: Vec<Label> = blocks.iter().flat_map(|one| as_label(&one.letters)).collect();
            let own: Vec<Label> = blocks.iter().flat_map(|one| one.own.clone()).collect();
            let mut key = vec![vec![sorted(&letters), letters, sorted(&own)]];
            key.extend(blocks.iter().map(|one| one.key.clone()));
            (key, blocks)
        });
        let (key, blocks) = ways.min_by(|a, b| a.0.cmp(&b.0)).expect("un componente tiene numeración");
        // Dos anillos de carbono solos no dejan duda (P-25.3.8.1).
        if let (Kind::Carbocycle, [one]) = (parent.kind, &blocks[..]) {
            if one.children.is_empty() && parts[one.part].kind != Kind::System {
                return (key, format!("{}{}", parts[one.part].prefix, parent.name));
            }
        }
        (key, format!("{}{}", self.first_order(parts, &blocks), boxed(&parent.name)))
    }

    /// Los unidos a un progenitor, con las letras de esta numeración suya.
    fn attached_to(&self, parts: &[Component], tree: &Tree, at: usize, way: &Numbering) -> Vec<Block> {
        let mut out: Vec<Block> = Self::children(tree, at)
            .into_iter()
            .map(|(child, path)| {
                let (letters, path) = Self::lettered(way, path);
                Block { letters, of: at, ..self.block(parts, tree, child, &path) }
            })
            .collect();
        out.sort_by_cached_key(|one| (cited_by(&head(parts, one, 0)), one.letters.clone()));
        out
    }

    /// Los de primer orden: iguales, juntos y multiplicados.
    fn first_order(&self, parts: &[Component], blocks: &[Block]) -> String {
        let mut out = String::new();
        for group in grouped(parts, blocks) {
            let first = group[0];
            let plain = is_plain(parts, first);
            let sets: Vec<String> = group
                .iter()
                .enumerate()
                .map(|(copy, one)| {
                    let letters = sides(&one.letters, one.of);
                    if plain {
                        letters
                    } else {
                        format!("{}-{letters}", primed(&one.own, copy))
                    }
                })
                .collect();
            let mark = if plain { "," } else { ":" };
            append(&mut out, &format!("{}[{}]", multiplied(parts, first, group.len(), 0), sets.join(mark)));
        }
        out
    }

    /// Varios progenitores iguales unidos por un componente (P-25.3.7).
    fn written_many(&self, parts: &[Component], tree: &Tree) -> (Vec<Vec<Vec<Label>>>, String) {
        let count = tree.parents;
        let parent = &parts[tree.nodes[0]];
        // De cada progenitor, sus letras para lo que los une y lo demás que lleve, con las más bajas.
        type Choice = (Vec<usize>, Vec<usize>, Vec<Block>);
        let parents: Vec<Vec<Choice>> = (0..count)
            .map(|at| {
                let path = tree.from[at].as_ref().map(|(_, path)| path.clone()).unwrap_or_default();
                type Key = (Vec<usize>, Vec<usize>, Vec<Vec<Label>>);
                let mut all: Vec<(Key, Choice)> = parts[tree.nodes[at]]
                    .ways
                    .iter()
                    .map(|way| {
                        let (letters, path) = Self::lettered(way, &path);
                        let blocks = self.attached_to(parts, tree, at, way);
                        let others = blocks.iter().flat_map(|one| one.letters.clone());
                        let set = sorted(&letters.iter().copied().chain(others).collect::<Vec<_>>());
                        let more = blocks.iter().flat_map(|one| one.key.clone()).collect();
                        ((set, letters.clone(), more), (letters, path, blocks))
                    })
                    .collect();
                all.sort_by(|a, b| a.0.cmp(&b.0));
                let first = all[0].0.clone();
                let mut kept: Vec<Choice> = Vec::new();
                for (_, one) in all.into_iter().take_while(|(key, _)| *key == first) {
                    if !kept.iter().any(|old| old.1 == one.1) {
                        kept.push(one);
                    }
                }
                kept
            })
            .collect();
        let middle = &parts[tree.nodes[count]];
        let mut best: Option<(Vec<Vec<Vec<Label>>>, String)> = None;
        for order in orders(count) {
            let mut picks: Vec<Vec<&Choice>> = vec![Vec::new()];
            for at in &order {
                picks = picks
                    .into_iter()
                    .flat_map(|before| parents[*at].iter().map(move |one| [&before[..], &[one]].concat()))
                    .collect();
            }
            for pick in &picks {
                let letters: Vec<Label> =
                    pick.iter().flat_map(|one| one.0.iter().map(|at| Label::new(at + 1))).collect();
                for way in &middle.ways {
                    let own: Vec<Vec<Label>> = pick.iter().map(|one| Self::cited(way, &one.1)).collect();
                    let flat: Vec<Label> = own.concat();
                    let hung = self.hung(parts, tree, count, way);
                    let lower: Vec<Label> = hung.iter().flat_map(|one| one.lower.clone()).collect();
                    let mut key = vec![vec![letters.clone(), sorted(&flat), flat, sorted(&lower), lower]];
                    key.extend(hung.iter().map(|one| one.key.clone()));
                    let mut first: Vec<Block> = Vec::new();
                    for (copy, one) in pick.iter().enumerate() {
                        first.extend(one.2.iter().map(|block| Block { of: copy, ..block.clone() }));
                    }
                    first.sort_by_cached_key(|one| {
                        (cited_by(&head(parts, one, 0)), one.letters.clone(), one.of)
                    });
                    // Si aún empatan, lo añadido va antes en el progenitor sin primas (P-25.3.7.2).
                    key.push(vec![first.iter().map(|one| Label::new(one.of + 1)).collect()]);
                    if best.as_ref().is_some_and(|(old, _)| *old <= key) {
                        continue;
                    }
                    // Dos anillos de carbono iguales y nada más: sus lados valen todos lo mismo.
                    let silent = parent.kind == Kind::Carbocycle && first.is_empty();
                    let sets: Vec<String> = own
                        .iter()
                        .zip(pick)
                        .enumerate()
                        .map(|(copy, (own, one))| {
                            if silent {
                                listed(own)
                            } else {
                                format!("{}-{}", listed(own), sides(&one.0, copy))
                            }
                        })
                        .collect();
                    let name = boxed(&parent.name);
                    // «Diazepina» sería un anillo con dos nitrógenos: «bis(azepina)».
                    let doubtful = name.starts_with("az") || name.starts_with("ox");
                    let named = if (name.starts_with('[') && parent.kind != Kind::Carbocycle) || doubtful {
                        format!("{}({name})", times_complex(count))
                    } else {
                        format!("{}{name}", times(count))
                    };
                    let text = format!(
                        "{}{}{}[{}]{named}",
                        self.first_order(parts, &first),
                        higher(parts, &hung, 0),
                        middle.prefix,
                        sets.join(":"),
                    );
                    best = Some((key, text));
                }
            }
        }
        best.unwrap_or_default()
    }
}

/// Los que cuelgan de cada uno, por orden y de más antiguo a menos (P-25.3.4.2.2 (a)).
fn attached(tree: &Tree, rank: &[usize], parents: usize) -> Vec<Vec<usize>> {
    let deepest = tree.depth.iter().copied().max().unwrap_or(0);
    let skip = parents + usize::from(parents > 1);
    let level = |depth: usize| {
        let all = tree.nodes.iter().zip(&tree.depth).skip(skip).filter(|(_, d)| **d == depth);
        let mut all: Vec<usize> = all.map(|(at, _)| rank[*at]).collect();
        all.sort_unstable();
        all.push(usize::MAX);
        all
    };
    (1..=deepest).map(level).collect()
}

/// Cuántos componentes se dicen con un prefijo multiplicador.
fn alike(tree: &Tree, rank: &[usize]) -> usize {
    let mut groups: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    for (at, from) in tree.from.iter().enumerate().skip(tree.parents) {
        if let Some((from, _)) = from {
            *groups.entry((*from, rank[tree.nodes[at]])).or_default() += 1;
        }
    }
    groups.values().filter(|count| **count > 1).sum()
}

fn choose(
    parts: &[Component],
    places: &[usize],
    count: usize,
    from: usize,
    set: &mut Vec<usize>,
    out: &mut Vec<Vec<usize>>,
) {
    if set.len() == count {
        out.push(set.clone());
        return;
    }
    for at in from..places.len() {
        if out.len() < 512 && set.iter().all(|one| parts[*one].mask & parts[places[at]].mask == 0) {
            set.push(places[at]);
            choose(parts, places, count, at + 1, set, out);
            set.pop();
        }
    }
}

fn orders(count: usize) -> Vec<Vec<usize>> {
    if count == 0 {
        return vec![Vec::new()];
    }
    let mut out = Vec::new();
    for before in orders(count - 1) {
        for at in 0..count {
            let mut one = before.clone();
            one.insert(at, count - 1);
            out.push(one);
        }
    }
    out
}

/// Un anillo de carbono sin nada más: sus números sobran (P-25.3.8.1 y .2).
fn is_plain(parts: &[Component], one: &Block) -> bool {
    matches!(parts[one.part].kind, Kind::Benzo | Kind::Carbocycle) && one.children.is_empty()
}

fn grouped<'b>(parts: &[Component], blocks: &'b [Block]) -> Vec<Vec<&'b Block>> {
    let mut out: Vec<Vec<&Block>> = Vec::new();
    for one in blocks {
        let text = head(parts, one, 0);
        match out.last_mut().filter(|group| head(parts, group[0], 0) == text) {
            Some(group) => group.push(one),
            None => out.push(vec![one]),
        }
    }
    out
}

/// Junta dos prefijos; «s-» y «as-» van separados de lo que tienen delante.
fn append(out: &mut String, text: &str) {
    if !out.is_empty() && (text.starts_with("s-") || text.starts_with("as-")) {
        out.push('-');
    }
    out.push_str(text);
}

/// El prefijo de un componente con lo que lleva unido. Sus números llevan `primes` primas.
fn head(parts: &[Component], one: &Block, primes: usize) -> String {
    format!("{}{}", higher(parts, &one.children, primes), parts[one.part].prefix)
}

fn multiplied(parts: &[Component], one: &Block, count: usize, primes: usize) -> String {
    let text = head(parts, one, primes);
    if count == 1 {
        text
    } else if text.starts_with(['[', 'a', 'o']) || !one.children.is_empty() {
        format!("{}({text})", times_complex(count))
    } else {
        format!("{}{text}", times(count))
    }
}

/// Lo unido a un componente cuyos números llevan `primes` primas.
fn higher(parts: &[Component], blocks: &[Block], primes: usize) -> String {
    let mut out = String::new();
    for group in grouped(parts, blocks) {
        let plain = is_plain(parts, group[0]);
        let sets: Vec<String> = group
            .iter()
            .enumerate()
            .map(|(copy, one)| {
                let lower = primed(&one.lower, primes);
                if plain {
                    lower
                } else {
                    format!("{}:{lower}", primed(&one.own, primes + 1 + copy))
                }
            })
            .collect();
        let mark = if plain { ":" } else { ";" };
        let text = multiplied(parts, group[0], group.len(), primes + 1);
        append(&mut out, &format!("{text}[{}]", sets.join(mark)));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::super::skeleton::{read, ring_frames, Hydride};
    use chemuson_cpe::examples::drawn;

    /// Cada sistema de la tabla escrita a mano sale con el mismo nombre y los mismos números, y da igual
    /// en qué orden se dibujen sus átomos.
    #[test]
    fn the_names_and_numbers_deduced_are_those_written_by_hand() {
        let mut seen = 0;
        for line in include_str!("fused_check.txt").lines().filter(|line| !line.starts_with('#')) {
            let wanted = read(line).expect("una fila de la tabla");
            let count = wanted.z.len();
            for turn in [0, 1, count / 2] {
                // El átomo `at` de la tabla se dibuja en otro lugar de la lista, y al revés.
                let put = |at: usize| if turn == 1 { count - 1 - at } else { (at + turn) % count };
                let mut atoms = vec![("C", 0, 0); count];
                let mut bonds = Vec::new();
                for (at, z) in wanted.z.iter().enumerate() {
                    let (element, valence) = match z {
                        7 => ("N", 3),
                        8 => ("O", 2),
                        16 => ("S", 2),
                        _ => ("C", 4),
                    };
                    atoms[put(at)] = (element, valence - wanted.near[at].len() as i32, 0);
                    let after = wanted.near[at].iter().filter(|to| **to > at);
                    bonds.extend(after.map(|to| (put(at) as i64 + 1, put(*to) as i64 + 1, 1)));
                }
                let m = drawn(&atoms, &bonds);
                let frames = ring_frames(&m, &(0..count).collect::<Vec<_>>(), &|| false).expect("cabe");
                assert!(!frames.is_empty(), "{} se queda sin nombre", wanted.name);
                for frame in &frames {
                    let Hydride::Mancude { name, .. } = &frame.hydride else {
                        panic!("{} sale como {:?}", wanted.name, frame.hydride);
                    };
                    assert_eq!(name, wanted.name);
                }
                // Una de las numeraciones que valen es la de la tabla. Los carbonos interiores se
                // numeran ahora de otra manera (P-25.3.3.3), y no se comparan.
                let same = |frame: &&super::super::skeleton::Frame| {
                    (0..count).all(|at| {
                        let label = frame.label(put(at)).expect("todos llevan número");
                        label.to_string().contains('^') || *label == wanted.labels[at]
                    })
                };
                assert!(frames.iter().any(|frame| same(&frame)), "los números de {}", wanted.name);
            }
            seen += 1;
        }
        assert!(seen > 110, "sólo se han leído {seen}");
    }
}
