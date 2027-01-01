//! Los conjuntos de anillos (P-28): sistemas iguales unidos por enlaces, en fila.
//!
//! Con dos, el segundo lleva primas: «1,1'-bifenilo», «2H,2'H-2,2'-bipirano»,
//! «1,1'-bi(ciclopentilideno)». Con tres o más, cada uno lleva su número y el del átomo va encima:
//! «1^{1},2^{1}:2^{4},3^{1}-terfenilo».

use super::build::{with_front, with_removed, with_replaced, Bonds, Builder, Fail, Named, Tail};
use super::cover::Order;
use super::skeleton::{benzene, endings_after, Fixed, Frame, Hydride};
use super::spiro;
use super::words::Label;

/// Los de más de seis son nombres de fano (P-28.5): se dan, pero no son el preferido.
const WORDS: [&str; 9] = ["bi", "ter", "quater", "quinque", "sexi", "septi", "octi", "novi", "deci"];

/// Cuántas filas se miran como mucho: las de un árbol de unos sesenta anillos sueltos. Con más no se
/// nombra como conjunto, y se dice ([`super::build::Builder::cut`]): las primeras no son las mejores.
const ROWS: usize = 2_000;

/// Sistemas iguales en fila, y los enlaces que los unen: el átomo de uno y el del siguiente.
#[derive(Clone, Debug)]
pub struct Row {
    pub systems: Vec<usize>,
    links: Vec<(usize, usize)>,
}

type Joins = Vec<(usize, usize, (usize, usize))>;

impl Builder<'_> {
    /// Los enlaces entre dos sistemas de la misma clase que no están en un anillo.
    fn joins(&self, inside: &dyn Fn(usize, usize) -> bool) -> Joins {
        let mut out = Vec::new();
        for bond in 0..self.m.bond_count() {
            let (a, b) = self.m.ends(bond);
            if self.m.order(bond) > 2 || self.m.rings().bond_in_ring[bond] || !inside(a, b) {
                continue;
            }
            let (Some(one), Some(two)) = (self.system_of(a), self.system_of(b)) else { continue };
            if one != two && self.system_atoms(one).len() == self.system_atoms(two).len() {
                let (left, right) = (self.family(one), self.family(two));
                if left.is_some() && left == right {
                    out.push((one, two, (a, b)));
                    out.push((two, one, (b, a)));
                }
            }
        }
        out
    }

    /// Las filas más largas que pasan por un sistema, de punta a punta, sin pasar por `without`.
    pub fn rows(
        &self,
        system: usize,
        without: Option<usize>,
        inside: &dyn Fn(usize, usize) -> bool,
    ) -> Vec<Row> {
        let joins = self.joins(inside);
        let mut rows = self.whole_rows(&joins, without, &|row| row.systems.contains(&system));
        let most = rows.iter().map(|row| row.systems.len()).max().unwrap_or(0);
        rows.retain(|row| row.systems.len() == most);
        rows
    }

    /// Todas las que van de punta a punta.
    pub fn all_rows(&self) -> Vec<Row> {
        self.whole_rows(&self.joins(&|_, _| true), None, &|_| true)
    }

    fn whole_rows(&self, joins: &Joins, without: Option<usize>, wanted: &dyn Fn(&Row) -> bool) -> Vec<Row> {
        longest(joins, without, wanted).unwrap_or_else(|| {
            self.cut.set(true);
            Vec::new()
        })
    }

    /// El nombre de un sistema sin lo que no cuenta para ser el mismo: el hidrógeno, y los
    /// heteroátomos si entran por reemplazo (P-28.4).
    fn family(&self, system: usize) -> Option<String> {
        match &self.system_frames(system).first()?.hydride {
            Hydride::Mancude { name, .. } if name == "benzene" => Some("6".to_owned()),
            Hydride::Mancude { name, .. } => Some(name.clone()),
            Hydride::Endings { before, length } => {
                if before == "cyclo" {
                    return Some(length.to_string());
                }
                let replaced = self.system_atoms(system).iter().any(|atom| self.z(*atom) != 6);
                let parts = self.bare_frames(system);
                let Hydride::Endings { before, length } = &parts.first()?.hydride else { return None };
                Some(format!("{replaced} {before} {length}"))
            }
            _ => None,
        }
    }

    /// Las numeraciones de un sistema, como hidrocarburo si su nombre es de reemplazo.
    fn bare_frames(&self, system: usize) -> Vec<Frame> {
        spiro::numbered(self.m, self.system_atoms(system), self.stop, self.system_frames(system).to_vec())
    }

    /// Las numeraciones de una fila que dan a las uniones los números más bajos.
    pub fn assembly_frames(&self, row: &Row) -> Vec<Frame> {
        let count = row.systems.len();
        if count < 2 || count > WORDS.len() + 1 {
            return Vec::new();
        }
        let double = row.links.iter().any(|(a, b)| self.order(*a, *b) == 2);
        let every = || row.systems.iter().flat_map(|one| self.system_atoms(*one).iter().copied());
        if every().any(|atom| self.nonstandard(atom).is_some()) {
            return Vec::new();
        }
        let mut parts: Vec<Vec<Frame>> = row.systems.iter().map(|one| self.bare_frames(*one)).collect();
        let mancude = |frames: &Vec<Frame>| matches!(frames[0].hydride, Hydride::Mancude { .. });
        let six = every().count() == 6 * count && every().all(|atom| self.z(atom) == 6);
        if parts.iter().any(Vec::is_empty) {
            return Vec::new();
        }
        if six {
            let plain = |system: &usize| {
                let atoms = self.system_atoms(*system);
                atoms.iter().all(|atom| !self.sets_double(*atom, atoms))
            };
            let rings = parts.iter().filter(|one| mancude(one)).count();
            if rings == 1 && count == 2 && row.systems.iter().any(plain) {
                // «Ciclohexilbenceno» (P-31.2.3.3.5.1).
                return Vec::new();
            }
            if rings > 0 {
                parts = parts.into_iter().map(|one| one.into_iter().map(benzene).collect()).collect();
            }
        }
        // Con los dos saturados, el nombre del saturado: «2,2'-bipiperidina».
        let full = |system: &usize| {
            let atoms = self.system_atoms(*system);
            atoms.iter().all(|atom| !self.sets_double(*atom, atoms))
        };
        let full = row.systems.iter().all(full);
        for frame in parts.iter_mut().flatten() {
            if let Hydride::Mancude { name, saturated } = &mut frame.hydride {
                if let Some(saturated) = saturated.take().filter(|_| full) {
                    *name = saturated;
                    frame.hydride = Hydride::Mancude { name: name.clone(), saturated: Some(name.clone()) };
                }
            }
        }
        if double && count > 2 && parts.iter().any(mancude) {
            return Vec::new();
        }
        let back = Row {
            systems: row.systems.iter().rev().copied().collect(),
            links: row.links.iter().rev().map(|(a, b)| (*b, *a)).collect(),
        };
        parts.truncate(count);
        let mut ways = Vec::new();
        for (row, turned) in [(row, false), (&back, true)] {
            let order: Vec<&Vec<Frame>> =
                if turned { parts.iter().rev().collect() } else { parts.iter().collect() };
            // Cada sistema por su cuenta: las uniones se comparan anillo a anillo.
            let low: Vec<Vec<&Frame>> = (0..count).map(|at| lowest_in(order[at], &row.links, at)).collect();
            let mut all: Vec<Vec<&Frame>> = vec![Vec::new()];
            for one in &low {
                all = all
                    .iter()
                    .flat_map(|before| one.iter().map(move |frame| [&before[..], &[*frame]].concat()))
                    .collect();
                if all.len() > 4096 {
                    return Vec::new();
                }
            }
            for parts in all {
                let atoms: Vec<(usize, Label)> = parts
                    .iter()
                    .enumerate()
                    .flat_map(|(at, one)| {
                        one.atoms.iter().map(move |(a, label)| (*a, placed(label, at, count)))
                    })
                    .collect();
                let find = |atom: usize| atoms.iter().find(|one| one.0 == atom).map(|one| one.1.clone());
                let cited: Vec<Label> =
                    row.links.iter().flat_map(|(a, b)| [find(*a), find(*b)]).flatten().collect();
                let mut set = cited.clone();
                set.sort();
                let replaced = |one: &(usize, Label)| {
                    let rank = super::skeleton::REPLACEMENT.iter().position(|(z, _)| *z == self.z(one.0));
                    (rank.unwrap_or(usize::MAX), one.1.clone())
                };
                let mut hetero: Vec<(usize, Label)> = Vec::new();
                if !mancude(&vec![parts[0].clone()]) {
                    hetero = atoms.iter().filter(|one| self.z(one.0) != 6).map(replaced).collect();
                }
                hetero.sort();
                let mut places: Vec<Label> = hetero.iter().map(|one| one.1.clone()).collect();
                places.sort();
                ways.push((
                    (set, cited, places, hetero),
                    Frame {
                        atoms,
                        hydride: Hydride::Assembly {
                            parts: parts.into_iter().cloned().collect(),
                            links: row.links.clone(),
                        },
                        ring: true,
                        uniform: false,
                        alternative: count > 6,
                        fixed: Fixed::default(),
                    },
                ));
            }
        }
        super::skeleton::lowest(ways)
    }

    /// El nombre de un conjunto: el de la fila, y los hidrógenos, heteroátomos y dobles de todos.
    pub fn with_assembly(&self, tail: &Tail, parts: &[Frame], links: &[(usize, usize)]) -> Named<Bonds> {
        let count = parts.len();
        let mut whole = Bonds::default();
        let (mut hydro, mut multiple, mut replaced) = (Vec::new(), Vec::new(), Vec::new());
        let mut word = String::new();
        let double = links.iter().any(|(a, b)| self.order(*a, *b) == 2);
        // La unión de un nitrógeno, o la de un doble, no deja sitio para otro en el anillo.
        let ends: Vec<usize> = links.iter().flat_map(|(a, b)| [*a, *b]).collect();
        let blocked: Vec<usize> = ends.iter().copied().filter(|atom| !self.free_inside(*atom)).collect();
        for (place, part) in parts.iter().enumerate() {
            let own = Tail { at: tail.at.iter().copied().filter(|a| part.has(*a)).collect(), ..tail.clone() };
            let shift =
                |labels: &[Label]| labels.iter().map(|label| placed(label, place, count)).collect::<Vec<_>>();
            let (one, added) = match &part.hydride {
                Hydride::Mancude { name, saturated } => {
                    word.clone_from(name);
                    self.with_hydro(part, &own, name, saturated.as_deref(), Some(&blocked))?
                }
                Hydride::Endings { before, length } => {
                    word = super::skeleton::endings(before, *length, &[], true);
                    let hetero = part.atoms.iter().filter(|(atom, _)| self.z(*atom) != 6);
                    replaced.extend(
                        hetero.map(|(atom, label)| (self.z(*atom), placed(label, place, count), None)),
                    );
                    (self.with_endings(part, before, *length, false)?, Vec::new())
                }
                _ => return Err(Fail::Unsupported("un conjunto de anillos dentro de otro")),
            };
            hydro.extend(shift(&added));
            multiple.extend(
                one.multiple.iter().map(|(a, b, o)| (placed(a, place, count), placed(b, place, count), *o)),
            );
            whole.indicated.extend(shift(&one.indicated));
            whole.removed.extend(shift(&one.removed));
            whole.added.extend(shift(&one.added));
            whole.unsaturated.extend(shift(&one.unsaturated));
            whole.doubles.extend(shift(&one.doubles));
            whole.shared.extend(one.shared);
            whole.orders.extend(one.orders);
        }
        let place = |atom: usize| -> Label {
            let found = parts.iter().enumerate().find_map(|(at, part)| Some((at, part.label(atom)?)));
            found.map(|(at, label)| placed(label, at, count)).unwrap_or_default()
        };
        let saturated = matches!(parts[0].hydride, Hydride::Endings { .. });
        for (a, b) in links.iter().filter(|(a, b)| self.order(*a, *b) == 2) {
            whole.orders.push((*a, *b, Order::Of(2)));
            if count > 2 {
                multiple.push((place(*a), place(*b), 2));
                whole.unsaturated.push(place(*a));
                whole.doubles.push(place(*a));
            }
        }
        if word == "benzene" {
            word = "phenyl".to_owned();
        }
        if double && count == 2 {
            word = if saturated && word.starts_with("cyclo") {
                word.replace("ane", "ylidene")
            } else {
                format!("{}ylidene", word.strip_suffix('e').unwrap_or(&word))
            };
        }
        let word = if count > 2 {
            word
        } else if saturated || word.starts_with("di") || word.starts_with('[') {
            format!("({word})")
        } else if word.starts_with(|c: char| c.is_ascii_digit()) {
            format!("-{word}")
        } else {
            word
        };
        let joints: Vec<String> = links.iter().map(|(a, b)| format!("{},{}", place(*a), place(*b))).collect();
        let mut stem = format!("{}-{}{word}", joints.join(":"), WORDS[count - 2]);
        // «[1,1'-bifenil]-4-ol», «[1,1'-bi(ciclohexano)]-1,2'-dieno»: con algo detrás, se encierra.
        multiple.sort();
        // «[4,4'-bipiridina]-1,1'-diio»: la carga del esqueleto también va detrás, con sus números.
        let ionic = parts
            .iter()
            .flat_map(|part| &part.atoms)
            .any(|(atom, _)| !tail.quiet.contains(atom) && self.told_ion(*atom).is_some());
        if !tail.at.is_empty() || !multiple.is_empty() || ionic {
            stem = format!("[{stem}]");
        }
        stem = with_replaced(endings_after(&stem, &multiple), &replaced);
        for list in [&mut whole.indicated, &mut whole.added, &mut whole.unsaturated, &mut whole.doubles] {
            list.sort();
        }
        hydro.sort();
        stem = with_removed(with_front(stem, &whole.indicated, &hydro, false), &mut whole.removed);
        whole.located = true;
        Ok(Bonds { stem, ..whole })
    }

    /// Cuántos anillos tiene un sistema.
    pub fn ring_count(&self, system: usize) -> usize {
        let atoms = self.system_atoms(system);
        let ends: usize = atoms
            .iter()
            .map(|a| {
                self.links(*a).iter().filter(|(b, _)| atoms.contains(b) && self.together(*a, *b)).count()
            })
            .sum();
        (ends / 2 + 1).saturating_sub(atoms.len())
    }

    /// Si a un átomo de un anillo le queda sitio para un doble dentro, contando lo que tiene fuera.
    fn free_inside(&self, atom: usize) -> bool {
        let links = self.links(atom);
        let taken: i32 =
            links.iter().map(|(b, order)| if self.together(atom, *b) { 1 } else { *order }).sum();
        taken < super::cover::Told::charged(self.z(atom), self.charge(atom)).valence
    }
}

/// El localizador de un anillo del conjunto: con primas si son dos, y con su número si son más.
fn placed(label: &Label, at: usize, count: usize) -> Label {
    if count == 2 {
        label.clone().prime(at)
    } else {
        label.clone().in_ring(at + 1)
    }
}

/// Las numeraciones de un anillo que dan los números más bajos a sus uniones, y antes a la primera.
fn lowest_in<'a>(frames: &'a [Frame], links: &[(usize, usize)], at: usize) -> Vec<&'a Frame> {
    let into = at.checked_sub(1).map(|before| links[before].1);
    let out = links.get(at).map(|link| link.0);
    let key = |frame: &Frame| {
        let cited: Vec<Label> =
            [into, out].into_iter().flatten().filter_map(|a| frame.label(a).cloned()).collect();
        let mut set = cited.clone();
        set.sort();
        (set, cited)
    };
    let best = frames.iter().map(key).min();
    frames.iter().filter(|one| Some(key(one)) == best).collect()
}

/// Los caminos entre sistemas que no se pueden alargar por ninguna punta. Nada si son demasiados.
fn longest(joins: &Joins, without: Option<usize>, wanted: &dyn Fn(&Row) -> bool) -> Option<Vec<Row>> {
    let joins: Vec<_> = joins.iter().filter(|one| Some(one.0) != without && Some(one.1) != without).collect();
    let mut ends: Vec<usize> = joins.iter().map(|one| one.0).collect();
    ends.sort_unstable();
    ends.dedup();
    ends.retain(|one| joins.iter().filter(|join| join.0 == *one).count() == 1);
    let mut out = Vec::new();
    for start in ends {
        let mut open = vec![Row { systems: vec![start], links: Vec::new() }];
        while let Some(row) = open.pop() {
            let last = row.systems[row.systems.len() - 1];
            let next: Vec<_> =
                joins.iter().filter(|one| one.0 == last && !row.systems.contains(&one.1)).collect();
            // Cada fila sale por las dos puntas: basta con una.
            if next.is_empty() && start < last && wanted(&row) {
                out.push(row);
                if out.len() > ROWS {
                    return None;
                }
                continue;
            }
            for (_, to, link) in next {
                let mut longer = row.clone();
                longer.systems.push(*to);
                longer.links.push(*link);
                open.push(longer);
            }
        }
    }
    Some(out)
}
