//! Cómo se coloca y se numera un sistema fusionado (P-25.3.2.3 y P-25.3.3).
//!
//! La norma numera sobre un dibujo: anillos en fila, los más posibles arriba a la derecha. Aquí no hay
//! dibujo sino a qué lado de cada anillo cae cada enlace compartido, que es lo único que usan los
//! criterios. No se mira cómo está dibujada la molécula.

use std::collections::{BTreeMap, VecDeque};

use super::skeleton::REPLACEMENT;
use super::words::Label;

/// Un sistema de anillos que se tocan de dos en dos por un enlace, con sus anillos en el sentido del reloj.
pub struct Fused {
    pub z: Vec<u8>,
    pub near: Vec<Vec<usize>>,
    pub rings: Vec<Vec<usize>>,
    /// Los anillos de cada átomo, como un conjunto de bits.
    pub of_atom: Vec<u32>,
    /// Los anillos de cada enlace (átomos en orden) y el sitio que ocupa en cada uno.
    pub of_bond: BTreeMap<(usize, usize), Vec<(usize, usize)>>,
}

/// Cuántos anillos se saben manejar: lo que cabe en un conjunto de bits, y de sobra.
pub const RINGS: usize = 24;

pub fn pair(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

impl Fused {
    /// El sistema, si todo él es de fusión: orto o peri, sin puentes, espiros ni agujeros.
    pub fn new(z: Vec<u8>, near: Vec<Vec<usize>>, mut rings: Vec<Vec<usize>>) -> Option<Fused> {
        if rings.len() < 2 || rings.len() > RINGS || near.iter().any(|n| n.len() > 3 || n.len() < 2) {
            return None;
        }
        // Se vuelven del mismo lado: un enlace compartido se recorre una vez en cada sentido.
        let mut turned = vec![false; rings.len()];
        turned[0] = true;
        let mut open = vec![0];
        while let Some(at) = open.pop() {
            let sides: Vec<(usize, usize)> = around(&rings[at]).collect();
            for other in 0..rings.len() {
                if other == at {
                    continue;
                }
                let mut same = None;
                for (a, b) in around(&rings[other]) {
                    if sides.contains(&(a, b)) {
                        same = Some(true);
                    } else if sides.contains(&(b, a)) {
                        same = Some(false);
                    }
                }
                match same {
                    Some(true) if turned[other] => return None,
                    Some(true) => rings[other].reverse(),
                    _ => {}
                }
                if same.is_some() && !turned[other] {
                    turned[other] = true;
                    open.push(other);
                }
            }
        }
        if turned.iter().any(|one| !one) {
            return None;
        }
        let mut of_atom = vec![0; z.len()];
        let mut of_bond: BTreeMap<(usize, usize), Vec<(usize, usize)>> = BTreeMap::new();
        for (ring, atoms) in rings.iter().enumerate() {
            atoms.iter().for_each(|atom| of_atom[*atom] |= 1 << ring);
            for (at, (a, b)) in around(atoms).enumerate() {
                of_bond.entry(pair(a, b)).or_default().push((ring, at));
            }
        }
        let edges: usize = near.iter().map(Vec::len).sum::<usize>() / 2;
        if of_bond.len() != edges || of_bond.values().any(|of| of.len() > 2) {
            return None;
        }
        // Dos anillos comparten un enlace o nada.
        for one in 0..rings.len() {
            for two in one + 1..rings.len() {
                let atoms = rings[one].iter().filter(|atom| rings[two].contains(atom)).count();
                let bonds = of_bond.values().filter(|of| of.len() == 2 && of[0].0 == one && of[1].0 == two);
                if (atoms, bonds.count()) != (0, 0) && atoms != 2 {
                    return None;
                }
            }
        }
        let all = Fused { z, near, rings, of_atom, of_bond };
        // El contorno es uno solo: dos serían un agujero o un punto de paso.
        let whole = all.whole();
        (all.outline(whole, false).len() == (0..all.z.len()).filter(|a| all.is_outer(whole, *a)).count())
            .then_some(all)
    }

    pub fn whole(&self) -> u32 {
        (1 << self.rings.len()) - 1
    }

    pub fn members(mask: u32) -> impl Iterator<Item = usize> {
        (0..RINGS).filter(move |ring| mask >> ring & 1 == 1)
    }

    pub fn atoms(&self, mask: u32) -> Vec<usize> {
        (0..self.z.len()).filter(|atom| self.of_atom[*atom] & mask != 0).collect()
    }

    /// De cuántos de estos anillos es.
    pub fn shared(&self, mask: u32, atom: usize) -> u32 {
        (self.of_atom[atom] & mask).count_ones()
    }

    /// Los enlaces que son de uno solo de estos anillos.
    fn outer_bond(&self, mask: u32, a: usize, b: usize) -> Option<(usize, usize)> {
        let mut of = self.of_bond.get(&pair(a, b))?.iter().filter(|(ring, _)| mask >> ring & 1 == 1);
        let one = of.next()?;
        of.next().is_none().then_some(*one)
    }

    pub fn is_outer(&self, mask: u32, atom: usize) -> bool {
        self.near[atom].iter().any(|next| self.outer_bond(mask, atom, *next).is_some())
    }

    /// Los átomos del contorno, en el sentido de los anillos o en el contrario.
    pub fn outline(&self, mask: u32, back: bool) -> Vec<usize> {
        let mut next: BTreeMap<usize, usize> = BTreeMap::new();
        for ring in Fused::members(mask) {
            for (a, b) in around(&self.rings[ring]) {
                if self.outer_bond(mask, a, b).is_some() {
                    let (a, b) = if back { (b, a) } else { (a, b) };
                    next.insert(a, b);
                }
            }
        }
        let Some(first) = next.keys().next().copied() else { return Vec::new() };
        let mut out = vec![first];
        while let Some(at) = next.get(&out[out.len() - 1]).copied() {
            if at == first || out.len() > next.len() {
                break;
            }
            out.push(at);
        }
        out
    }
}

pub fn around(ring: &[usize]) -> impl Iterator<Item = (usize, usize)> + '_ {
    (0..ring.len()).map(|at| (ring[at], ring[(at + 1) % ring.len()]))
}

/// Una numeración: los átomos del contorno desde el 1, y el localizador de cada uno.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Numbering {
    pub outline: Vec<usize>,
    pub labels: BTreeMap<usize, Label>,
}

impl Numbering {
    pub fn of(&self, atoms: impl IntoIterator<Item = usize>) -> Vec<Label> {
        let mut out: Vec<Label> = atoms.into_iter().map(|atom| self.labels[&atom].clone()).collect();
        out.sort();
        out
    }
}

/// Las numeraciones que quedan, y cuántos anillos caben en una fila.
pub struct Numbered {
    pub ways: Vec<Numbering>,
    pub row: usize,
}

// Hacia dónde cae cada enlace, en octavos de vuelta desde la derecha y contra el reloj.
const EAST: u8 = 0;
const NORTH: u8 = 2;
const WEST: u8 = 4;
const STEP: [(i32, i32); 8] = [(2, 0), (1, 1), (0, 2), (-1, 1), (-2, 0), (-1, -1), (0, -2), (1, -1)];

/// Las formas permitidas de un anillo (P-25.3.2.3.1): a dónde mira cada lado, siguiendo el reloj desde
/// la izquierda. Los impares tienen dos, según qué mitad lleve un lado más.
fn shapes(size: usize) -> Vec<Vec<u8>> {
    let half = |count: usize, left: u8, middle: u8, right: u8| -> Vec<u8> {
        match count {
            0 => Vec::new(),
            1 => vec![middle],
            _ => {
                let mut out = vec![middle; count];
                out[0] = left;
                out[count - 1] = right;
                out
            }
        }
    };
    let shape = |up: usize, down: usize| -> Vec<u8> {
        [vec![WEST], half(up, 3, NORTH, 1), vec![EAST], half(down, 7, 6, 5)].concat()
    };
    match size {
        3 => vec![vec![4, 1, 7], vec![0, 5, 3], vec![6, 3, 1], vec![2, 7, 5]],
        4 => vec![shape(1, 1), vec![3, 1, 7, 5]],
        _ if size % 2 == 0 => vec![shape(size / 2 - 1, size / 2 - 1)],
        _ => {
            let mut out = vec![shape(size / 2, size / 2 - 1), shape(size / 2 - 1, size / 2)];
            // Un pentágono y un heptágono pueden ir además inclinados: un hexágono al que le falta o le
            // sobra un lado en cualquier sitio.
            let hexagon = [4, 3, 1, 0, 7, 5];
            for at in 0..6 {
                let mut sides = hexagon.to_vec();
                match size {
                    5 => drop(sides.remove(at)),
                    7 => sides.insert(at, hexagon[at]),
                    _ => continue,
                }
                out.push(sides);
            }
            out
        }
    }
}

fn apart(a: u8, b: u8) -> usize {
    let gap = (a as i32 - b as i32).rem_euclid(8);
    gap.min(8 - gap) as usize
}

/// Un anillo ya puesto: hacia dónde mira cada lado, y dónde está.
#[derive(Clone)]
struct Placed {
    sides: Vec<u8>,
    at: (i32, i32),
}

/// Tope de colocaciones que se miran.
const NODES: usize = 60_000;

struct Search<'a> {
    web: &'a Fused,
    mask: u32,
    back: bool,
    order: Vec<usize>,
    options: BTreeMap<usize, Vec<Vec<u8>>>,
    placed: BTreeMap<usize, Placed>,
    nodes: usize,
    limit: usize,
    found: bool,
    best: Option<(Orientation, Vec<Numbering>)>,
}

/// Los criterios de P-25.3.2.3.3; lo mayor va en negativo. Los cuadrantes se cuentan en cuartos.
type Orientation = (i32, i32, i32, i32);

impl Search<'_> {
    /// El sitio de un enlace dentro de su anillo, en el sentido en que se recorre.
    fn sides_of(&self, ring: usize) -> Vec<(usize, usize, usize)> {
        let size = self.web.rings[ring].len();
        let all = self.web.of_bond.values().filter_map(|of| {
            let own = of.iter().find(|(one, _)| *one == ring)?;
            let other = of.iter().find(|(one, _)| *one != ring && self.mask >> one & 1 == 1)?;
            // El lado k va del átomo k al siguiente; vista la lista al revés, es el que empieza donde acababa.
            let turn = |at: usize, size: usize| if self.back { (2 * size - 2 - at) % size } else { at };
            Some((turn(own.1, size), other.0, turn(other.1, self.web.rings[other.0].len())))
        });
        all.collect()
    }

    fn put(&mut self, step: usize, cost: usize) {
        self.nodes += 1;
        if self.nodes > NODES {
            return;
        }
        let Some(ring) = self.order.get(step).copied() else {
            self.found = true;
            self.judge();
            return;
        };
        let sides = self.sides_of(ring);
        for option in self.options[&ring].clone() {
            let mut bill = cost;
            let mut at = None;
            for (own, other, its) in &sides {
                let Some(placed) = self.placed.get(other) else { continue };
                let from = placed.sides[*its];
                let gap = apart(option[*own], (from + 4) % 8);
                // Los grandes no tienen forma fijada: un octavo de más no los deforma.
                let big = option.len().max(placed.sides.len()) > 7;
                bill += if big && gap == 1 { 0 } else { gap };
                let (dx, dy) = STEP[from as usize];
                at.get_or_insert((placed.at.0 + dx, placed.at.1 + dy));
            }
            let at = at.unwrap_or((0, 0));
            bill += usize::from(self.placed.values().any(|one| one.at == at));
            if bill > self.limit {
                continue;
            }
            self.placed.insert(ring, Placed { sides: option, at });
            self.put(step + 1, bill);
            self.placed.remove(&ring);
        }
    }

    /// Las filas de esta colocación: anillos seguidos por sus lados verticales.
    fn rows(&self) -> Vec<Vec<usize>> {
        let east = |ring: usize| {
            self.sides_of(ring).into_iter().find_map(|(own, other, its)| {
                (self.placed[&ring].sides[own] == EAST && self.placed[&other].sides[its] == WEST)
                    .then_some(other)
            })
        };
        let next: BTreeMap<usize, usize> =
            self.order.iter().filter_map(|ring| Some((*ring, east(*ring)?))).collect();
        let starts = self.order.iter().filter(|ring| !next.values().any(|one| one == *ring));
        let row = |start: &usize| {
            let mut out = vec![*start];
            while let Some(one) = next.get(&out[out.len() - 1]) {
                if out.len() > self.order.len() {
                    break;
                }
                out.push(*one);
            }
            out
        };
        starts.map(row).collect()
    }

    fn judge(&mut self) {
        let rows = self.rows();
        let most = rows.iter().map(Vec::len).max().unwrap_or(1);
        for row in rows.iter().filter(|row| row.len() == most) {
            let (first, last) = (self.placed[&row[0]].at, self.placed[&row[most - 1]].at);
            let side = |twice: i32| 1 + twice.signum();
            let (mut right, mut left, mut above) = (0, 0, 0);
            for placed in self.placed.values() {
                let over = side(placed.at.1 - first.1);
                let east = side(2 * placed.at.0 - first.0 - last.0);
                right += over * east;
                left += (2 - over) * (2 - east);
                above += over;
            }
            let key = (-(most as i32), -right, left, -above);
            if self.best.as_ref().is_some_and(|(best, _)| *best < key) {
                continue;
            }
            let Some(one) = self.numbered() else { continue };
            match &mut self.best {
                Some((best, ways)) if *best == key => {
                    if !ways.contains(&one) {
                        ways.push(one);
                    }
                }
                _ => self.best = Some((key, vec![one])),
            }
        }
    }

    /// Por dónde se empieza (P-25.3.3.1.1): el anillo de más arriba, y de ésos el de más a la derecha;
    /// en él, el primer átomo sin fusionar contra el reloj. Si no tiene, el que venga después.
    fn first(&self, outline: &[usize]) -> Option<usize> {
        let (ring, placed) = self.placed.iter().max_by_key(|(_, one)| (one.at.1, one.at.0))?;
        let sides = self.sides_of(*ring);
        let (own, _, _) =
            sides.iter().min_by_key(|(own, _, _)| (placed.sides[*own] + 8 - NORTH) % 8).copied()?;
        let mut atoms = self.web.rings[*ring].clone();
        if self.back {
            atoms.reverse();
        }
        let alone = |atom: usize| self.web.shared(self.mask, atom) == 1;
        // El lado «own» une, en el sentido en que se recorre, sus dos átomos: se sigue desde el segundo.
        let size = atoms.len();
        let round = (1..=size).map(|step| atoms[(own + step) % size]);
        if let Some(atom) = round.clone().find(|atom| alone(*atom)) {
            return Some(atom);
        }
        let from = round.into_iter().find_map(|atom| outline.iter().position(|one| *one == atom))?;
        (0..outline.len()).map(|step| outline[(from + step) % outline.len()]).find(|atom| alone(*atom))
    }

    fn numbered(&self) -> Option<Numbering> {
        let mut outline = self.web.outline(self.mask, self.back);
        let first = self.first(&outline)?;
        let at = outline.iter().position(|atom| *atom == first)?;
        outline.rotate_left(at);
        Some(self.web.labelled(self.mask, outline))
    }
}

impl Fused {
    /// Los localizadores que salen de recorrer el contorno así (P-25.3.3.1.1, .2 y .3).
    pub fn labelled(&self, mask: u32, outline: Vec<usize>) -> Numbering {
        let mut labels: BTreeMap<usize, Label> = BTreeMap::new();
        let (mut number, mut letters) = (0, 0);
        for atom in &outline {
            if self.shared(mask, *atom) > 1 && self.z[*atom] == 6 {
                letters += 1;
                labels.insert(*atom, Label::fusion(number, letters));
            } else {
                number += 1;
                letters = 0;
                labels.insert(*atom, Label::new(number));
            }
        }
        // Lo de dentro: a cuántos enlaces está del contorno, y de qué átomos de él.
        let inside: Vec<usize> =
            self.atoms(mask).into_iter().filter(|atom| !labels.contains_key(atom)).collect();
        let reach = |atom: usize| -> (usize, Vec<Label>) {
            let mut seen: BTreeMap<usize, usize> = BTreeMap::from([(atom, 0)]);
            let mut open = VecDeque::from([atom]);
            let mut out: (usize, Vec<Label>) = (usize::MAX, Vec::new());
            while let Some(at) = open.pop_front() {
                let far = seen[&at];
                if far > out.0 {
                    break;
                }
                if let Some(label) = (at != atom).then(|| labels.get(&at)).flatten() {
                    out.0 = far;
                    out.1.push(label.clone());
                    continue;
                }
                for next in &self.near[at] {
                    if self.of_atom[*next] & mask != 0 && !seen.contains_key(next) {
                        seen.insert(*next, far + 1);
                        open.push_back(*next);
                    }
                }
            }
            out.1.sort();
            out
        };
        let mut waiting: Vec<(usize, Vec<Label>, usize)> = inside
            .iter()
            .map(|atom| {
                let (far, ends) = reach(*atom);
                (far, ends, *atom)
            })
            .collect();
        waiting.sort_by(|a, b| (a.0, &a.1).cmp(&(b.0, &b.1)));
        let element = |atom: usize| REPLACEMENT.iter().position(|(z, _)| *z == self.z[atom]);
        let mut hetero: Vec<&(usize, Vec<Label>, usize)> =
            waiting.iter().filter(|(_, _, atom)| self.z[*atom] != 6).collect();
        hetero.sort_by_key(|(far, ends, atom)| (ends.first().cloned(), *far, element(*atom)));
        let mut inner: Vec<(usize, Label)> = Vec::new();
        for (_, _, atom) in hetero {
            number += 1;
            inner.push((*atom, Label::new(number)));
        }
        for (far, ends, atom) in waiting.iter().filter(|(_, _, atom)| self.z[*atom] == 6) {
            let free = ends.iter().map(|label| label.inside(*far));
            let free = free.into_iter().find(|label| !inner.iter().any(|(_, one)| one == label));
            inner.push((*atom, free.unwrap_or_else(|| ends[0].inside(*far + 1))));
        }
        labels.extend(inner);
        Numbering { outline, labels }
    }

    /// La numeración del sistema que forman estos anillos.
    pub fn numbered(&self, mask: u32) -> Option<Numbered> {
        let mut best: Option<(Orientation, Vec<Numbering>)> = None;
        let mut order: Vec<usize> = Vec::new();
        let mut open = VecDeque::from([mask.trailing_zeros() as usize]);
        while let Some(ring) = open.pop_front() {
            if order.contains(&ring) {
                continue;
            }
            order.push(ring);
            let bonds = self.of_bond.values().filter(|of| of.iter().any(|(one, _)| *one == ring));
            open.extend(bonds.flatten().map(|(one, _)| *one).filter(|one| mask >> one & 1 == 1));
        }
        for limit in 0..24 {
            let mut found = false;
            for back in [false, true] {
                let mut search = Search {
                    web: self,
                    mask,
                    back,
                    order: order.clone(),
                    options: BTreeMap::new(),
                    placed: BTreeMap::new(),
                    nodes: 0,
                    limit,
                    found: false,
                    best: best.take(),
                };
                for ring in &order {
                    let size = self.rings[*ring].len();
                    let used: Vec<usize> = search.sides_of(*ring).iter().map(|(own, _, _)| *own).collect();
                    let mut seen: Vec<Vec<u8>> = Vec::new();
                    let mut options = Vec::new();
                    for shape in shapes(size) {
                        for turn in 0..size {
                            let sides: Vec<u8> = (0..size).map(|at| shape[(at + turn) % size]).collect();
                            let kept: Vec<u8> = used.iter().map(|at| sides[*at]).collect();
                            if !seen.contains(&kept) {
                                seen.push(kept);
                                options.push(sides);
                            }
                        }
                    }
                    search.options.insert(*ring, options);
                }
                search.put(0, 0);
                if search.nodes > NODES {
                    return None;
                }
                found |= search.found;
                best = search.best;
            }
            if found {
                break;
            }
        }
        let (orientation, ways) = best?;
        // P-25.3.3.1.2, de la (a) a la (e).
        let key = |way: &Numbering| {
            let all: Vec<usize> = way.labels.keys().copied().collect();
            let hetero = way.of(all.iter().copied().filter(|a| self.z[*a] != 6));
            let each: Vec<Vec<Label>> = REPLACEMENT
                .iter()
                .map(|(z, _)| way.of(all.iter().copied().filter(|a| self.z[*a] == *z)))
                .collect();
            let fusion = |a: &usize| self.shared(mask, *a) > 1;
            // Los del contorno; los de dentro sólo si todo lo demás empata.
            let rim = |a: &usize| way.outline.contains(a);
            let carbon = way.of(all.iter().copied().filter(|a| self.z[*a] == 6 && fusion(a) && rim(a)));
            let core = way.of(all.iter().copied().filter(|a| self.z[*a] == 6 && !rim(a)));
            let fused: Vec<Vec<Label>> = REPLACEMENT
                .iter()
                .map(|(z, _)| way.of(all.iter().copied().filter(|a| self.z[*a] == *z && fusion(a))))
                .collect();
            let inner = all.iter().filter(|a| self.z[**a] != 6 && !way.outline.contains(a));
            let inner = inner
                .flat_map(|a| way.of(self.near[*a].iter().copied().filter(|n| way.labels.contains_key(n))));
            let inner: Vec<Label> = inner.collect();
            (hetero, each, carbon, fused, inner, core)
        };
        let mut keyed: Vec<_> = ways.into_iter().map(|way| (key(&way), way)).collect();
        keyed.sort_by(|a, b| a.0.cmp(&b.0));
        let first = keyed.first()?.0.clone();
        let ways = keyed.into_iter().take_while(|(key, _)| *key == first).map(|(_, way)| way).collect();
        Some(Numbered { ways, row: (-orientation.0) as usize })
    }
}
