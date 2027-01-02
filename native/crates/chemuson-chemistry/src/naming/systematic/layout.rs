//! Cómo se coloca y se numera un sistema fusionado (P-25.3.2.3 y P-25.3.3).
//!
//! La norma numera sobre un dibujo: anillos en fila, los más posibles arriba a la derecha. Aquí no hay
//! dibujo sino a qué lado de cada anillo cae cada enlace compartido, que es lo único que usan los
//! criterios. No se mira cómo está dibujada la molécula.

use std::cell::{Cell, RefCell};
use std::collections::{BTreeMap, VecDeque};

use super::skeleton::{Stop, REPLACEMENT};
use super::words::Label;

/// Un sistema de anillos que se tocan de dos en dos por un enlace, con sus anillos en el sentido del reloj.
pub struct Fused<'a> {
    pub z: Vec<u8>,
    pub near: Vec<Vec<usize>>,
    pub rings: Vec<Vec<usize>>,
    /// Los anillos de cada átomo, como un conjunto de bits.
    pub of_atom: Vec<u32>,
    /// Los anillos de cada enlace (átomos en orden) y el sitio que ocupa en cada uno.
    pub of_bond: BTreeMap<(usize, usize), Vec<(usize, usize)>>,
    /// Lo que ya se ha numerado: un mismo trozo se pregunta muchas veces.
    known: RefCell<BTreeMap<u32, Option<Numbered>>>,
    /// Lo que se lleva gastado en colocar anillos, entre todos los trozos.
    work: Cell<usize>,
    pub stop: Stop<'a>,
}

/// Cuántos anillos se saben manejar: lo que cabe en un conjunto de bits, y de sobra.
pub const RINGS: usize = 24;

pub fn pair(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

impl<'a> Fused<'a> {
    /// El sistema, si todo él es de fusión: orto o peri, sin puentes, espiros ni agujeros.
    pub fn new(
        z: Vec<u8>,
        near: Vec<Vec<usize>>,
        mut rings: Vec<Vec<usize>>,
        stop: Stop<'a>,
    ) -> Option<Fused<'a>> {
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
        let (known, work) = (RefCell::default(), Cell::new(0));
        let all = Fused { z, near, rings, of_atom, of_bond, known, work, stop };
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
#[derive(Clone)]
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
            let hexagon = HEXAGON;
            for at in 0..6 {
                let mut sides = hexagon.to_vec();
                match size {
                    5 => drop(sides.remove(at)),
                    7 => sides.insert(at, hexagon[at]),
                    _ => continue,
                }
                out.push(sides);
                if size == 7 {
                    // La segunda de la figura: cabe entera en la retícula, sin un lado y con sus dos vecinos
                    // dobles.
                    let (before, after) = (hexagon[(at + 5) % 6], hexagon[(at + 1) % 6]);
                    let mut sides = Vec::with_capacity(7);
                    for side in hexagon.into_iter().filter(|side| *side != hexagon[at]) {
                        sides.extend(std::iter::repeat_n(
                            side,
                            if side == before || side == after { 2 } else { 1 },
                        ));
                    }
                    out.push(sides);
                }
            }
            out
        }
    }
}

fn apart(a: u8, b: u8) -> usize {
    let gap = (a as i32 - b as i32).rem_euclid(8);
    gap.min(8 - gap) as usize
}

/// Los seis lados de un hexágono, siguiendo el reloj desde la izquierda.
const HEXAGON: [u8; 6] = [4, 3, 1, 0, 7, 5];

/// Qué lado le falta a un heptágono que cabe en la retícula: el que se abrió para meter un vértice más.
fn opened(shape: &[u8]) -> Option<usize> {
    let times = |side: u8| shape.iter().filter(|one| **one == side).count();
    let at = (shape.len() == 7).then(|| HEXAGON.iter().position(|side| times(*side) == 0))??;
    (times(HEXAGON[(at + 5) % 6]) == 2 && times(HEXAGON[(at + 1) % 6]) == 2).then_some(at)
}

/// Del centro de un anillo al medio de uno de sus lados, en sextos de [`STEP`].
fn reach(shape: &[u8], own: usize) -> (i128, i128) {
    // Los vértices del hexágono, en sextos: el que va antes de cada lado.
    const CORNER: [(i128, i128); 6] = [(-12, -4), (-12, 4), (0, 8), (12, 4), (12, -4), (0, -8)];
    let plain = STEP[shape[own] as usize];
    let plain = (6 * i128::from(plain.0), 6 * i128::from(plain.1));
    let Some(at) = opened(shape) else { return plain };
    let (a, b) = (CORNER[at], CORNER[(at + 1) % 6]);
    let before = shape[own] == HEXAGON[(at + 5) % 6] && shape[(own + 6) % 7] == shape[own];
    let after = shape[own] == HEXAGON[(at + 1) % 6] && shape[(own + 1) % 7] == shape[own];
    match (before, after) {
        (true, _) => (a.0 + b.0 / 2, a.1 + b.1 / 2),
        (_, true) => (b.0 + a.0 / 2, b.1 + a.1 / 2),
        _ => plain,
    }
}

/// Lo que un lado compartido pide al vecino: dirección, dónde está su mitad y si es vertical.
type Side = (u8, (i128, i128), bool);

/// Si un lado que mira al este o al oeste es vertical de verdad. En un heptágono inclinado no lo son los que
/// tocan el sitio donde sobra un lado: para la fila están las formas de P-25.3.2.3.1, que no lo tienen ahí.
/// En un pentágono da lo mismo —las otras formas ya dan esa fila— y distinguirlo multiplica la búsqueda.
fn upright(shape: &[u8], own: usize) -> bool {
    let tilted = shape.len() == 7 && !shape.iter().any(|side| matches!(side, 2 | 6));
    if opened(shape).is_some() {
        // El lado que se corre por el vértice de más queda fuera del eje.
        let plain = STEP[shape[own] as usize];
        return reach(shape, own) == (6 * i128::from(plain.0), 6 * i128::from(plain.1));
    }
    if !tilted {
        return true;
    }
    let times = |side: u8| shape.iter().filter(|one| **one == side).count();
    let at = HEXAGON.iter().position(|side| *side == shape[own]).unwrap_or(0);
    [(at + 5) % 6, at, (at + 1) % 6].iter().all(|one| times(HEXAGON[*one]) == 1)
}

/// Dónde está cada anillo, en partes de `one`: lo que mide la mitad de un paso entre vecinos.
struct Spots {
    at: BTreeMap<usize, (i128, i128)>,
    one: i128,
}

/// Tope de colocaciones que se miran en un trozo.
const NODES: usize = 60_000;
/// Tope para el sistema entero, en la misma moneda: cada colocación completa cuesta el cuadrado de sus
/// anillos, que es lo que se tarda en resolver dónde cae cada uno. Un fulereno abierto tiene cientos de
/// trozos, y cada uno por separado parece barato.
const WORK: usize = 1_000_000;

struct Search<'a> {
    web: &'a Fused<'a>,
    mask: u32,
    back: bool,
    order: Vec<usize>,
    /// De cada anillo, sus lados compartidos: el suyo, con quién y cuál es del otro.
    sides: Vec<Vec<(usize, usize, usize)>>,
    options: BTreeMap<usize, Vec<Vec<u8>>>,
    /// Hacia dónde mira cada lado de los anillos ya puestos.
    placed: BTreeMap<usize, Vec<u8>>,
    nodes: usize,
    limit: usize,
    found: bool,
    best: Option<(Orientation, Vec<Numbering>)>,
}

/// Los criterios de P-25.3.2.3.3; lo mayor va en negativo. Los cuadrantes se cuentan en cuartos.
type Orientation = (i32, i32, i32, i32);

impl Search<'_> {
    /// El sitio de un enlace dentro de su anillo, en el sentido en que se recorre.
    fn sides_of(&self, ring: usize) -> &[(usize, usize, usize)] {
        &self.sides[ring]
    }

    fn sides_in(web: &Fused, mask: u32, back: bool, ring: usize) -> Vec<(usize, usize, usize)> {
        let size = web.rings[ring].len();
        let all = web.of_bond.values().filter_map(|of| {
            let own = of.iter().find(|(one, _)| *one == ring)?;
            let other = of.iter().find(|(one, _)| *one != ring && mask >> one & 1 == 1)?;
            // El lado k va del átomo k al siguiente; vista la lista al revés, es el que empieza donde acababa.
            let turn = |at: usize, size: usize| if back { (2 * size - 2 - at) % size } else { at };
            Some((turn(own.1, size), other.0, turn(other.1, web.rings[other.0].len())))
        });
        all.collect()
    }

    fn put(&mut self, step: usize, cost: usize) {
        self.nodes += 1;
        if self.nodes > NODES || self.web.spent() {
            return;
        }
        let Some(ring) = self.order.get(step).copied() else {
            self.judge(cost);
            return;
        };
        let sides = self.sides_of(ring).to_vec();
        for option in self.options[&ring].clone() {
            let mut bill = cost;
            for (own, other, its) in &sides {
                let Some(placed) = self.placed.get(other) else { continue };
                let gap = apart(option[*own], (placed[*its] + 4) % 8);
                // Los grandes no tienen forma fijada: un octavo de más no los deforma.
                let big = option.len().max(placed.len()) > 7;
                bill += if big && gap == 1 { 0 } else { gap };
            }
            if bill > self.limit {
                continue;
            }
            self.placed.insert(ring, option);
            self.put(step + 1, bill);
            self.placed.remove(&ring);
        }
    }

    /// El sitio de cada anillo: el que mejor cumple todos los contactos a la vez. Un sistema con
    /// pentágonos o heptágonos no cierra sobre la cuadrícula, y ponerlos uno detrás de otro haría
    /// depender el dibujo del orden en que se recorren. Se resuelve en enteros, sin redondeos.
    fn spots(&self) -> Option<Spots> {
        let rings = &self.order;
        let size = rings.len();
        let of = |ring: usize| rings.iter().position(|one| *one == ring);
        // El primero se clava en el origen; de los demás, la suma de lo que dicen sus vecinos.
        let mut rows = vec![vec![0i128; size + 2]; size];
        rows[0][0] = 1;
        for (row, ring) in rings.iter().enumerate().skip(1) {
            for &(own, other, its) in self.sides_of(*ring) {
                let col = of(other)?;
                let (mine, theirs) = (reach(&self.placed[ring], own), reach(&self.placed[&other], its));
                rows[row][row] += 2;
                rows[row][col] -= 2;
                rows[row][size] += theirs.0 - mine.0;
                rows[row][size + 1] += theirs.1 - mine.1;
            }
        }
        // Eliminación de Bareiss: todas las divisiones son exactas y el determinante queda de denominador.
        let mut last = 1i128;
        for pivot in 0..size {
            let swap = (pivot..size).find(|row| rows[*row][pivot] != 0)?;
            if swap != pivot {
                rows.swap(swap, pivot);
                rows[pivot].iter_mut().for_each(|one| *one = -*one);
            }
            let top = rows[pivot].clone();
            for (at, row) in rows.iter_mut().enumerate() {
                if at == pivot {
                    continue;
                }
                let head = row[pivot];
                for (one, above) in row.iter_mut().zip(&top) {
                    let product = one.checked_mul(top[pivot])?.checked_sub(head.checked_mul(*above)?)?;
                    *one = product / last;
                }
            }
            last = top[pivot];
        }
        let sign = last.signum();
        let at = rings
            .iter()
            .enumerate()
            .map(|(at, ring)| (*ring, (sign * rows[at][size], sign * rows[at][size + 1])));
        // Los desplazamientos van en sextos.
        Some(Spots { at: at.collect(), one: 6 * last.abs() })
    }

    /// Cuánto falta para que los anillos cierren: la menor deformación posible (P-25.3.2.3.2) también es ésta.
    fn gaps(&self, spots: &Spots) -> usize {
        let mut out = 0;
        for ring in &self.order {
            for &(own, other, its) in self.sides_of(*ring) {
                let (mine, theirs) = (reach(&self.placed[ring], own), reach(&self.placed[&other], its));
                let (here, there) = (spots.at[ring], spots.at[&other]);
                out += (2 * (here.0 - there.0) - (theirs.0 - mine.0) * (spots.one / 6)).abs();
                out += (2 * (here.1 - there.1) - (theirs.1 - mine.1) * (spots.one / 6)).abs();
            }
        }
        // Cada contacto se ha contado desde sus dos anillos, y el sitio va al doble.
        ((out + 4 * spots.one - 1) / (4 * spots.one)).try_into().unwrap_or(usize::MAX)
    }

    /// Las filas de esta colocación: anillos seguidos por sus lados verticales. Un anillo con dos vecinos
    /// al mismo lado no está en fila con ninguno: el eje no puede pasar por los dos.
    fn rows(&self) -> Vec<Vec<usize>> {
        let beside = |ring: usize, way: u8| {
            let sides = self.sides_of(ring).iter().copied();
            let mut all = sides
                .filter(|(own, _, _)| self.placed[&ring][*own] == way && upright(&self.placed[&ring], *own));
            let one = all.next();
            one.filter(|_| all.next().is_none())
        };
        let east = |ring: usize| {
            let (_, other, _) = beside(ring, EAST)?;
            beside(other, WEST).filter(|(_, back, _)| *back == ring).map(|_| other)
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

    fn judge(&mut self, cost: usize) {
        self.web.spend(self.order.len() * self.order.len());
        let Some(spots) = self.spots() else { return };
        let near = |a: &(i128, i128), b: &(i128, i128)| (a.0 - b.0).abs() + (a.1 - b.1).abs() < spots.one;
        let all: Vec<&(i128, i128)> = spots.at.values().collect();
        let clashes = (0..all.len()).filter(|at| all[..*at].iter().any(|one| near(one, all[*at]))).count();
        if cost + clashes + self.gaps(&spots) > self.limit {
            return;
        }
        self.found = true;
        let rows = self.rows();
        let most = rows.iter().map(Vec::len).max().unwrap_or(1);
        for row in rows.iter().filter(|row| row.len() == most) {
            let (first, last) = (spots.at[&row[0]], spots.at[&row[most - 1]]);
            // Lo que se sale del eje menos de medio paso lo corta el eje.
            let side = |twice: i128| 1 + if twice.abs() < spots.one { 0 } else { twice.signum() as i32 };
            let (mut right, mut left, mut above) = (0, 0, 0);
            for (ring, at) in &spots.at {
                let over = if row.contains(ring) { 1 } else { side(2 * at.1 - first.1 - last.1) };
                let east = side(2 * at.0 - first.0 - last.0);
                right += over * east;
                left += (2 - over) * (2 - east);
                above += over;
            }
            let key = (-(most as i32), -right, left, -above);
            if self.best.as_ref().is_some_and(|(best, _)| *best < key) {
                continue;
            }
            for one in self.numbered(&spots, row) {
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
    }

    /// Por dónde se empieza (P-25.3.3.1.1): el anillo de más arriba, y de ésos el de más a la derecha;
    /// en él, el primer átomo sin fusionar contra el reloj. Si no tiene, el que venga después.
    fn first(&self, ring: usize, outline: &[usize]) -> Option<usize> {
        let sides = self.sides_of(ring);
        let placed = &self.placed[&ring];
        let size = placed.len();
        // De dos lados que miran igual, el que va después siguiendo el reloj es el más cercano al norte.
        let after =
            |own: usize| (1..size).take_while(|step| placed[(own + step) % size] == placed[own]).count();
        let turn = |own: usize| ((placed[own] + 8 - NORTH) % 8, after(own));
        let (own, _, _) = sides.iter().min_by_key(|(own, _, _)| turn(*own)).copied()?;
        let mut atoms = self.web.rings[ring].clone();
        if self.back {
            atoms.reverse();
        }
        let alone = |atom: usize| self.web.shared(self.mask, atom) == 1;
        // El lado «own» une, en el sentido en que se recorre, sus dos átomos: se sigue desde el segundo.
        let round = (1..=size).map(|step| atoms[(own + step) % size]);
        if let Some(atom) = round.clone().find(|atom| alone(*atom)) {
            return Some(atom);
        }
        let from = round.into_iter().find_map(|atom| outline.iter().position(|one| *one == atom))?;
        (0..outline.len()).map(|step| outline[(from + step) % outline.len()]).find(|atom| alone(*atom))
    }

    /// El piso de cada anillo sobre la fila (P-25.3.3.1.1): por un lado vertical se sigue en el mismo, y por
    /// otro se sube o se baja uno, mida lo que mida el anillo. El más cercano a la fila, si hay dos caminos.
    fn floors(&self, row: &[usize]) -> BTreeMap<usize, i32> {
        let mut floors: BTreeMap<usize, i32> = row.iter().map(|ring| (*ring, 0)).collect();
        let mut open: VecDeque<usize> = row.iter().copied().collect();
        while let Some(ring) = open.pop_front() {
            for (own, other, _) in self.sides_of(ring) {
                let step = match self.placed[&ring][*own] {
                    EAST | WEST => 0,
                    1..=3 => 1,
                    _ => -1,
                };
                let floor = floors[&ring] + step;
                if floors.get(other).is_none_or(|old| floor.abs() < old.abs()) {
                    floors.insert(*other, floor);
                    open.push_back(*other);
                }
            }
        }
        floors
    }

    /// Una por cada anillo que esté arriba a la derecha; sólo son varios si se pisan.
    fn numbered(&self, spots: &Spots, row: &[usize]) -> Vec<Numbering> {
        let floors = self.floors(row);
        let floor = |ring: usize| (floors[&ring], spots.at[&ring].0);
        let Some(top) = self.order.iter().map(|ring| floor(*ring)).max() else { return Vec::new() };
        let rings = self.order.iter().filter(|ring| floor(**ring) == top);
        let way = |ring: usize| {
            let mut outline = self.web.outline(self.mask, self.back);
            let first = self.first(ring, &outline)?;
            let at = outline.iter().position(|atom| *atom == first)?;
            outline.rotate_left(at);
            Some(self.web.labelled(self.mask, outline))
        };
        rings.filter_map(|ring| way(*ring)).collect()
    }
}

impl Fused<'_> {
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

    /// Apunta trabajo, y dice si queda.
    pub fn spend(&self, work: usize) -> bool {
        self.work.set(self.work.get() + work);
        !self.spent()
    }

    /// Da el trabajo por agotado: alguna búsqueda se quedó a medias.
    pub fn exhaust(&self) {
        self.work.set(WORK + 1);
    }

    /// Lo que lleva gastado este sistema.
    pub fn worked(&self) -> usize {
        self.work.get()
    }

    /// Si se acabó el trabajo de este sistema: lo que salga después no es de fiar.
    fn spent(&self) -> bool {
        self.work.get() > WORK || (self.stop)()
    }

    /// La numeración del sistema que forman estos anillos.
    pub fn numbered(&self, mask: u32) -> Option<Numbered> {
        if let Some(known) = self.known.borrow().get(&mask) {
            return known.clone();
        }
        let found = self.laid(mask);
        self.known.borrow_mut().insert(mask, found.clone());
        found
    }

    fn laid(&self, mask: u32) -> Option<Numbered> {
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
                    sides: (0..self.rings.len())
                        .map(|ring| Search::sides_in(self, mask, back, ring))
                        .collect(),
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
                    let mut seen: Vec<Vec<Side>> = Vec::new();
                    let mut options = Vec::new();
                    for shape in shapes(size) {
                        for turn in 0..size {
                            let sides: Vec<u8> = (0..size).map(|at| shape[(at + turn) % size]).collect();
                            let told = |at: &usize| (sides[*at], reach(&sides, *at), upright(&sides, *at));
                            let kept: Vec<_> = used.iter().map(told).collect();
                            if !seen.contains(&kept) {
                                seen.push(kept);
                                options.push(sides);
                            }
                        }
                    }
                    search.options.insert(*ring, options);
                }
                search.put(0, 0);
                if !self.spend(search.nodes) || search.nodes > NODES {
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
