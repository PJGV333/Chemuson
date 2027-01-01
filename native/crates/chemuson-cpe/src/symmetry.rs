//! Equivalencia de átomos por refinamiento de colores.
//!
//! Dos átomos están en la misma clase si no hay forma de distinguirlos
//! mirando lo que tienen alrededor, por lejos que se mire. Es lo que hace
//! que en el tolueno haya un orto, un meta y un para, y que en el
//! adamantano sólo haya dos clases de carbono.
//!
//! **Lo que esto es y lo que no.** Es refinamiento iterativo de colores
//! —Morgan, o 1-WL—: dos átomos de la misma clase *pueden* ser
//! equivalentes, pero no está demostrado que lo sean. En grafos muy
//! regulares el método los junta sin que haya automorfismo que los lleve el
//! uno al otro. Para contar hidrógenos equivalentes en un espectro o para
//! numerar un anillo es lo que se usa; para afirmar que dos átomos son
//! idénticos hace falta un automorfismo, y eso es otra cosa.
//!
//! Un hidrógeno dibujado se trata como el implícito que es: dibujar uno de los
//! tres de un metilo no lo distingue del otro metilo.

use std::borrow::Cow;
use std::collections::BTreeMap;

use crate::graph::{Link, Molecule};

/// El reparto de los átomos en clases.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Classes {
    /// Clase de cada átomo, por índice de la foto.
    pub of_atom: Vec<usize>,
    /// Cuántas clases distintas han salido.
    pub count: usize,
}

impl Classes {
    /// Los átomos de cada clase, en orden.
    pub fn orbits(&self) -> Vec<Vec<usize>> {
        let mut orbits = vec![Vec::new(); self.count];
        for (atom, class) in self.of_atom.iter().enumerate() {
            orbits[*class].push(atom);
        }
        orbits
    }

    pub fn same(&self, a: usize, b: usize) -> bool {
        self.of_atom[a] == self.of_atom[b]
    }

    /// Cuántos átomos hay en la clase de este átomo.
    pub fn size_of(&self, atom: usize) -> usize {
        let class = self.of_atom[atom];
        self.of_atom.iter().filter(|other| **other == class).count()
    }
}

/// Lo que distingue a un átomo antes de mirar a sus vecinos: elemento o etiqueta,
/// isótopo, carga, hidrógenos, grado y radical.
///
/// La etiqueta cuenta porque un `R1` y un `R2` no son lo mismo aunque ninguno
/// sea un elemento. Dos restos con **la misma** etiqueta sí se tienen por iguales.
type Look = (u8, String, i32, i32, i32, usize, bool);

fn first_colour(m: &Molecule, atom: usize) -> Look {
    let seen = m.atom(atom);
    let label = if seen.is_pseudo() { seen.element.clone() } else { String::new() };
    (seen.z, label, seen.isotope.unwrap_or(0), seen.charge, seen.hydrogens, m.degree(atom), seen.radical)
}

/// Lo que distingue a un enlace: qué clase de unión es y su orden efectivo.
///
/// Un enlace de un anillo aromático no es ni sencillo ni doble y lleva orden
/// cero: las formas de Kekulé describen la misma molécula. Lo mismo vale para un
/// reparto que se ha deducido de unas marcas, porque cuál salió es arbitrario.
/// La marca del documento **no** distingue por sí sola: un benceno marcado y uno
/// en Kekulé son el mismo benceno.
fn bond_looks(m: &Molecule) -> Vec<(Link, i32)> {
    let rings = m.rings();
    let mut soft: Vec<bool> = (0..m.bond_count())
        .map(|bond| m.bond(bond).aromatic && (m.kekule().derived[bond] || m.kekule().unresolved[bond]))
        .collect();
    for (ring, answer) in rings.rings.iter().zip(crate::chemistry::aromaticity(m, rings)) {
        if answer.0 == crate::chemistry::Aromatic::Yes {
            for bond in &ring.bonds {
                soft[*bond] = true;
            }
        }
    }
    (0..m.bond_count()).map(|bond| (m.bond(bond).kind, if soft[bond] { 0 } else { m.order(bond) })).collect()
}

/// La molécula sin los hidrógenos dibujados, que se cuentan en su átomo, y a
/// dónde ha ido cada átomo.
struct Folded<'a> {
    m: Cow<'a, Molecule>,
    /// Índice en `m`; el de su átomo si es un hidrógeno dibujado.
    to: Vec<usize>,
    drawn: Vec<bool>,
}

impl<'a> Folded<'a> {
    fn new(m: &'a Molecule) -> Folded<'a> {
        let n = m.atom_count();
        let drawn: Vec<bool> = (0..n).map(|atom| m.is_drawn_hydrogen(atom)).collect();
        if !drawn.contains(&true) {
            return Folded { m: Cow::Borrowed(m), to: (0..n).collect(), drawn };
        }
        let mut to = vec![0; n];
        let mut atoms = Vec::new();
        for atom in (0..n).filter(|atom| !drawn[*atom]) {
            to[atom] = atoms.len();
            let extra = m.neighbors(atom).iter().filter(|other| drawn[other.atom]).count();
            let mut seen = m.atom(atom).clone();
            seen.hydrogens += extra as i32;
            atoms.push(seen);
        }
        for atom in (0..n).filter(|atom| drawn[*atom]) {
            to[atom] = to[m.neighbors(atom)[0].atom];
        }
        let bonds = (0..m.bond_count())
            .filter(|bond| {
                let (a, b) = m.ends(*bond);
                !drawn[a] && !drawn[b]
            })
            .map(|bond| m.bond(bond).clone())
            .collect();
        Folded { m: Cow::Owned(Molecule::new(atoms, bonds, m.policy())), to, drawn }
    }

    /// Un reparto de la molécula plegada, dicho para la original: los hidrógenos
    /// dibujados van juntos si lo van sus átomos.
    fn unfold(&self, of_atom: &[usize], count: usize) -> (Vec<usize>, usize) {
        let mut extra: BTreeMap<usize, usize> = BTreeMap::new();
        let out = (0..self.to.len())
            .map(|atom| {
                let class = of_atom[self.to[atom]];
                if !self.drawn[atom] {
                    return class;
                }
                let next = count + extra.len();
                *extra.entry(class).or_insert(next)
            })
            .collect();
        (out, count + extra.len())
    }
}

/// Clases de equivalencia de los átomos de la foto.
pub fn classes(m: &Molecule) -> Classes {
    let folded = Folded::new(m);
    let found = refine(&folded.m, &bond_looks(&folded.m));
    let (of_atom, count) = folded.unfold(&found.of_atom, found.count);
    Classes { of_atom, count }
}

/// El reparto más grueso en el que dos átomos de la misma clase tienen los mismos vecinos en
/// cada clase y por los mismos enlaces. Es **único**, así que da igual en qué orden se parta.
///
/// Dar vueltas a la molécula entera hasta que nada cambie cuesta tantas vueltas como enlaces
/// tenga de largo: en una cadena, el cuadrado de su tamaño. Aquí sólo se vuelve a mirar
/// alrededor de lo que se acaba de partir, y de los trozos de una clase se dejan sin mirar los
/// del mayor, porque lo que se ve de él es lo que se veía de la clase menos lo de los demás
/// (Hopcroft; con multiplicidades, Cardon y Crochemore). Un átomo se mira tantas veces como su
/// clase se queda en la mitad: el logaritmo del tamaño.
fn refine(m: &Molecule, looks: &[(Link, i32)]) -> Classes {
    let n = m.atom_count();
    let look: Vec<usize> = numbered(looks.iter());
    let first: Vec<Look> = (0..n).map(|atom| first_colour(m, atom)).collect();
    let mut class = numbered(first.iter());
    let count = class.iter().max().map_or(0, |last| last + 1);
    // Los átomos, juntos por clases: cada clase es un trozo seguido de `row`.
    let mut row: Vec<usize> = (0..n).collect();
    row.sort_by_key(|atom| class[*atom]);
    let mut at = vec![0; n];
    let mut blocks: Vec<(usize, usize)> = vec![(0, 0); count];
    for (place, atom) in row.iter().enumerate() {
        at[*atom] = place;
        let block = &mut blocks[class[*atom]];
        if block.1 == 0 {
            block.0 = place;
        }
        block.1 += 1;
    }
    let mut waiting = vec![true; count];
    let mut queue: Vec<usize> = (0..count).rev().collect();
    while let Some(splitter) = queue.pop() {
        waiting[splitter] = false;
        // Lo que cada vecino ve de esta clase: por qué enlaces, y cuántas veces.
        let (start, size) = blocks[splitter];
        let mut seen: Vec<(usize, usize)> = row[start..start + size]
            .iter()
            .flat_map(|atom| m.neighbors(*atom).iter().map(|other| (other.atom, look[other.bond])))
            .collect();
        seen.sort_unstable();
        let view = |range: &std::ops::Range<usize>| seen[range.clone()].iter().map(|(_, look)| *look);
        let mut touched: Vec<(usize, std::ops::Range<usize>)> = Vec::new();
        let mut from = 0;
        for one in seen.chunk_by(|a, b| a.0 == b.0) {
            touched.push((one[0].0, from..from + one.len()));
            from += one.len();
        }
        touched.sort_unstable_by(|(a, x), (b, y)| {
            class[*a].cmp(&class[*b]).then_with(|| view(x).cmp(view(y))).then(a.cmp(b))
        });
        let mut rest = &touched[..];
        while let Some((atom, _)) = rest.first() {
            let old = class[*atom];
            let (mine, others) = rest.split_at(rest.partition_point(|(atom, _)| class[*atom] == old));
            rest = others;
            // Quien no ve la clase se queda donde estaba; si la ven todos, el primer grupo.
            let mut groups: Vec<_> = mine.chunk_by(|(_, x), (_, y)| view(x).eq(view(y))).collect();
            if mine.len() == blocks[old].1 {
                groups.remove(0);
            }
            let mut pieces = vec![old];
            for group in groups {
                let new = blocks.len();
                for (atom, _) in group {
                    // El último de la clase vieja pasa a ser el primero de la nueva.
                    blocks[old].1 -= 1;
                    let (here, end) = (at[*atom], blocks[old].0 + blocks[old].1);
                    row.swap(here, end);
                    at[row[here]] = here;
                    at[row[end]] = end;
                }
                blocks.push((blocks[old].0 + blocks[old].1, group.len()));
                group.iter().for_each(|(atom, _)| class[*atom] = new);
                waiting.push(false);
                pieces.push(new);
            }
            if pieces.len() == 1 {
                continue;
            }
            let largest = pieces.iter().copied().max_by_key(|piece| blocks[*piece].1);
            let whole = !waiting[old];
            for piece in pieces {
                if !waiting[piece] && !(whole && Some(piece) == largest) {
                    waiting[piece] = true;
                    queue.push(piece);
                }
            }
        }
    }
    // El número de cada clase, por el primero de sus átomos: no depende de cómo se partió.
    let of_atom = numbered(class.iter());
    Classes { of_atom, count: blocks.len() }
}

/// Un número por cada valor distinto, en el orden en que aparecen.
fn numbered<T: Ord>(values: impl Iterator<Item = T>) -> Vec<usize> {
    let mut table: BTreeMap<T, usize> = BTreeMap::new();
    values
        .map(|value| {
            let next = table.len();
            *table.entry(value).or_insert(next)
        })
        .collect()
}

/// Clases de enlaces por **equivalencia química**: mismos extremos, misma clase de
/// unión y mismo orden, con los aromáticos sin distinguir sencillo de doble. Los seis
/// del benceno son uno.
///
/// Es una cota superior, como [`classes`]: enlaces de clases distintas no son
/// equivalentes, y los de la misma pueden serlo. Quien quiera el orden dibujado, que
/// use [`drawn_bond_classes`].
pub fn equivalent_bonds(m: &Molecule, classes: &Classes) -> Vec<usize> {
    let looks = bond_looks(m);
    group_bonds(m, classes, |bond| looks[bond])
}

/// Clases de enlaces por **cómo están guardados**: como [`equivalent_bonds`], pero con el
/// orden escrito. El benceno en Kekulé tiene dos: los sencillos y los dobles.
pub fn drawn_bond_classes(m: &Molecule, classes: &Classes) -> Vec<usize> {
    group_bonds(m, classes, |bond| (m.bond(bond).kind, m.bond(bond).order, m.bond(bond).aromatic))
}

fn group_bonds<K: Ord>(m: &Molecule, classes: &Classes, look: impl Fn(usize) -> K) -> Vec<usize> {
    let mut table: BTreeMap<(usize, usize, K), usize> = BTreeMap::new();
    (0..m.bond_count())
        .map(|bond| {
            let (a, b) = m.ends(bond);
            let (a, b) = (classes.of_atom[a], classes.of_atom[b]);
            let size = table.len();
            *table.entry((a.min(b), a.max(b), look(bond))).or_insert(size)
        })
        .collect()
}

/// Cuántos pasos de búsqueda se gastan como mucho en **toda una consulta**, sean
/// dos átomos o las órbitas de la molécula entera. Es una sola cuenta a propósito:
/// una por pareja multiplicaría el peor caso por el número de parejas, y una
/// molécula simétrica grande dejaría parado un equipo modesto. Quedarse corto no
/// inventa nada: lo que no se decidió sale como [`Same::Unknown`] y queda anotado.
const SEARCH: usize = 200_000;

/// Lo que se puede decir de dos átomos cuando se les exige ser el mismo.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Same {
    /// Hay un automorfismo del grafo etiquetado que lleva uno al otro.
    Proven,
    /// No lo hay: son distinguibles, aunque el refinamiento los junte.
    No,
    /// No se pudo decidir con el presupuesto de búsqueda.
    Unknown,
    /// La pregunta no tiene sentido: un índice que no es de esta foto, o dos
    /// secuencias que no pueden corresponderse.
    Invalid,
}

/// Órbitas de verdad: dos átomos están en la misma órbita si **hay un
/// automorfismo** del grafo etiquetado que lleva el uno al otro.
///
/// Las clases de [`classes`] son una cota superior —dos átomos de clases
/// distintas no son equivalentes, seguro—, pero no una demostración: el
/// refinamiento junta átomos que ningún automorfismo relaciona. El caso más
/// claro no necesita grafos raros: en una hoja con un ciclopropano y un
/// ciclohexano, todos los carbonos tienen grado dos, dos hidrógenos y el
/// mismo entorno por muchas vueltas que se den, así que el refinamiento los
/// mete en una sola clase. No son equivalentes, y sus espectros no se
/// parecen.
///
/// **Ojo con las parejas.** Que cada átomo de un camino comparta órbita con el que
/// le toca en otro **no** hace equivalentes a los dos caminos: cada pareja puede
/// necesitar un automorfismo distinto. Para eso está [`Symmetry::paths`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Orbits {
    /// Órbita de cada átomo, por índice de la foto.
    pub of_atom: Vec<usize>,
    pub count: usize,
    /// Pares que el refinamiento juntó y la búsqueda no pudo decidir dentro
    /// del presupuesto. Mientras esto no esté vacío, las órbitas son lo
    /// mejor que se sabe, no lo que es.
    pub undecided: Vec<(usize, usize)>,
}

impl Orbits {
    pub fn same(&self, a: usize, b: usize) -> bool {
        self.of_atom[a] == self.of_atom[b]
    }

    /// Los átomos de cada órbita, en orden.
    pub fn groups(&self) -> Vec<Vec<usize>> {
        let mut out = vec![Vec::new(); self.count];
        for (atom, orbit) in self.of_atom.iter().enumerate() {
            out[*orbit].push(atom);
        }
        out
    }

    /// Si todo lo que dice está demostrado.
    pub fn complete(&self) -> bool {
        self.undecided.is_empty()
    }
}

/// Si hay un automorfismo que lleve `a` a `b`. Un índice que no es de la foto da
/// [`Same::Invalid`].
pub fn maps_onto(m: &Molecule, a: usize, b: usize) -> Same {
    if a >= m.atom_count() || b >= m.atom_count() {
        return Same::Invalid;
    }
    Symmetry::new(m).atoms(a, b)
}

/// Las órbitas de todos los átomos.
pub fn orbits(m: &Molecule) -> Orbits {
    Symmetry::new(m).orbits()
}

/// Lo que hace falta para preguntar varias veces por la simetría de una molécula,
/// calculado una vez y con **un** presupuesto para todas las preguntas.
pub struct Symmetry<'a> {
    folded: Folded<'a>,
    looks: Vec<(Link, i32)>,
    colour: Classes,
    parts: Parts,
    left: usize,
}

/// Los fragmentos de la foto.
struct Parts {
    of_atom: Vec<usize>,
    size: Vec<usize>,
    /// Si el fragmento no tiene ciclos. Ahí el refinamiento ya es exacto: dos átomos de la
    /// misma clase ven el mismo árbol desplegado, y el despliegue de un árbol es él
    /// mismo. El de un fragmento con ciclos es infinito y nunca coincide con él.
    tree: Vec<bool>,
}

impl Parts {
    fn new(m: &Molecule) -> Parts {
        let of_atom = crate::topology::component_of(m);
        let count = of_atom.iter().max().map_or(0, |last| last + 1);
        let (mut size, mut links) = (vec![0; count], vec![0; count]);
        of_atom.iter().for_each(|part| size[*part] += 1);
        (0..m.bond_count()).for_each(|bond| links[of_atom[m.ends(bond).0]] += 1);
        let tree = (0..count).map(|part| links[part] + 1 == size[part]).collect();
        Parts { of_atom, size, tree }
    }

    /// El fragmento en el que están todos esos átomos, si es uno solo.
    fn only(&self, mut atoms: impl Iterator<Item = usize>) -> Option<usize> {
        let first = self.of_atom[atoms.next()?];
        atoms.all(|atom| self.of_atom[atom] == first).then_some(first)
    }
}

impl<'a> Symmetry<'a> {
    pub fn new(m: &'a Molecule) -> Symmetry<'a> {
        Symmetry::with_budget(m, SEARCH)
    }

    pub fn with_budget(m: &'a Molecule, steps: usize) -> Symmetry<'a> {
        let folded = Folded::new(m);
        let looks = bond_looks(&folded.m);
        let colour = refine(&folded.m, &looks);
        let parts = Parts::new(&folded.m);
        Symmetry { folded, looks, colour, parts, left: steps }
    }

    /// Si un automorfismo lleva `a` a `b`.
    pub fn atoms(&mut self, a: usize, b: usize) -> Same {
        self.pairs(&[(a, b)])
    }

    /// Lo mismo, con dos átomos de la foto plegada.
    fn folded_atoms(&mut self, a: usize, b: usize) -> Same {
        if self.colour.of_atom[a] != self.colour.of_atom[b] {
            return Same::No;
        }
        if self.parts.tree[self.parts.of_atom[a]] {
            return Same::Proven;
        }
        self.search(&[(a, b)], None)
    }

    /// Si **un mismo** automorfismo lleva cada átomo de `from` al que ocupa su
    /// posición en `to`. Con `either_way` vale también recorrido al revés, que es
    /// lo que corresponde a una cadena.
    pub fn paths(&mut self, from: &[usize], to: &[usize], either_way: bool) -> Same {
        if from.len() != to.len() {
            return Same::Invalid;
        }
        let forward: Vec<(usize, usize)> = from.iter().copied().zip(to.iter().copied()).collect();
        let first = self.pairs(&forward);
        if !either_way || matches!(first, Same::Proven | Same::Invalid) {
            return first;
        }
        let backward: Vec<(usize, usize)> = from.iter().copied().zip(to.iter().rev().copied()).collect();
        match (first, self.pairs(&backward)) {
            (_, Same::Proven) => Same::Proven,
            (Same::Unknown, _) | (_, Same::Unknown) => Same::Unknown,
            _ => Same::No,
        }
    }

    /// Si un automorfismo lleva el conjunto `from` entero sobre el conjunto `to`.
    pub fn sets(&mut self, from: &[usize], to: &[usize]) -> Same {
        let n = self.folded.m.atom_count();
        let mut marks = [vec![false; n], vec![false; n]];
        for (atoms, mark) in [from, to].into_iter().zip(&mut marks) {
            for atom in atoms {
                match self.folded.to.get(*atom) {
                    Some(at) if !self.folded.drawn[*atom] => mark[*at] = true,
                    _ => return Same::Invalid,
                }
            }
        }
        let size = |mark: &[bool]| mark.iter().filter(|yes| **yes).count();
        if size(&marks[0]) != size(&marks[1]) {
            return Same::Invalid;
        }
        self.search(&[], Some(&marks))
    }

    fn pairs(&mut self, pairs: &[(usize, usize)]) -> Same {
        let n = self.folded.to.len();
        let mut fixed = Vec::with_capacity(pairs.len());
        for (a, b) in pairs {
            if *a >= n || *b >= n {
                return Same::Invalid;
            }
            if self.folded.drawn[*a] != self.folded.drawn[*b] {
                return Same::No;
            }
            // Los hidrógenos dibujados de un átomo se intercambian entre sí, así
            // que uno solo va con otro si van sus átomos. Con varios a la vez
            // habría que mirar que no se repitan, y nadie lo pregunta.
            if self.folded.drawn[*a] && pairs.len() > 1 {
                return Same::Invalid;
            }
            fixed.push((self.folded.to[*a], self.folded.to[*b]));
        }
        if let [(a, b)] = fixed[..] {
            return self.folded_atoms(a, b);
        }
        self.search(&fixed, None)
    }

    pub fn orbits(&mut self) -> Orbits {
        let n = self.folded.m.atom_count();
        let mut of_atom = vec![usize::MAX; n];
        let mut undecided = Vec::new();
        let mut count = 0;
        // Representantes por órbita, para no comparar todos contra todos: basta
        // comparar cada átomo con el primero de cada órbita de su misma clase.
        let mut leaders: Vec<Vec<usize>> = vec![Vec::new(); self.colour.count];
        for atom in 0..n {
            let class = self.colour.of_atom[atom];
            let mut found = None;
            for &leader in &leaders[class] {
                match self.folded_atoms(leader, atom) {
                    Same::Proven => {
                        found = Some(of_atom[leader]);
                        break;
                    }
                    Same::No | Same::Invalid => {}
                    // No se pudo demostrar ni descartar: se deja en su propia
                    // órbita y se dice. Juntarlos sería afirmar lo que no se
                    // sabe; separarlos, negarlo: lo único honesto es anotarlo.
                    Same::Unknown => {
                        undecided.push((leader, atom));
                        if self.left == 0 {
                            // Con los demás saldría lo mismo: ya no queda con qué
                            // mirar, y con uno basta para decir que no se sabe.
                            break;
                        }
                    }
                }
            }
            of_atom[atom] = found.unwrap_or_else(|| {
                leaders[class].push(atom);
                count += 1;
                count - 1
            });
        }
        // Los índices de `undecided` son de la plegada: se dicen en los del que pregunta.
        let mut original = vec![0; n];
        for (atom, at) in self.folded.to.iter().enumerate() {
            if !self.folded.drawn[atom] {
                original[*at] = atom;
            }
        }
        let undecided = undecided.into_iter().map(|(a, b)| (original[a], original[b])).collect();
        let (of_atom, count) = self.folded.unfold(&of_atom, count);
        Orbits { of_atom, count, undecided }
    }

    /// Busca un automorfismo que respete las parejas fijas y, si las hay, las marcas:
    /// un átomo marcado a la izquierda va a uno marcado a la derecha.
    ///
    /// Vuelta atrás con pila propia: la profundidad es el número de átomos.
    fn search(&mut self, fixed: &[(usize, usize)], marks: Option<&[Vec<bool>; 2]>) -> Same {
        if self.left == 0 {
            return Same::Unknown;
        }
        let m: &Molecule = &self.folded.m;
        let n = m.atom_count();
        // Si todo lo que se pide sale de un fragmento y va a uno, basta con llevar ése: los
        // demás se quedan como están, y si son dos distintos se intercambian.
        let parts = &self.parts;
        let (from, to) = match marks {
            Some([left, right]) => (
                parts.only((0..n).filter(|atom| left[*atom])),
                parts.only((0..n).filter(|atom| right[*atom])),
            ),
            None => {
                (parts.only(fixed.iter().map(|pair| pair.0)), parts.only(fixed.iter().map(|pair| pair.1)))
            }
        };
        let part = from.filter(|_| to.is_some());
        if let (Some(from), Some(to)) = (from, to) {
            if self.parts.size[from] != self.parts.size[to] {
                return Same::No;
            }
        }
        let allowed = |a: usize, b: usize| {
            self.colour.of_atom[a] == self.colour.of_atom[b]
                && marks.is_none_or(|[left, right]| left[a] == right[b])
        };
        let mut mapping = vec![usize::MAX; n];
        let mut taken = vec![false; n];
        for (a, b) in fixed {
            if mapping[*a] == *b {
                continue;
            }
            if mapping[*a] != usize::MAX || taken[*b] || !allowed(*a, *b) {
                return Same::No;
            }
            if !self.fits(m, &mapping, &taken, *a, *b) {
                return Same::No;
            }
            mapping[*a] = *b;
            taken[*b] = true;
        }
        if mapping.iter().enumerate().all(|(a, b)| *b == usize::MAX || a == *b) && marks.is_none() {
            return Same::Proven; // La identidad ya vale.
        }
        // El orden de asignación: desde lo fijo hacia fuera, y lo que quede detrás.
        // Cada átomo recuerda por quién se llegó a él, porque su imagen tiene
        // que ser vecina de la de ése: eso deja muy pocos candidatos.
        let mut order: Vec<(usize, Option<usize>)> = Vec::with_capacity(n);
        let mut queued: Vec<bool> = mapping.iter().map(|image| *image != usize::MAX).collect();
        let mut front: Vec<usize> = (0..n).filter(|atom| queued[*atom]).collect();
        if let Some([left, _]) = marks {
            // Los marcados son pocos: empezar por uno de ellos poda antes.
            if let Some(first) = (0..n).find(|atom| left[*atom]) {
                queued[first] = true;
                order.push((first, None));
                front.push(first);
            }
        }
        let (mut head, mut rest) = (0, 0);
        loop {
            while head < front.len() {
                let atom = front[head];
                head += 1;
                for other in m.neighbors(atom) {
                    if !queued[other.atom] {
                        queued[other.atom] = true;
                        order.push((other.atom, Some(atom)));
                        front.push(other.atom);
                    }
                }
            }
            if part.is_some() {
                break;
            }
            // Otro componente: se sigue por el primero que quede.
            while rest < n && queued[rest] {
                rest += 1;
            }
            if rest == n {
                break;
            }
            queued[rest] = true;
            order.push((rest, None));
            front.push(rest);
        }
        let mut cursor = vec![0usize; order.len() + 1];
        let mut step = 0;
        while step < order.len() {
            let (atom, through) = order[step];
            if mapping[atom] != usize::MAX {
                // Se ha vuelto aquí: se suelta lo que había.
                taken[mapping[atom]] = false;
                mapping[atom] = usize::MAX;
            }
            let around = through.map(|from| m.neighbors(mapping[from]));
            let options = around.map_or(n, <[_]>::len);
            let mut placed = false;
            while cursor[step] < options {
                let candidate = around.map_or(cursor[step], |list| list[cursor[step]].atom);
                cursor[step] += 1;
                if taken[candidate] || !allowed(atom, candidate) {
                    continue;
                }
                if self.left == 0 {
                    return Same::Unknown;
                }
                self.left -= 1;
                if self.fits(m, &mapping, &taken, atom, candidate) {
                    mapping[atom] = candidate;
                    taken[candidate] = true;
                    placed = true;
                    break;
                }
            }
            if placed {
                step += 1;
                cursor[step] = 0;
            } else if step == 0 {
                return Same::No;
            } else {
                step -= 1;
            }
        }
        Same::Proven
    }

    /// Si poner `candidate` donde va `atom` respeta todo lo ya asignado: mismos
    /// enlaces con los mismos vecinos, de la misma clase, y ninguno de más.
    fn fits(&self, m: &Molecule, mapping: &[usize], taken: &[bool], atom: usize, candidate: usize) -> bool {
        let mut links = 0;
        for other in m.neighbors(atom) {
            let image = mapping[other.atom];
            if image == usize::MAX {
                continue;
            }
            links += 1;
            match m.bond_between(candidate, image) {
                Some(bond) if self.looks[bond] == self.looks[other.bond] => {}
                _ => return false,
            }
        }
        m.neighbors(candidate).iter().filter(|other| taken[other.atom]).count() == links
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::examples::drawn;
    use crate::examples::*;
    use crate::graph::{Atom, Bond, Molecule, Policy};

    /// La definición al pie de la letra: vueltas enteras hasta que nada se parta.
    fn by_rounds(m: &Molecule, looks: &[(Link, i32)]) -> Classes {
        let n = m.atom_count();
        let first: Vec<Look> = (0..n).map(|atom| first_colour(m, atom)).collect();
        let mut colour = numbered(first.iter());
        let mut count = colour.iter().max().map_or(0, |last| last + 1);
        loop {
            let seen: Vec<_> = (0..n)
                .map(|atom| {
                    let mut around: Vec<_> = m
                        .neighbors(atom)
                        .iter()
                        .map(|other| (looks[other.bond], colour[other.atom]))
                        .collect();
                    around.sort_unstable();
                    (colour[atom], around)
                })
                .collect();
            let next = numbered(seen.iter());
            let now = next.iter().max().map_or(0, |last| last + 1);
            if now == count {
                return Classes { of_atom: colour, count };
            }
            (colour, count) = (next, now);
        }
    }

    /// El reparto rápido es el de la definición, con el mismo número en cada clase.
    #[test]
    fn splitting_only_what_changed_gives_the_same_classes() {
        let mut dice = crate::testing::Dice::new(5);
        for round in 0..4000 {
            let n = 1 + dice.below(24);
            let kinds = 1 + dice.below(3);
            let atoms = (0..n).map(|i| Atom::new(i as i64 + 1, ["C", "N", "O"][dice.below(kinds)])).collect();
            let mut bonds = Vec::new();
            // Un bosque, y unos cuantos enlaces más: de cadenas a grafos espesos.
            for i in 1..n {
                if dice.below(8) > 0 {
                    bonds.push((if round % 3 == 0 { i - 1 } else { dice.below(i) }, i));
                }
            }
            for _ in 0..[0, 1, 3, n][dice.below(4)] {
                let (a, b) = (dice.below(n), dice.below(n));
                if a != b && !bonds.contains(&(a.min(b), a.max(b))) {
                    bonds.push((a.min(b), a.max(b)));
                }
            }
            let orders = 1 + dice.below(2);
            let bonds = bonds
                .iter()
                .enumerate()
                .map(|(i, (a, b))| {
                    Bond::new(i as i64 + 1, *a as i64 + 1, *b as i64 + 1, 1 + dice.below(orders) as i32)
                })
                .collect();
            let m = Molecule::new(atoms, bonds, Policy::Covalent);
            let looks = bond_looks(&m);
            assert_eq!(refine(&m, &looks), by_rounds(&m, &looks), "{round}: {m:?}");
        }
        assert_eq!(classes(&Molecule::new(vec![], vec![], Policy::Covalent)).count, 0);
    }

    fn how_many_classes(m: &Molecule) -> usize {
        classes(m).count
    }

    /// Los tamaños de las clases, de menor a mayor.
    fn sizes(m: &Molecule) -> Vec<usize> {
        let mut sizes: Vec<usize> = classes(m).orbits().iter().map(Vec::len).collect();
        sizes.sort_unstable();
        sizes
    }

    #[test]
    fn a_symmetric_ring_has_a_single_class() {
        assert_eq!(how_many_classes(&benzene()), 1, "los seis carbonos del benceno");
        assert_eq!(how_many_classes(&cubane()), 1, "los ocho del cubano");
        assert_eq!(how_many_classes(&ring(5)), 1);
    }

    #[test]
    fn the_classes_are_the_ones_a_chemist_counts() {
        // Naftaleno: alfa, beta y los dos de la fusión.
        assert_eq!(sizes(&naphthalene()), vec![2, 4, 4]);
        // Antraceno: alfa, beta, los dos meso y los cuatro de fusión.
        assert_eq!(sizes(&anthracene()), vec![2, 4, 4, 4]);
        // Adamantano: cuatro CH y seis CH₂.
        assert_eq!(sizes(&adamantane()), vec![4, 6]);
        // Norbornano: el puente, los dos cabeza de puente y los cuatro del
        // resto.
        assert_eq!(sizes(&norbornane()), vec![1, 2, 4]);
        // Bifenilo: dos ipso, dos para, cuatro orto y cuatro meta.
        assert_eq!(sizes(&biphenyl()), vec![2, 2, 4, 4]);
        // Fenantreno, que no es tan simétrico: siete parejas.
        assert_eq!(sizes(&phenanthrene()), vec![2; 7]);
        // Pireno y coroneno, por lo grandes.
        assert_eq!(sizes(&pyrene()), vec![2, 2, 4, 4, 4]);
        assert_eq!(sizes(&coronene()), vec![6, 6, 12]);
    }

    #[test]
    fn a_substituent_breaks_the_ring_into_ortho_meta_and_para() {
        // Tolueno, sin hidrógenos: el metilo, el ipso, dos orto, dos meta y
        // el para.
        let m = skeleton(7, &[(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 1), (1, 7)]);
        let classes = classes(&m);
        assert_eq!(classes.count, 5, "metilo, ipso, orto, meta, para");
        let ipso = m.index_of(1).expect("el ipso");
        let methyl = m.index_of(7).expect("el metilo");
        let para = m.index_of(4).expect("el para");
        assert!(!classes.same(ipso, methyl));
        assert_eq!(classes.size_of(para), 1, "sólo hay un para");
        assert_eq!(classes.size_of(m.index_of(2).expect("un orto")), 2);
        assert_eq!(classes.size_of(m.index_of(3).expect("un meta")), 2);
    }

    #[test]
    fn the_element_and_the_charge_tell_atoms_apart() {
        // Piridina: el nitrógeno, los dos alfa, los dos beta y el gamma.
        let atoms: Vec<Atom> =
            (1..=6).map(|i| Atom::new(i, if i == 1 { "N" } else { "C" }.to_owned())).collect();
        let bonds: Vec<Bond> = (0..6).map(|i| Bond::new(100 + i, i + 1, (i + 1) % 6 + 1, 1)).collect();
        let m = Molecule::new(atoms, bonds, Policy::Covalent);
        assert_eq!(sizes(&m), vec![1, 1, 2, 2]);
    }

    #[test]
    fn the_bond_orders_count_too() {
        // Ciclohexeno: el doble enlace parte el anillo en tres clases.
        let atoms: Vec<Atom> = (1..=6).map(|i| Atom::new(i, "C".to_owned())).collect();
        let bonds: Vec<Bond> =
            (0..6).map(|i| Bond::new(100 + i, i + 1, (i + 1) % 6 + 1, if i == 0 { 2 } else { 1 })).collect();
        let m = Molecule::new(atoms, bonds, Policy::Covalent);
        assert_eq!(sizes(&m), vec![2, 2, 2]);
        let classes = classes(&m);
        let kinds = equivalent_bonds(&m, &classes);
        let mut distinct = kinds.clone();
        distinct.sort_unstable();
        distinct.dedup();
        // El doble, los dos contiguos, los dos siguientes y el de enfrente:
        // cuatro clases de enlace, no tres.
        assert_eq!(distinct.len(), 4, "el doble, los contiguos, los siguientes y el de enfrente");
    }

    #[test]
    fn the_kekule_form_does_not_break_the_symmetry() {
        // Benceno escrito con dobles alternados: una sola clase, no seis.
        let benzene =
            drawn(&[("C", 1, 0); 6], &[(1, 2, 2), (2, 3, 1), (3, 4, 2), (4, 5, 1), (5, 6, 2), (6, 1, 1)]);
        assert_eq!(how_many_classes(&benzene), 1, "los seis carbonos son el mismo carbono");
        // Fenol: ipso, orto, meta, para y el oxígeno.
        let phenol = drawn(
            &[("C", 0, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("O", 1, 0)],
            &[(1, 2, 2), (2, 3, 1), (3, 4, 2), (4, 5, 1), (5, 6, 2), (6, 1, 1), (1, 7, 1)],
        );
        assert_eq!(sizes(&phenol), vec![1, 1, 1, 2, 2], "ipso, para, oxígeno, orto y meta");
    }

    #[test]
    fn two_pieces_do_not_mix() {
        let m = two_pieces();
        let classes = classes(&m);
        assert!(classes.count >= 2, "cada pieza tiene lo suyo");
        assert_eq!(classes.of_atom.len(), m.atom_count());
    }
}

#[cfg(test)]
mod exact {
    use super::*;
    use crate::examples::{self, drawn};

    /// Lo que el refinamiento dice y lo que se demuestra, lado a lado.
    fn both(m: &Molecule) -> (usize, usize, bool) {
        let refined = classes(m).count;
        let proven = orbits(m);
        (refined, proven.count, proven.complete())
    }

    /// En las moléculas de siempre, el refinamiento acierta: lo que junta se
    /// demuestra. Esto no es una formalidad —es lo que convierte «pueden ser
    /// equivalentes» en «lo son»—.
    #[test]
    fn on_ordinary_molecules_refinement_is_right_and_now_it_is_proven() {
        let cases: Vec<(&str, Molecule, usize)> = vec![
            ("metano", examples::chain(&["C"]), 1),
            ("etano", examples::chain(&["C", "C"]), 1),
            ("propano", examples::chain(&["C", "C", "C"]), 2),
            ("butano", examples::chain(&["C", "C", "C", "C"]), 2),
            (
                "neopentano",
                drawn(
                    &[("C", 0, 0), ("C", 3, 0), ("C", 3, 0), ("C", 3, 0), ("C", 3, 0)],
                    &[(1, 2, 1), (1, 3, 1), (1, 4, 1), (1, 5, 1)],
                ),
                2,
            ),
            ("ciclohexano", examples::ring(6), 1),
            ("benceno", examples::benzene(), 1),
            (
                "tolueno",
                drawn(
                    &[
                        ("C", 3, 0),
                        ("C", 0, 0),
                        ("C", 1, 0),
                        ("C", 1, 0),
                        ("C", 1, 0),
                        ("C", 1, 0),
                        ("C", 1, 0),
                    ],
                    &[(1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 5, 2), (5, 6, 1), (6, 7, 2), (7, 2, 1)],
                ),
                5,
            ),
            ("naftaleno", examples::fused(&[(0, 0), (1, 0)]), 3),
        ];
        for (name, m, expected) in cases {
            let (refined, proven, complete) = both(&m);
            assert_eq!(refined, expected, "{name}: clases por refinamiento");
            assert_eq!(proven, expected, "{name}: órbitas demostradas");
            assert!(complete, "{name}: quedó algo sin demostrar");
        }
    }

    /// Y aquí el refinamiento se equivoca, sin necesidad de grafos raros: una
    /// hoja con un ciclopropano y un ciclohexano. Todos los carbonos tienen
    /// grado dos, dos hidrógenos y el mismo entorno por muchas vueltas que se
    /// den, así que el refinamiento los mete en **una** clase. No son
    /// equivalentes —sus espectros no se parecen— y la búsqueda lo demuestra:
    /// dos órbitas.
    #[test]
    fn refinement_merges_what_no_automorphism_relates() {
        let m = drawn(
            &[
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0), // ciclopropano
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0), // ciclohexano
            ],
            &[
                (1, 2, 1),
                (2, 3, 1),
                (3, 1, 1),
                (4, 5, 1),
                (5, 6, 1),
                (6, 7, 1),
                (7, 8, 1),
                (8, 9, 1),
                (9, 4, 1),
            ],
        );
        assert_eq!(classes(&m).count, 1, "el refinamiento los junta todos");
        let proven = orbits(&m);
        assert_eq!(proven.count, 2, "y no son lo mismo: {:?}", proven.groups());
        assert!(proven.complete(), "está demostrado, no supuesto");
        assert_eq!(maps_onto(&m, 0, 1), Same::Proven, "dos carbonos del ciclopropano, sí");
        assert_eq!(maps_onto(&m, 0, 3), Same::No, "uno de cada anillo, no");
    }

    /// Un isótopo rompe la simetría, y eso tiene que notarse: el carbono
    /// marcado de un etano ya no es el otro.
    #[test]
    fn an_isotope_breaks_the_symmetry() {
        let plain = examples::chain(&["C", "C"]);
        assert_eq!(orbits(&plain).count, 1);
        let mut atoms = plain.atoms().to_vec();
        atoms[0].isotope = Some(13);
        let m = Molecule::new(atoms, plain.bonds().to_vec(), crate::graph::Policy::Covalent);
        assert_eq!(orbits(&m).count, 2, "el 13C no es el 12C");
        assert_eq!(maps_onto(&m, 0, 1), Same::No);
    }

    /// Las dos formas de Kekulé del benceno describen la misma molécula: los
    /// seis carbonos son equivalentes aunque los órdenes alternen.
    #[test]
    fn a_kekule_drawing_does_not_break_a_symmetry_the_molecule_has() {
        let m = examples::benzene();
        let proven = orbits(&m);
        assert_eq!(proven.count, 1, "los seis son el mismo carbono");
        assert!(proven.complete());
    }

    /// Estructuras muy simétricas: cubano y adamantano. Son las que ponen a
    /// prueba la búsqueda, y tienen que salir sin agotar el presupuesto.
    #[test]
    fn cages_are_decided_without_running_out_of_budget() {
        // Cubano: ocho carbonos, todos equivalentes.
        let cube = drawn(
            &[
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0),
            ],
            &[
                (1, 2, 1),
                (2, 3, 1),
                (3, 4, 1),
                (4, 1, 1),
                (5, 6, 1),
                (6, 7, 1),
                (7, 8, 1),
                (8, 5, 1),
                (1, 5, 1),
                (2, 6, 1),
                (3, 7, 1),
                (4, 8, 1),
            ],
        );
        let proven = orbits(&cube);
        assert_eq!(proven.count, 1, "los ocho carbonos del cubano son el mismo");
        assert!(proven.complete());

        // Adamantano: cuatro CH de cabeza de puente y seis CH2, cada uno
        // puente entre dos cabezas. Las seis parejas posibles, una por CH2.
        let adamantane = drawn(
            &[
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0), // cabezas de puente
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0), // puentes
            ],
            &[
                (5, 1, 1),
                (5, 2, 1),
                (6, 1, 1),
                (6, 3, 1),
                (7, 1, 1),
                (7, 4, 1),
                (8, 2, 1),
                (8, 3, 1),
                (9, 2, 1),
                (9, 4, 1),
                (10, 3, 1),
                (10, 4, 1),
            ],
        );
        let proven = orbits(&adamantane);
        assert!(proven.complete(), "el adamantano se decide");
        assert_eq!(proven.count, 2, "cuatro CH y seis CH2: {:?}", proven.groups());
    }

    /// Un macrociclo repetitivo y un espiro: lo que de verdad pone a prueba la
    /// búsqueda. Tienen que decidirse, y sin agotar el presupuesto.
    #[test]
    fn a_crown_ether_and_a_spiro_are_decided() {
        let crown = drawn(
            &[
                ("O", 0, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("O", 0, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("O", 0, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("O", 0, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("O", 0, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("O", 0, 0),
                ("C", 2, 0),
                ("C", 2, 0),
            ],
            &[
                (1, 2, 1),
                (2, 3, 1),
                (3, 4, 1),
                (4, 5, 1),
                (5, 6, 1),
                (6, 7, 1),
                (7, 8, 1),
                (8, 9, 1),
                (9, 10, 1),
                (10, 11, 1),
                (11, 12, 1),
                (12, 13, 1),
                (13, 14, 1),
                (14, 15, 1),
                (15, 16, 1),
                (16, 17, 1),
                (17, 18, 1),
                (18, 1, 1),
            ],
        );
        let proven = orbits(&crown);
        assert!(proven.complete(), "la 18-corona-6 se decide");
        assert_eq!(proven.count, 2, "un oxígeno y un CH2: {:?}", proven.groups().len());

        let spiro = drawn(
            &[
                ("C", 0, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
            ],
            &[
                (1, 2, 1),
                (2, 3, 1),
                (3, 4, 1),
                (4, 5, 1),
                (5, 1, 1),
                (1, 6, 1),
                (6, 7, 1),
                (7, 8, 1),
                (8, 9, 1),
                (9, 10, 1),
                (10, 1, 1),
            ],
        );
        let proven = orbits(&spiro);
        assert!(proven.complete(), "el espiro se decide");
        // El carbono espiránico; en el anillo de cinco, la pareja α y la
        // pareja β; en el de seis, la pareja α, la pareja β y el γ, que está
        // solo. Seis clases.
        assert_eq!(proven.count, 6, "{:?}", proven.groups());
    }

    /// SY-01, el caso `mask=207`: dos triángulos con un vértice común. Los cuatro
    /// átomos de fuera comparten órbita, y aun así ir de un triángulo al otro no
    /// es lo mismo que recorrer un lado del mismo.
    #[test]
    fn sharing_orbits_position_by_position_is_not_being_the_same_path() {
        let m = drawn(
            &[("C", 0, 0), ("C", 2, 0), ("C", 2, 0), ("C", 2, 0), ("C", 2, 0)],
            &[(1, 2, 1), (1, 3, 1), (1, 4, 1), (1, 5, 1), (2, 5, 1), (3, 4, 1)],
        );
        let found = orbits(&m);
        assert!([(1, 1), (0, 0), (2, 4)].iter().all(|(a, b)| found.same(*a, *b)));
        let mut symmetry = Symmetry::new(&m);
        assert_eq!(symmetry.paths(&[1, 0, 2], &[1, 0, 4], true), Same::No);
        assert_eq!(symmetry.paths(&[1, 0, 2], &[4, 0, 3], true), Same::Proven, "éste sí");
        assert_eq!(symmetry.paths(&[1, 0, 2], &[2, 0, 1], false), Same::Proven);
        assert_eq!(symmetry.sets(&[1, 4], &[2, 3]), Same::Proven, "un lado por el otro");
        assert_eq!(symmetry.sets(&[1, 4], &[1, 2]), Same::No);
        assert_eq!(symmetry.paths(&[1, 0], &[1], true), Same::Invalid);
        let mut short = Symmetry::with_budget(&m, 1);
        assert_eq!(short.paths(&[1, 0, 2], &[4, 0, 3], false), Same::Unknown, "sin presupuesto no se afirma");
    }

    /// Contra todas las permutaciones, en grafos al azar de hasta seis átomos: ni un
    /// automorfismo de menos ni uno de más. Y en los que son árboles, las órbitas
    /// posición a posición sí bastan, que es por lo que SY-01 no llegaba a las cadenas.
    #[test]
    fn paths_agree_with_every_permutation() {
        fn permutations(n: usize) -> Vec<Vec<usize>> {
            if n == 0 {
                return vec![vec![]];
            }
            let mut out = Vec::new();
            for small in permutations(n - 1) {
                for at in 0..n {
                    let mut one = small.clone();
                    one.insert(at, n - 1);
                    out.push(one);
                }
            }
            out
        }
        let all: Vec<Vec<Vec<usize>>> = (0..=6).map(permutations).collect();
        let mut dice = crate::testing::Dice::new(11);
        let (mut proven, mut refused, mut trees) = (0, 0, 0);
        for _ in 0..250 {
            let n = 4 + dice.below(3);
            let mut edges = Vec::new();
            for a in 1..=n {
                for b in a + 1..=n {
                    if dice.below(100) < 45 {
                        edges.push((a as i64, b as i64));
                    }
                }
            }
            let m = examples::skeleton(n, &edges);
            let real: Vec<&Vec<usize>> = all[n]
                .iter()
                .filter(|p| {
                    (0..n).all(|a| {
                        (0..n).all(|b| m.bond_between(a, b).is_some() == m.bond_between(p[a], p[b]).is_some())
                    })
                })
                .collect();
            let acyclic = crate::cycles::cyclomatic(&m) == 0;
            let found = orbits(&m);
            let mut symmetry = Symmetry::with_budget(&m, usize::MAX);
            for _ in 0..40 {
                let mut path = vec![dice.below(n)];
                let mut goal = vec![dice.below(n)];
                for list in [&mut path, &mut goal] {
                    for _ in 0..2 {
                        let near = m.neighbors(*list.last().expect("hay uno"));
                        let next: Vec<usize> =
                            near.iter().map(|o| o.atom).filter(|o| !list.contains(o)).collect();
                        if !next.is_empty() {
                            list.push(next[dice.below(next.len())]);
                        }
                    }
                }
                if path.len() != goal.len() {
                    continue;
                }
                let truth = real.iter().any(|p| path.iter().zip(&goal).all(|(a, b)| p[*a] == *b));
                let said = symmetry.paths(&path, &goal, false);
                assert_eq!(said == Same::Proven, truth, "{edges:?} {path:?} {goal:?}");
                if acyclic {
                    trees += 1;
                    assert_eq!(truth, path.iter().zip(&goal).all(|(a, b)| found.same(*a, *b)));
                }
                if truth {
                    proven += 1
                } else {
                    refused += 1
                }
            }
        }
        assert!(proven > 100 && refused > 100 && trees > 20, "{proven} {refused} {trees}");
    }

    /// SY-02: qué distingue y qué no.
    #[test]
    fn labels_and_kinds_of_bond_tell_atoms_apart_and_a_mark_does_not() {
        let pair = |a: &str, b: &str| drawn(&[(a, 0, 0), ("C", 2, 0), (b, 0, 0)], &[(1, 2, 1), (2, 3, 1)]);
        assert_eq!(maps_onto(&pair("R1", "R2"), 0, 2), Same::No);
        assert_eq!(maps_onto(&pair("R", "*"), 0, 2), Same::No);
        assert_eq!(maps_onto(&pair("R1", "R1"), 0, 2), Same::Proven, "la misma etiqueta es el mismo resto");
        use crate::graph::{Atom, Bond, Policy};
        let metal = |policy| {
            let atoms = vec![Atom::new(1, "N"), Atom::new(2, "Fe"), Atom::new(3, "N")];
            let bonds =
                vec![Bond::new(1, 1, 2, 1), Bond { kind: Link::Coordination, ..Bond::new(2, 2, 3, 1) }];
            Molecule::new(atoms, bonds, policy)
        };
        assert_eq!(maps_onto(&metal(Policy::WithCoordination), 0, 2), Same::No);
        assert_eq!(maps_onto(&metal(Policy::Everything), 0, 2), Same::No);
        // SY-03: químicamente uno, dibujados dos.
        let kekule =
            drawn(&[("C", 1, 0); 6], &[(1, 2, 2), (2, 3, 1), (3, 4, 2), (4, 5, 1), (5, 6, 2), (6, 1, 1)]);
        let marked = crate::testing::marked(&kekule);
        for m in [&kekule, &marked] {
            assert_eq!(orbits(m).count, 1);
            assert_eq!(equivalent_bonds(m, &classes(m)), [0; 6]);
        }
        assert_eq!(drawn_bond_classes(&kekule, &classes(&kekule)), [0, 1, 0, 1, 0, 1]);
    }

    /// Dibujar un hidrógeno no rompe la simetría, y un deuterio sí.
    #[test]
    fn a_drawn_hydrogen_does_not_break_the_symmetry() {
        let m = drawn(&[("C", 2, 0), ("C", 3, 0), ("H", 0, 0)], &[(1, 2, 1), (1, 3, 1)]);
        assert_eq!(maps_onto(&m, 0, 1), Same::Proven, "etano con un H dibujado");
        assert_eq!((classes(&m).count, orbits(&m).count), (2, 2), "un carbono y un hidrógeno");
        let mut atoms = m.atoms().to_vec();
        atoms[2].isotope = Some(2);
        let m = Molecule::new(atoms, m.bonds().to_vec(), m.policy());
        assert_eq!(maps_onto(&m, 0, 1), Same::No);
    }

    /// SY-04: con el presupuesto agotado hay pares sin decidir, y nunca uno afirmado
    /// en falso, se numere como se numere.
    #[test]
    fn a_short_budget_leaves_things_undecided_and_never_wrong() {
        let m = examples::cubane();
        let mut dice = crate::testing::Dice::new(3);
        for steps in [0, 5, 20, 60, 200, 2_000] {
            for _ in 0..20 {
                let other = crate::testing::shuffled(&m, &mut dice).m;
                let found = Symmetry::with_budget(&other, steps).orbits();
                assert!(found.count == 1 || !found.complete(), "{steps}: {found:?}");
                assert!(steps < 2_000 || found.complete());
            }
        }
    }

    /// SY-05: un índice que no es de la foto no es equivalente a nada, ni rompe nada.
    #[test]
    fn an_index_from_nowhere_is_said_to_be_invalid() {
        let m = examples::ring(6);
        for (a, b) in [(6, 6), (0, 6), (6, 0), (usize::MAX, 0)] {
            assert_eq!(maps_onto(&m, a, b), Same::Invalid);
        }
        assert_eq!(maps_onto(&Molecule::empty(), 0, 0), Same::Invalid);
        assert_eq!(Symmetry::new(&m).sets(&[0], &[9]), Same::Invalid);
    }

    /// La búsqueda no depende de la pila: una cadena de veinte mil átomos.
    #[test]
    fn a_very_long_chain_is_mapped_without_recursion() {
        let m = examples::chain(&vec!["C"; 20_000]);
        let looks = bond_looks(&m);
        // Un color por distancia al extremo, para no pagar el refinamiento aquí.
        let of_atom = (0..20_000usize).map(|i| i.min(19_999 - i)).collect();
        let colour = Classes { of_atom, count: 10_000 };
        let mut symmetry =
            Symmetry { folded: Folded::new(&m), looks, colour, parts: Parts::new(&m), left: SEARCH };
        assert_eq!(symmetry.search(&[(0, 19_999)], None), Same::Proven);
    }

    /// Lo que se da por demostrado sin buscar —los fragmentos sin ciclos— y lo que se busca
    /// sólo en su fragmento, contra la búsqueda entera, en grafos al azar con varios trozos.
    #[test]
    fn the_short_cuts_agree_with_the_whole_search() {
        let mut dice = crate::testing::Dice::new(17);
        let mut split = 0;
        for _ in 0..300 {
            let n = 4 + dice.below(8);
            let edges: Vec<(i64, i64)> = (1..=n as i64)
                .flat_map(|a| (a + 1..=n as i64).map(move |b| (a, b)))
                .filter(|_| dice.below(100) < 16)
                .collect();
            let m = examples::skeleton(n, &edges);
            split += usize::from(crate::topology::component_count(&m) > 1);
            let mut symmetry = Symmetry::with_budget(&m, usize::MAX);
            for a in 0..n {
                for b in 0..n {
                    let short = symmetry.atoms(a, b);
                    // Con otra pareja en cada fragmento no hay atajo posible.
                    let whole = (0..n).any(|c| {
                        let far = (0..n).find(|d| symmetry.parts.of_atom[*d] != symmetry.parts.of_atom[a]);
                        let Some(far) = far else { return symmetry.search(&[(a, b)], None) == Same::Proven };
                        symmetry.search(&[(a, b), (far, c)], None) == Same::Proven
                    });
                    assert_eq!(short == Same::Proven, whole, "{edges:?} {a} {b}");
                }
            }
        }
        assert!(split > 100);
    }
}
