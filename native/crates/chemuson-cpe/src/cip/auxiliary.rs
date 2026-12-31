//! Las reglas 3, 4 y 5: ramas iguales en la constitución y distintas en la configuración.
//!
//! # Descriptores auxiliares
//!
//! Lo que estas reglas comparan no son los descriptores de la molécula, sino los de cada
//! unidad **tal como se ve en el árbol del centro que se estudia** (P-92.4.2.2, P-92.5). Un
//! mismo átomo puede salir en dos ramas con marcas distintas.
//!
//! # Por qué no hay círculos
//!
//! Aquí sólo se llega con dos ramas X e Y iguales por las reglas 1 y 2, así que tienen los
//! mismos nodos. Sea v una unidad de X. Vista desde v, la rama que sube hacia la raíz
//! contiene Y entera y tiene más nodos que cualquiera de las que bajan, que son trozos de
//! X: la regla 1a las separa siempre. El orden de los ligandos de v depende entonces sólo
//! de marcas **más profundas** que v. Se calculan de abajo arriba, cada una una vez, y se
//! acaba. Si aun así la separación no saliera, la marca queda [`Mark::Blind`] y quien la
//! necesite se abstiene.
//!
//! # Qué se compara, y con los hermanos en qué orden
//!
//! | Regla | Se compara | Orden de los hermanos |
//! | --- | --- | --- |
//! | 3 (P-92.4) | *Z* > *E* > lo demás | reglas 1 a 4a |
//! | 4a (P-92.5.1) | quiral > pseudoasimétrica > no estereogénica | reglas 1 a 4a |
//! | 4b (P-92.5.2) | semejante a la referencia > desemejante | 1 a 4a, y semejanza |
//! | 4c (P-92.5.3) | *r* > *s* | 1 a 4c |
//! | 5 (P-92.6) | *R* > *S*, *seqCis* > *seqTrans* | 1 a 4c, y *R* > *S* |
//! | referencia (P-93.5.3.2) | lo más cercano al ligando elegido | 1 a 5, y cercanía |
//!
//! La norma no dice si al ordenar los hermanos para 4c y 5 se aplica antes la 4b **entre
//! ellos**. Es lo que se sigue de agotar cada regla antes de la siguiente, pero los autores
//! de la suite de validación de 2018 no lo hacen, y en alguna molécula cambia la letra. Se
//! prueban las dos lecturas y sólo se contesta si dan lo mismo ([`Ranking::Split`]).
//!
//! Una *Z* o una *E* cuentan en 4a como unidad no quiral, junto a las pseudoasimétricas.

use std::cmp::Ordering;

use super::{Reason, Rule, Tree, Verdict};
use crate::graph::Molecule;
use crate::stereo::{self, Hand, Layout, Ligand, Side};

/// Nodos que se pueden visitar comparando, en una evaluación —un centro, o un extremo de un
/// doble enlace— y en toda la consulta. Son topes de trabajo, no de tamaño: el árbol ya está
/// desplegado. Un anillo de cientos de centros en el que todos dependen de todos pide el cubo
/// de su tamaño.
pub(crate) const WORK: usize = 6_000_000;
pub(crate) const WORK_IN_ALL: usize = 60_000_000;

/// Reparte `budget` entre `count` evaluaciones que piden cada una lo que piden, sin pasarse
/// **nunca** del total y sin que el resultado dependa del orden en que vienen.
///
/// `run(i, tope)` intenta la evaluación `i` y dice cuánto gastó y si acabó. Con tope cero sólo
/// contesta si necesita trabajo; la que no, ni gasta ni cuenta para el reparto. A las demás se
/// les da primero una fracción pequeña de su parte, igual para todas; lo que sobra se reparte
/// entre las que no acabaron. Así una molécula fácil, por mucho que se repita al lado, no le
/// quita nada a una difícil. Dos difíciles sí compiten: el total es el que es.
pub(crate) fn fair(
    count: usize,
    budget: usize,
    most: usize,
    mut run: impl FnMut(usize, usize) -> (usize, bool),
) {
    let mut pending: Vec<usize> = (0..count).filter(|index| !run(*index, 0).1).collect();
    let mut left = budget;
    let mut level = (budget / pending.len().max(1) / 64).clamp(1, most);
    loop {
        // Todas con el mismo tope y antes de mirar cuánto sobra.
        if pending.is_empty() || level.saturating_mul(pending.len()) > left {
            return;
        }
        pending.retain(|index| {
            let (spent, done) = run(*index, level);
            left -= spent.min(level);
            !done
        });
        let next = (left / pending.len().max(1)).min(most);
        // Repetir para ganar menos del doble no compensa: se gastaría lo que queda en lo mismo.
        if next < level.saturating_mul(2) {
            return;
        }
        level = next;
    }
}

/// La rama que sube desde un nodo, en vez de la que baja.
const UP: u32 = 1 << 31;

/// Lo que una unidad es, vista en el árbol.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mark {
    /// No es estereogénica.
    Flat,
    /// Un doble enlace cuyo descriptor no cambia al reflejar. `None`: sin declarar.
    Plain(Option<Side>),
    /// Una unidad cuyo descriptor cambia al reflejar. *seqCis* cuenta como *R* y
    /// *seqTrans* como *S*, que es lo que dice P-92.1.3.4.
    Chiral(Option<Hand>),
    /// Un centro cuyo descriptor no cambia al reflejar: *r* es `R`, *s* es `S`.
    Pseudo(Option<Hand>),
    /// No se sabe qué es.
    Blind,
}

/// En qué queda una comparación.
#[derive(Clone, Copy, Debug)]
enum Said {
    Decided(Ordering, Reason),
    Equal,
    /// Haría falta la marca de este nodo, y no está declarada o no se sabe.
    Open(u32),
    /// Las dos lecturas de la norma dan órdenes distintos.
    Split,
    /// Se acabó el trabajo permitido.
    Out,
}

/// Qué se mira de cada nodo.
#[derive(Clone, Copy)]
enum Look {
    Sides,
    Classes,
    /// Semejante a la referencia de su rama.
    Like(Hand, Hand),
    Pseudo,
    /// Ser el átomo de referencia, o un duplicado suyo.
    Is(u32),
}

/// En qué orden van los hijos de cada nodo.
const PLAIN: usize = 0;
const LIKE: usize = 1; // y 2: semejanza a R, a S
const LATE: usize = 3;
const LAST: usize = 4; // y 5: R primero, S primero
const NEAR: usize = 6;
/// Lo que se suma a `LATE` y `LAST` para los mismos órdenes sin la 4b entre hermanos.
const PLAINLY: usize = 4;
const ORDERS: usize = 10;

fn nth(hand: Hand) -> usize {
    usize::from(matches!(hand, Hand::S | Hand::LittleS))
}

/// Una marca de la traza.
#[derive(Clone, Debug, PartialEq)]
pub struct Seen {
    /// El átomo de la unidad, o el extremo del doble enlace más cercano al centro.
    pub atom: usize,
    /// Por qué átomos se llega a ella desde el centro, sin contarlo.
    pub path: Vec<usize>,
    pub mark: Mark,
    /// Si es la punta de un eje: ahí *M* cuenta como *R* y *P* como *S*.
    pub axis: bool,
}

/// Lo que sale de ordenar los ligandos con todas las reglas.
#[derive(Clone, Debug, PartialEq)]
pub enum Ranking {
    /// Todos distintos.
    Distinct {
        /// De mayor a menor.
        order: Vec<u32>,
        reasons: Vec<Reason>,
        /// Si al reflejar la molécula el orden cambia en una permutación impar.
        swaps: bool,
    },
    /// Hay iguales por todas las reglas: demostrado, no es una unidad estereogénica.
    Tied { order: Vec<u32>, reasons: Vec<Reason> },
    /// Depende de algo que no se sabe: el átomo, y si es que no está declarado.
    Open { order: Vec<u32>, reasons: Vec<Reason>, atom: Option<usize>, undeclared: bool },
    /// Iguales por todas las reglas, y elegir uno de referencia sólo los separa contando cuál
    /// de dos ramas especulares es la diestra. P-93.5.3.2 no llega ahí: un cubano.
    Beyond { order: Vec<u32>, reasons: Vec<Reason> },
    /// La norma admite dos lecturas y aquí dan órdenes distintos.
    Split { order: Vec<u32>, reasons: Vec<Reason> },
    /// Se acabó el trabajo permitido.
    Out,
}

/// Lo que sale de elegir un ligando de referencia.
enum Referred {
    /// La elección decide la respuesta, o no separa a los iguales: son iguales.
    Same,
    Order {
        order: Vec<u32>,
        swaps: bool,
        chosen: u32,
    },
    Out,
}

pub(super) struct Ranker<'a> {
    m: &'a Molecule,
    layout: &'a Layout,
    tree: &'a Tree,
    /// Las cadenas de dobles enlaces, por sus dos puntas.
    chains: std::collections::HashMap<usize, &'a stereo::Chain>,
    marks: Vec<Mark>,
    /// Si en la rama de un nodo, él incluido, hay alguna marca.
    loud: Vec<bool>,
    orders: [Vec<u32>; ORDERS],
    /// Los ligandos de cada nodo visto desde uno de sus hijos.
    above: std::collections::HashMap<u32, Vec<u32>>,
    work: usize,
    allowed: usize,
}

impl<'a> Ranker<'a> {
    /// `tree` tiene que estar entero, y sus hijos ordenados por las reglas 1 y 2.
    pub(super) fn new(m: &'a Molecule, layout: &'a Layout, tree: &'a Tree, work: usize) -> Ranker<'a> {
        let count = tree.nodes.len();
        Ranker {
            m,
            layout,
            tree,
            chains: layout
                .chains
                .iter()
                .flat_map(|chain| [chain.atoms.first(), chain.atoms.last()].map(|end| (end, chain)))
                .filter_map(|(end, chain)| Some((*end?, chain)))
                .collect(),
            marks: vec![Mark::Flat; count],
            loud: vec![false; count],
            orders: std::array::from_fn(|_| tree.sorted.clone()),
            above: Default::default(),
            work,
            allowed: work,
        }
    }

    pub(super) fn work_done(&self) -> usize {
        self.allowed - self.work
    }

    /// Ordena las ramas `roots`, que ya vienen ordenadas por las reglas 1 y 2.
    pub(super) fn rank(&mut self, roots: &[u32]) -> Ranking {
        // Sólo importan las marcas de las ramas que empatan con otra.
        let mut live = vec![false; self.tree.nodes.len()];
        for pair in roots.windows(2) {
            if self.constitution(pair[0], pair[1]).is_eq() {
                live[pair[0] as usize] = true;
                live[pair[1] as usize] = true;
            }
        }
        for index in 1..live.len() {
            let parent = self.tree.nodes[index].parent as usize;
            live[index] = live[index] || (parent != 0 && live[parent]);
        }
        // Los hijos van detrás de los padres en la lista, y las esferas en orden: de atrás
        // adelante, todo lo que una marca necesita ya está.
        for index in (1..live.len() as u32).rev() {
            if !live[index as usize] {
                continue;
            }
            self.loud[index as usize] = self.tree.kids(index).iter().any(|kid| self.loud[*kid as usize]);
            if self.loud[index as usize] {
                self.settle(index);
            }
            let mark = self.look(index);
            self.marks[index as usize] = mark;
            self.loud[index as usize] |= mark != Mark::Flat;
            if self.work == 0 {
                return Ranking::Out;
            }
        }
        self.finish(roots)
    }

    /// Todas las marcas que no son `Flat`, para la traza, de fuera adentro.
    pub(super) fn seen(&self, limit: usize) -> (Vec<Seen>, usize) {
        let marked = || (0..self.marks.len()).filter(|index| self.marks[*index] != Mark::Flat);
        let told = marked()
            .take(limit)
            .map(|index| {
                let mut path = Vec::new();
                let mut at = index;
                while at != 0 {
                    path.push(self.tree.nodes[at].is as usize);
                    at = self.tree.nodes[at].parent as usize;
                }
                path.reverse();
                let atom = self.tree.nodes[index].is as usize;
                let axis = self.chains.get(&atom).is_some_and(|chain| chain.twisted());
                Seen { atom, path, mark: self.marks[index], axis }
            })
            .collect();
        (told, marked().count())
    }

    fn finish(&mut self, roots: &[u32]) -> Ranking {
        let right = self.arrange(roots, Hand::R);
        let left = self.arrange(roots, Hand::S);
        let mut said = Vec::new();
        for (order, hand) in [(&right, Hand::R), (&left, Hand::S)] {
            for pair in order.windows(2) {
                said.push(self.compare(pair[0], pair[1], hand));
            }
        }
        let reasons: Vec<Reason> = right.windows(2).map(|pair| self.reason(pair[0], pair[1], None)).collect();
        if self.work == 0 {
            return Ranking::Out;
        }
        if let Some(node) = said.iter().find_map(|said| match said {
            Said::Open(node) => Some(*node),
            _ => None,
        }) {
            let blind = self.marks[node as usize] == Mark::Blind;
            let atom = Some(self.tree.nodes[node as usize].is as usize);
            return Ranking::Open { order: right, reasons, atom, undeclared: !blind };
        }
        if said.iter().any(|said| matches!(said, Said::Split)) {
            return Ranking::Split { order: right, reasons };
        }
        if reasons.iter().all(|reason| reason.rule.is_some()) {
            return Ranking::Distinct { swaps: odd(&right, &left), order: right, reasons };
        }
        match self.refer(&right) {
            Referred::Same => Ranking::Tied { order: right, reasons },
            Referred::Order { swaps: true, .. } => Ranking::Beyond { order: right, reasons },
            Referred::Order { order, chosen, .. } => {
                let reasons = order.windows(2).map(|p| self.reason(p[0], p[1], Some(chosen))).collect();
                Ranking::Distinct { order, reasons, swaps: false }
            }
            Referred::Out => Ranking::Out,
        }
    }

    /// P-93.5.3.2: ligandos iguales por todas las reglas. Se elige uno del primer grupo de
    /// iguales y se mira quién le queda más cerca. La elección es arbitraria, así que sólo
    /// vale si con cualquiera de ellos sale el mismo sentido.
    fn refer(&mut self, right: &[u32]) -> Referred {
        let mut tied = Vec::new();
        for pair in right.windows(2) {
            tied.push(self.place(pair[0], pair[1], 3, Hand::R).is_eq());
        }
        let Some(first) = tied.iter().position(|tie| *tie) else { return Referred::Same };
        let last = first + tied[first..].iter().take_while(|tie| **tie).count();
        let mut below = right.to_vec();
        let mut at = 0;
        while let Some(node) = below.get(at).copied() {
            below.extend_from_slice(self.tree.kids(node));
            at += 1;
        }
        let mut answer: Option<(Vec<u32>, bool, u32)> = None;
        for node in &right[first..=last] {
            let chosen = self.tree.nodes[*node as usize].is;
            let mut found = Vec::new();
            for hand in [Hand::R, Hand::S] {
                self.approach(&below, chosen, hand);
                let mut order = right.to_vec();
                sort(&mut order, |a, b| self.near(a, b, chosen, hand));
                let same = order.windows(2).any(|pair| self.near(pair[0], pair[1], chosen, hand).is_eq());
                if self.work == 0 {
                    return Referred::Out;
                }
                if same {
                    return Referred::Same;
                }
                found.push(order);
            }
            let swaps = odd(&found[0], &found[1]);
            match &answer {
                None => answer = Some((found.swap_remove(0), swaps, chosen)),
                Some((order, before, _)) if odd(order, &found[0]) || *before != swaps => {
                    return Referred::Same
                }
                Some(_) => {}
            }
        }
        // La traza cuenta la primera elección: hay que dejar el árbol como ella lo dejó.
        match answer {
            Some((order, swaps, chosen)) => {
                self.approach(&below, chosen, Hand::R);
                Referred::Order { order, swaps, chosen }
            }
            None => Referred::Same,
        }
    }

    // ── Marcas ─────────────────────────────────────────────────────────

    /// La marca de un nodo, con todo lo que tiene debajo ya marcado.
    fn look(&mut self, index: u32) -> Mark {
        let Some(atom) = self.tree.nodes[index as usize].atom.map(|atom| atom as usize) else {
            return Mark::Flat;
        };
        if let Some(ligands) = stereo::ligands(self.m, atom) {
            return self.look_at_centre(index, atom, &ligands);
        }
        if let Some(chain) = self.chains.get(&atom) {
            return self.look_along(index, chain);
        }
        let kids: Vec<u32> = self.tree.kids(index).to_vec();
        for kid in kids {
            let other = &self.tree.nodes[kid as usize];
            let Some(far) = other.atom.map(|atom| atom as usize) else { continue };
            let Some(bond) = self.m.bond_between(atom, far) else { continue };
            if self.m.order(bond) == 2 {
                return self.look_at_bond(index, kid, bond);
            }
        }
        Mark::Flat
    }

    fn look_at_centre(&mut self, index: u32, atom: usize, ligands: &[Ligand; 4]) -> Mark {
        let below = self.ligands_below(index);
        let places = 3 - usize::from(ligands.contains(&Ligand::LonePair));
        if below.len() != places {
            return Mark::Blind;
        }
        let (right, left) = match self.both_ways(&below) {
            Ok(Some(orders)) => orders,
            // Tres brazos iguales atados en anillos: el orden cíclico puede distinguirlos.
            Ok(None) if below.len() == 3 && self.bound(atom, &below) => match self.refer(&below) {
                Referred::Same => return Mark::Flat,
                Referred::Order { order, swaps: false, .. } => (order.clone(), order),
                Referred::Order { .. } | Referred::Out => return Mark::Blind,
            },
            Ok(None) => return Mark::Flat,
            Err(()) => return Mark::Blind,
        };
        let (Some(right), Some(left)) = (self.with_above(index, &right), self.with_above(index, &left))
        else {
            return Mark::Blind;
        };
        let hand = self.layout.centres[atom].as_ref().ok().and_then(|centre| {
            let order: Vec<Ligand> = right.iter().map(|node| self.ligand(index, *node)).collect();
            centre.hand(&order)
        });
        if odd(&right, &left) {
            Mark::Pseudo(hand)
        } else {
            Mark::Chiral(hand)
        }
    }

    /// Si los tres cuelgan de enlaces de anillo y ninguno se distingue de los otros.
    fn bound(&mut self, atom: usize, below: &[u32]) -> bool {
        let rings = &self.m.rings().bond_in_ring;
        let held = below.iter().all(|node| {
            let other = self.tree.nodes[*node as usize].is;
            other != super::NOBODY
                && self.m.bond_between(atom, other as usize).is_some_and(|bond| rings[bond])
        });
        held && self.place(below[0], below[1], 3, Hand::R).is_eq()
            && self.place(below[1], below[2], 3, Hand::R).is_eq()
    }

    fn look_at_bond(&mut self, near: u32, far: u32, bond: usize) -> Mark {
        let ends = self.m.ends(bond);
        let atom = self.tree.nodes[near as usize].is as usize;
        let other = self.tree.nodes[far as usize].is as usize;
        if stereo::cannot_turn(self.m, bond).is_some() {
            return Mark::Flat;
        }
        if stereo::end_ligands(self.m, atom, other).is_none()
            || stereo::end_ligands(self.m, other, atom).is_none()
        {
            return Mark::Flat;
        }
        let drawn = self.layout.bonds[bond].ok();
        self.look_across(near, far, far, drawn, ends.0 == atom, false)
    }

    /// Una punta de una cadena de dobles enlaces: hay que bajar hasta la otra.
    fn look_along(&mut self, near: u32, chain: &stereo::Chain) -> Mark {
        let atom = self.tree.nodes[near as usize].is as usize;
        let forward = chain.atoms.first() == Some(&atom);
        let mut far = near;
        let mut path: Vec<usize> = chain.atoms.clone();
        if !forward {
            path.reverse();
        }
        for next in &path[1..] {
            let below = self.ligands_below(far);
            // Si la cadena no está debajo, es que por ella se vino: la mira su otra punta.
            let Some(kid) = below.into_iter().find(|kid| self.tree.nodes[*kid as usize].is == *next as u32)
            else {
                return Mark::Flat;
            };
            far = kid;
        }
        let first = self
            .ligands_below(near)
            .into_iter()
            .find(|kid| self.tree.nodes[*kid as usize].is == path[1] as u32);
        let Some(first) = first else { return Mark::Flat };
        self.look_across(near, first, far, chain.seen.ok(), forward, chain.twisted())
    }

    /// Dos extremos enfrentados: `near`, del que cuelga `step` hacia `far`. `forward` es si
    /// `drawn` empieza por `near`; `twisted`, si están girados y lo que hay es un eje.
    fn look_across(
        &mut self,
        near: u32,
        step: u32,
        far: u32,
        drawn: Option<stereo::Planar>,
        forward: bool,
        twisted: bool,
    ) -> Mark {
        let above = near | UP;
        let beside: Vec<u32> = self.ligands_below(near).into_iter().filter(|kid| *kid != step).collect();
        let top = match beside[..] {
            [] => above,
            [one] => match self.rise(above, one) {
                Some(Ordering::Greater) => above,
                Some(Ordering::Less) => one,
                _ => return Mark::Blind,
            },
            _ => return Mark::Blind,
        };
        let beyond = self.ligands_below(far);
        let (right, left) = match self.both_ways(&beyond) {
            Ok(Some(orders)) => orders,
            Ok(None) => return Mark::Flat,
            Err(()) => return Mark::Blind,
        };
        let Some(first) = right.first() else { return Mark::Flat };
        let side = drawn.map(|drawn| {
            let mut winners = [self.ligand(near, top), self.ligand(far, *first)];
            if !forward {
                winners.swap(0, 1);
            }
            drawn.side(winners)
        });
        if twisted {
            // P-92.1.3.4: *M* es semejante a *R*, y *P* a *S*. Girar como el reloj es *P*.
            let hand = side.map(|side| if side == Side::Z { Hand::S } else { Hand::R });
            return if odd(&right, &left) { Mark::Pseudo(hand) } else { Mark::Chiral(hand) };
        }
        if odd(&right, &left) {
            Mark::Chiral(side.map(|side| if side == Side::Z { Hand::R } else { Hand::S }))
        } else {
            Mark::Plain(side)
        }
    }

    /// Los ligandos de verdad que cuelgan de un nodo: sus vecinos, también aquel en el que
    /// se cierra un anillo, y sus hidrógenos. No los duplicados de los enlaces múltiples.
    fn ligands_below(&self, index: u32) -> Vec<u32> {
        let real = |kid: &u32| {
            let node = &self.tree.nodes[*kid as usize];
            node.duplicates_at.is_none() || node.closes
        };
        self.tree.kids(index).iter().copied().filter(real).collect()
    }

    /// Qué ligando de `index` es `node`.
    fn ligand(&self, index: u32, node: u32) -> Ligand {
        if node & UP != 0 {
            return Ligand::Atom(
                self.tree.nodes[self.tree.nodes[index as usize].parent as usize].is as usize,
            );
        }
        match self.tree.nodes[node as usize].is {
            super::NOBODY => Ligand::Hydrogen,
            atom => Ligand::Atom(atom as usize),
        }
    }

    /// El orden de los hermanos, y el que tendrían en la imagen especular. `None` si hay
    /// dos iguales; error si no se sabe.
    #[allow(clippy::type_complexity)]
    fn both_ways(&mut self, nodes: &[u32]) -> Result<Option<(Vec<u32>, Vec<u32>)>, ()> {
        let mut out = Vec::new();
        for hand in [Hand::R, Hand::S] {
            let order = self.arrange(nodes, hand);
            let mut tied = false;
            for pair in order.windows(2) {
                match self.compare(pair[0], pair[1], hand) {
                    Said::Decided(..) => {}
                    Said::Equal => tied = true,
                    Said::Open(_) | Said::Split | Said::Out => return Err(()),
                }
            }
            if tied {
                return Ok(None);
            }
            out.push(order);
        }
        let left = out.pop().ok_or(())?;
        Ok(Some((out.pop().ok_or(())?, left)))
    }

    /// Mete en su sitio la rama que sube.
    fn with_above(&mut self, index: u32, below: &[u32]) -> Option<Vec<u32>> {
        let above = index | UP;
        let mut order = Vec::with_capacity(below.len() + 1);
        let mut placed = false;
        for node in below {
            if !placed {
                match self.rise(above, *node)? {
                    Ordering::Greater => {
                        order.push(above);
                        placed = true;
                    }
                    Ordering::Less => {}
                    Ordering::Equal => return None,
                }
            }
            order.push(*node);
        }
        if !placed {
            order.push(above);
        }
        Some(order)
    }

    // ── La rama que sube ───────────────────────────────────────────────

    /// El átomo de un nodo, o el de la rama que sube desde él: el de su padre.
    fn whose(&self, view: u32) -> u32 {
        if view & UP != 0 {
            self.tree.nodes[(view & !UP) as usize].parent
        } else {
            view
        }
    }

    /// Lo que cuelga de una vista, ordenado por la regla 1a.
    fn around(&mut self, view: u32) -> Vec<u32> {
        if view & UP == 0 {
            return self.tree.kids(view).to_vec();
        }
        // De la raíz hacia abajo, sin recursión: cada escalón usa el anterior.
        let mut steps = vec![view & !UP];
        while let Some(from) = steps.last().copied() {
            let parent = self.tree.nodes[from as usize].parent;
            if self.above.contains_key(&from) || parent == 0 {
                break;
            }
            steps.push(parent);
        }
        while let Some(from) = steps.pop() {
            if self.above.contains_key(&from) {
                continue;
            }
            let parent = self.tree.nodes[from as usize].parent;
            let mut list: Vec<u32> =
                self.tree.kids(parent).iter().copied().filter(|kid| *kid != from).collect();
            if parent != 0 {
                let above = parent | UP;
                let at = list
                    .iter()
                    .position(|kid| self.rise(above, *kid) == Some(Ordering::Greater))
                    .unwrap_or(list.len());
                list.insert(at, above);
            }
            self.above.insert(from, list);
        }
        self.above.get(&(view & !UP)).cloned().unwrap_or_default()
    }

    /// Compara por la regla 1a dos vistas cualesquiera. `None` si no se sabe.
    fn rise(&mut self, a: u32, b: u32) -> Option<Ordering> {
        let mut level = vec![(Some(a), Some(b))];
        while !level.is_empty() {
            for (one, two) in &level {
                let z = |view: &Option<u32>| match view {
                    None => Some(0),
                    Some(view) => {
                        let node = &self.tree.nodes[self.whose(*view) as usize];
                        (!node.unknown).then_some(node.z)
                    }
                };
                match z(one)?.cmp(&z(two)?) {
                    Ordering::Equal => {}
                    order => return Some(order),
                }
            }
            self.work = self.work.saturating_sub(level.len());
            if self.work == 0 {
                return None;
            }
            let mut next = Vec::new();
            for (one, two) in level {
                let here = one.map(|view| self.around(view)).unwrap_or_default();
                let there = two.map(|view| self.around(view)).unwrap_or_default();
                next.extend(
                    (0..here.len().max(there.len())).map(|i| (here.get(i).copied(), there.get(i).copied())),
                );
            }
            level = next;
        }
        Some(Ordering::Equal)
    }

    // ── Comparar hermanos ──────────────────────────────────────────────

    fn constitution(&self, a: u32, b: u32) -> Ordering {
        for rule in Rule::CONSTITUTION {
            if let Verdict::Decided(order, _) = self.tree.walk(a, b, rule, true) {
                return order;
            }
        }
        Ordering::Equal
    }

    /// Los hijos de un nodo, en los órdenes que piden las reglas.
    fn settle(&mut self, index: u32) {
        let node = &self.tree.nodes[index as usize];
        let (first, len) = (node.first as usize, node.len as usize);
        let kids = self.tree.kids(index).to_vec();
        for (slot, stage, hand) in [
            (PLAIN, 0, Hand::R),
            (LIKE, 1, Hand::R),
            (LIKE + 1, 1, Hand::S),
            (LATE, 2, Hand::R),
            (LAST, 3, Hand::R),
            (LAST + 1, 3, Hand::S),
            (LATE + PLAINLY, 4, Hand::R),
            (LAST + PLAINLY, 5, Hand::R),
            (LAST + PLAINLY + 1, 5, Hand::S),
        ] {
            let mut order = kids.clone();
            sort(&mut order, |a, b| self.place(a, b, stage, hand));
            self.orders[slot][first..first + len].copy_from_slice(&order);
        }
    }

    /// Dónde va un hermano respecto de otro en cada uno de los órdenes. Lo que no se sabe
    /// se deja como empate: quien compara de verdad tropieza con ello en la misma esfera.
    fn place(&mut self, a: u32, b: u32, stage: usize, hand: Hand) -> Ordering {
        let constitution = self.constitution(a, b);
        if constitution.is_ne() || !(self.loud[a as usize] || self.loud[b as usize]) {
            return constitution;
        }
        for look in [Look::Sides, Look::Classes] {
            if let Said::Decided(order, _) = self.walk(a, b, look, PLAIN, PLAIN) {
                return order;
            }
        }
        let rest = match stage {
            0 => Said::Equal,
            1 => self.walk(a, b, Look::Like(hand, hand), LIKE + nth(hand), LIKE + nth(hand)),
            _ => {
                let plainly = stage > 3;
                let shift = if plainly { PLAINLY } else { 0 };
                let paired = if plainly { Said::Equal } else { self.pairs(a, b) };
                match paired {
                    Said::Decided(..) => paired,
                    _ => match self.walk(a, b, Look::Pseudo, LATE + shift, LATE + shift) {
                        Said::Decided(order, reason) => Said::Decided(order, reason),
                        _ if stage % 2 == 1 => {
                            let slot = LAST + nth(hand) + shift;
                            self.walk(a, b, Look::Like(hand, hand), slot, slot)
                        }
                        other => other,
                    },
                }
            }
        };
        if let Said::Decided(order, _) = rest {
            order
        } else {
            Ordering::Equal
        }
    }

    fn arrange(&mut self, nodes: &[u32], hand: Hand) -> Vec<u32> {
        let mut order = nodes.to_vec();
        sort(&mut order, |a, b| self.place(a, b, 3, hand));
        order
    }

    /// Compara dos hermanos por todas las reglas, en su orden. `hand` es quién va delante
    /// en la regla 5: `R` en la molécula, `S` en su imagen especular.
    fn compare(&mut self, a: u32, b: u32, hand: Hand) -> Said {
        for rule in Rule::CONSTITUTION {
            match self.tree.walk(a, b, rule, false) {
                Verdict::Decided(order, reason) => return Said::Decided(order, reason),
                Verdict::Equal => {}
                Verdict::Cut(_) | Verdict::Unknown(_) => return Said::Out,
            }
        }
        if !(self.loud[a as usize] || self.loud[b as usize]) {
            return Said::Equal;
        }
        for step in 0..3 {
            let said = match step {
                0 => self.walk(a, b, Look::Sides, PLAIN, PLAIN),
                1 => self.walk(a, b, Look::Classes, PLAIN, PLAIN),
                _ => self.pairs(a, b),
            };
            if !matches!(said, Said::Equal) {
                return said;
            }
        }
        let one = self.end(a, b, hand, 0);
        let two = self.end(a, b, hand, PLAINLY);
        match (one, two) {
            (Said::Decided(x, _), Said::Decided(y, _)) if x == y => one,
            (Said::Equal, Said::Equal) => Said::Equal,
            (Said::Out, _) | (_, Said::Out) => Said::Out,
            (Said::Open(_), _) => one,
            (_, Said::Open(_)) => two,
            _ => Said::Split,
        }
    }

    /// Las reglas 4c y 5, con una de las dos lecturas del orden entre hermanos.
    fn end(&mut self, a: u32, b: u32, hand: Hand, shift: usize) -> Said {
        let said = self.walk(a, b, Look::Pseudo, LATE + shift, LATE + shift);
        if !matches!(said, Said::Equal) {
            return said;
        }
        let slot = LAST + nth(hand) + shift;
        match self.walk(a, b, Look::Like(hand, hand), slot, slot) {
            Said::Decided(order, reason) => {
                Said::Decided(order, Reason { rule: Some(Rule::Enantiomorphs), ..reason })
            }
            other => other,
        }
    }

    /// Por qué va una rama delante de otra. Repite la comparación que decidió.
    fn reason(&mut self, a: u32, b: u32, chosen: Option<u32>) -> Reason {
        match self.compare(a, b, Hand::R) {
            Said::Decided(_, reason) => reason,
            Said::Open(_) | Said::Split => Reason { pending: true, ..Reason::tied() },
            Said::Out => Reason { limit: true, ..Reason::tied() },
            Said::Equal => match chosen {
                Some(atom) => match self.walk(a, b, Look::Is(atom), NEAR, NEAR) {
                    Said::Decided(_, reason) => reason,
                    _ => Reason::tied(),
                },
                None => Reason::tied(),
            },
        }
    }

    /// Ordena lo que cuelga de unas ramas por cercanía a un átomo, a igualdad de lo demás.
    /// `below` son sus nodos, los padres antes que los hijos.
    fn approach(&mut self, below: &[u32], atom: u32, hand: Hand) {
        for index in below.iter().rev() {
            let node = &self.tree.nodes[*index as usize];
            let (first, len) = (node.first as usize, node.len as usize);
            let mut kids = self.orders[LAST + nth(hand)][first..first + len].to_vec();
            sort(&mut kids, |a, b| self.near(a, b, atom, hand));
            self.orders[NEAR][first..first + len].copy_from_slice(&kids);
        }
    }

    fn near(&mut self, a: u32, b: u32, atom: u32, hand: Hand) -> Ordering {
        match self.place(a, b, 3, hand) {
            Ordering::Equal => match self.walk(a, b, Look::Is(atom), NEAR, NEAR) {
                Said::Decided(order, _) => order,
                _ => Ordering::Equal,
            },
            order => order,
        }
    }

    /// Recorre dos ramas esfera a esfera mirando una sola cosa.
    fn walk(&mut self, a: u32, b: u32, look: Look, here: usize, there: usize) -> Said {
        let mut level = vec![(a, b)];
        let mut sphere = 0;
        let quiet = !matches!(look, Look::Is(_));
        while !level.is_empty() {
            self.work = self.work.saturating_sub(level.len());
            if self.work == 0 {
                return Said::Out;
            }
            // Primero, si en toda la esfera se sabe lo que hay que saber: el orden entre
            // hermanos con una marca sin declarar no es de fiar.
            for (one, two) in &level {
                for (node, second) in [(*one, false), (*two, true)] {
                    if self.value(node, look, second).is_none() {
                        return Said::Open(node);
                    }
                }
            }
            for (one, two) in &level {
                let found = (self.value(*one, look, false), self.value(*two, look, true));
                if let (Some(x), Some(y)) = found {
                    if x != y {
                        let rule = match look {
                            Look::Sides => Rule::DoubleBonds,
                            Look::Classes => Rule::Classes,
                            Look::Like(..) => Rule::Pairs,
                            Look::Pseudo => Rule::Pseudoasymmetric,
                            Look::Is(_) => Rule::Reference,
                        };
                        let atoms = (self.name(*one), self.name(*two));
                        let copy = |node: u32| self.tree.nodes[node as usize].duplicates_at.is_some();
                        let copies = (copy(*one), copy(*two));
                        let reason = Reason {
                            rule: Some(rule),
                            sphere,
                            found: (x, y),
                            atoms,
                            copies,
                            ..Reason::tied()
                        };
                        return Said::Decided(x.cmp(&y), reason);
                    }
                }
            }
            let mut next = Vec::new();
            for (one, two) in &level {
                if quiet && !(self.loud[*one as usize] || self.loud[*two as usize]) {
                    continue;
                }
                let (left, right) = (self.kids(*one, here), self.kids(*two, there));
                next.extend(left.iter().copied().zip(right.iter().copied()));
            }
            level = next;
            sphere += 1;
        }
        Said::Equal
    }

    fn name(&self, node: u32) -> Option<u32> {
        Some(self.tree.nodes[node as usize].is).filter(|atom| *atom != super::NOBODY)
    }

    fn kids(&self, node: u32, order: usize) -> &[u32] {
        let node = &self.tree.nodes[node as usize];
        &self.orders[order][node.first as usize..(node.first + node.len) as usize]
    }

    /// Lo que vale un nodo para lo que se mira: más es delante. `None` si no se sabe.
    fn value(&self, node: u32, look: Look, second: bool) -> Option<i64> {
        let mark = self.marks[node as usize];
        let like = |hand: Hand, to: Hand| i64::from(nth(hand) == nth(to));
        match (look, mark) {
            (Look::Is(atom), _) => Some(i64::from(self.tree.nodes[node as usize].is == atom)),
            (_, Mark::Blind) => None,
            (Look::Sides, Mark::Plain(side)) => side.map(|side| if side == Side::Z { 2 } else { 1 }),
            (Look::Sides, _) => Some(0),
            (Look::Classes, Mark::Chiral(_)) => Some(2),
            (Look::Classes, Mark::Pseudo(_) | Mark::Plain(_)) => Some(1),
            (Look::Classes, Mark::Flat) => Some(0),
            (Look::Like(first, last), Mark::Chiral(hand)) => {
                hand.map(|hand| like(hand, if second { last } else { first }))
            }
            (Look::Pseudo, Mark::Pseudo(hand)) => hand.map(|hand| 1 + like(hand, Hand::R)),
            (Look::Like(..) | Look::Pseudo, _) => Some(0),
        }
    }

    // ── Regla 4b ───────────────────────────────────────────────────────

    /// P-92.5.2.1. Cada rama elige su referencia, y gana la que antes tenga un par
    /// semejante donde la otra lo tiene desemejante.
    fn pairs(&mut self, a: u32, b: u32) -> Said {
        let mut references = Vec::new();
        for node in [a, b] {
            match self.reference(node) {
                Ok(found) => references.push(found),
                Err(said) => return said,
            }
        }
        let (ours, theirs) = (&references[0], &references[1]);
        // (c)(i): una sola referencia va delante de dos.
        if ours.len() != theirs.len() {
            let found = (-(ours.len() as i64), -(theirs.len() as i64));
            let reason = Reason {
                rule: Some(Rule::Pairs),
                found,
                atoms: (self.name(a), self.name(b)),
                ..Reason::tied()
            };
            return Said::Decided(found.0.cmp(&found.1), reason);
        }
        if ours.len() < 2 {
            let (Some(here), Some(there)) = (ours.first(), theirs.first()) else { return Said::Equal };
            return self.walk(a, b, Look::Like(*here, *there), LIKE + nth(*here), LIKE + nth(*there));
        }
        // (c): las dos referencias, cada rama empezando por la que mejor le va.
        let mut lists = Vec::new();
        for node in [a, b] {
            let same = self.walk(node, node, Look::Like(Hand::R, Hand::S), LIKE, LIKE + 1);
            lists.push(match same {
                Said::Decided(Ordering::Less, _) => [Hand::S, Hand::R],
                Said::Decided(..) | Said::Equal => [Hand::R, Hand::S],
                other => return other,
            });
        }
        for (here, there) in lists[0].into_iter().zip(lists[1]) {
            let said = self.walk(a, b, Look::Like(here, there), LIKE + nth(here), LIKE + nth(there));
            if !matches!(said, Said::Equal) {
                return said;
            }
        }
        Said::Equal
    }

    /// Los descriptores de referencia de una rama: el que más sale en el primer conjunto
    /// de nodos equivalentes que tenga unidades quirales, o los dos si empatan.
    fn reference(&mut self, node: u32) -> Result<Vec<Hand>, Said> {
        let mut sets = vec![vec![node]];
        while !sets.is_empty() {
            for set in &sets {
                let (mut right, mut left) = (0, 0);
                for node in set {
                    match self.marks[*node as usize] {
                        Mark::Chiral(Some(hand)) if nth(hand) == 0 => right += 1,
                        Mark::Chiral(Some(_)) => left += 1,
                        Mark::Chiral(None) | Mark::Blind => return Err(Said::Open(*node)),
                        _ => {}
                    }
                }
                match right.cmp(&left) {
                    Ordering::Greater => return Ok(vec![Hand::R]),
                    Ordering::Less => return Ok(vec![Hand::S]),
                    Ordering::Equal if right > 0 => return Ok(vec![Hand::R, Hand::S]),
                    Ordering::Equal => {}
                }
            }
            let mut next = Vec::new();
            for set in sets {
                // Los de un conjunto son equivalentes, y sus hijos se agrupan igual.
                let mut groups: Vec<Vec<u32>> = Vec::new();
                for node in set {
                    let kids = self.kids(node, PLAIN).to_vec();
                    let mut group = 0;
                    for (at, kid) in kids.iter().enumerate() {
                        if at > 0 && self.place(kids[at - 1], *kid, 0, Hand::R).is_ne() {
                            group += 1;
                        }
                        if groups.len() <= group {
                            groups.push(Vec::new());
                        }
                        if self.loud[*kid as usize] {
                            groups[group].push(*kid);
                        }
                    }
                    if self.work == 0 {
                        return Err(Said::Out);
                    }
                }
                next.extend(groups.into_iter().filter(|group| !group.is_empty()));
            }
            sets = next;
        }
        Ok(Vec::new())
    }
}

#[cfg(test)]
mod budget {
    use super::fair;

    /// Lo que pide cada una → cuáles acaban, y cuánto se gasta en total.
    fn spend(demands: &[usize], budget: usize, most: usize) -> (Vec<bool>, usize) {
        let (mut done, mut all) = (vec![false; demands.len()], 0);
        fair(demands.len(), budget, most, |index, limit| {
            let used = demands[index].min(limit);
            all += used;
            done[index] = demands[index] <= limit;
            (used, done[index])
        });
        (done, all)
    }

    #[test]
    fn the_total_is_never_exceeded() {
        let mut dice = 7_u64;
        for _ in 0..2000 {
            let mut next = |top: u64| {
                dice = dice.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
                (dice >> 33) % top
            };
            let count = next(40) as usize;
            let demands: Vec<usize> = (0..count).map(|_| (1_usize << next(14)) - 1).collect();
            let (budget, most) = (next(20_000) as usize, 1 + next(6_000) as usize);
            let (done, all) = spend(&demands, budget, most);
            assert!(all <= budget, "{all} de {budget} con {demands:?}");
            // Lo mismo se pide, lo mismo se obtiene; y a quien pide menos no le va peor.
            for (one, first) in demands.iter().zip(&done) {
                for (two, second) in demands.iter().zip(&done) {
                    assert!(one > two || *second <= *first, "{demands:?} {done:?}");
                }
            }
            // Y las que no piden nada no cambian lo que les pasa a las demás.
            let crowd: Vec<usize> = demands.iter().copied().chain(std::iter::repeat_n(0, 500)).collect();
            assert_eq!(spend(&crowd, budget, most).0[..count], done);
        }
    }

    #[test]
    fn a_hard_one_gets_what_the_easy_ones_leave() {
        // Mil baratas y una que pide casi todo lo que se le permite.
        let mut demands = vec![100; 1000];
        demands.push(5_000_000);
        assert!(spend(&demands, 60_000_000, 6_000_000).0.iter().all(|done| *done));
        // Diez que piden cada una su parte casi entera.
        assert!(spend(&[5_900_000; 10], 60_000_000, 6_000_000).0.iter().all(|done| *done));
    }
}

/// Ordena de mayor a menor por inserción: son cuatro como mucho en casi todo, y la
/// comparación necesita el motor entero, que no cabe en `sort_by`.
fn sort(nodes: &mut [u32], mut compare: impl FnMut(u32, u32) -> Ordering) {
    for end in 1..nodes.len() {
        let mut at = end;
        while at > 0 && compare(nodes[at - 1], nodes[at]).is_lt() {
            nodes.swap(at - 1, at);
            at -= 1;
        }
    }
}

/// Si de un orden a otro se va con un número impar de cambios.
fn odd(one: &[u32], two: &[u32]) -> bool {
    stereo::odd(one, two).unwrap_or(false)
}
