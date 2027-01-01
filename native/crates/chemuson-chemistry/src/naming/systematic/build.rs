//! El nombre de un esqueleto con todo lo que lleva puesto.
//!
//! Todo trozo de un nombre —la molécula entera, un sustituyente, un sustituyente de otro— sale de la
//! misma pieza: un esqueleto numerado, una terminación («-ol», «-ilo», «-carboxamida»…) y lo que
//! cuelga, que son trozos a su vez. Se recorre el grafo por enlaces dirigidos y cada uno se nombra una
//! sola vez, así que el trabajo crece con la molécula y no con sus ramificaciones.

use std::cell::{Cell, RefCell};
use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::rc::Rc;

use chemuson_cpe::characteristic::{chain_carbons, Characteristic};
use chemuson_cpe::Molecule;

use super::cover::{Claims, Gap, Order, Site, Told};
use super::skeleton::{assembly, benzene, endings, ring_frames, Frame, Hydride};
use super::words::{
    alphabetical, descriptors, enclosed, joined, listed, misread, suffixed, times, times_complex, Label,
};

/// Por qué no hay nombre.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Fail {
    /// Algo que este motor no sabe decir.
    Unsupported(&'static str),
    /// Se acabó el trabajo permitido.
    Limit,
}

pub type Named<T> = Result<T, Fail>;

/// Un trozo del nombre, con lo que cuenta y los trozos que lleva.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Piece {
    pub text: String,
    /// Cuántos paréntesis anidados tiene ya.
    pub depth: usize,
    /// Si hay que encerrarlo al citarlo.
    pub compound: bool,
    pub atoms: Vec<(usize, Label)>,
    pub claims: Claims,
    /// Lo que cuelga, cada cosa en su localizador.
    pub parts: Vec<(Label, Rc<Piece>)>,
    /// Si algo del nombre es correcto sin ser lo que la norma prefiere.
    pub alternative: bool,
}

impl Piece {
    fn simple(text: impl Into<String>, claims: Claims) -> Piece {
        Piece {
            text: text.into(),
            depth: 0,
            compound: false,
            atoms: Vec::new(),
            claims,
            parts: Vec::new(),
            alternative: false,
        }
    }

    /// Tal como se cita dentro de otro.
    fn cited(&self) -> (String, usize) {
        if self.compound {
            (enclosed(&self.text, self.depth), self.depth + 1)
        } else {
            (self.text.clone(), self.depth)
        }
    }

    /// Todo lo que cuentan éste y los de dentro.
    pub fn told<'a>(&'a self, into: &mut Vec<&'a Claims>) {
        into.push(&self.claims);
        self.parts.iter().for_each(|(_, part)| part.told(into));
    }

    /// Los descriptores que un trozo se apunta y no escribe. Se cuentan en su texto, y lo repetido va
    /// una vez: «bis[(1R)-1-cloroetil]».
    pub fn unwritten(&self, gaps: &mut Vec<Gap>) {
        let inside: BTreeSet<&str> = self.parts.iter().map(|(_, part)| part.text.as_str()).collect();
        let expected: usize = inside.into_iter().map(descriptors).sum();
        if descriptors(&self.text) < expected + self.claims.sites.len() {
            gaps.extend(self.claims.sites.first().map(|site| Gap::Configuration(*site)));
        }
        self.parts.iter().for_each(|(_, part)| part.unwritten(gaps));
    }

    pub fn is_alternative(&self) -> bool {
        self.alternative || self.parts.iter().any(|(_, part)| part.is_alternative())
    }
}

/// Por qué se elige una numeración o un progenitor: P-14.4 y P-45, en su orden. Menor es mejor. El
/// texto va al final para que un empate no dependa de cómo se dibujó la molécula.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Key {
    cations: Vec<Label>,
    indicated: Vec<Label>,
    tail: Vec<Label>,
    unsaturated: Vec<Label>,
    doubles: Vec<Label>,
    /// Cuántos, y dónde. El número de una N sólo cuenta si lo demás empata: «N4,2-dimetil», y no
    /// «N2,4-» (P-62.2.4.1.2).
    prefixes: (Reverse<usize>, Vec<Label>, Vec<Label>),
    /// En el orden en que se citan: P-14.4 (g) y P-45.2.3.
    cited: Vec<Label>,
    /// Los átomos con valencia fuera de lo normal, y antes el de más: P-14.4 (h).
    lambda: Vec<(Label, Reverse<i32>)>,
    /// Las letras del nombre, sin nada más (P-45.5).
    letters: String,
    /// `true` para E, S, P y s, que ceden el localizador bajo a Z, R, M y r: P-14.4 (j).
    configuration: Vec<(Option<Label>, bool)>,
    pub text: String,
}

/// Cuándo se escribe el localizador de la terminación.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Locate {
    Never,
    /// Siempre que haya más de una posición.
    Always,
    /// Si no se sobreentiende: «ciclohexanocarboxílico», «bencenosulfónico».
    Needed,
    /// El de la valencia libre: «propilo», «propan-2-ilo».
    Free,
}

/// Un nitrógeno que puede llevar prefijos: él, la posición a la que pertenece y sus primas.
#[derive(Clone, Copy, Debug)]
pub struct Nitrogen {
    pub atom: usize,
    pub at: usize,
    pub primes: usize,
}

/// La terminación: el grupo principal o la valencia libre.
#[derive(Clone, Debug)]
pub struct Tail {
    pub word: String,
    pub locate: Locate,
    pub at: Vec<usize>,
    /// Si necesita que la posición no tenga doble en el anillo, como «-ona».
    pub pulls: bool,
    /// Pares (átomo del nombre, vecino) que ya cuenta la terminación.
    pub skip: Vec<(usize, usize)>,
    pub nitrogens: Vec<Nitrogen>,
    pub claims: Claims,
    /// Si es un prefijo que conserva el nombre corto: «acetilo», «formilo».
    pub shortened: bool,
    /// Si escribe la configuración del doble que lleva a la terminación.
    pub cites: bool,
    /// El nombre entero si el esqueleto es el benceno y sólo hay uno.
    pub on_benzene: Option<&'static str>,
}

impl Tail {
    pub fn none() -> Tail {
        Tail {
            word: String::new(),
            locate: Locate::Never,
            at: Vec::new(),
            pulls: false,
            skip: Vec::new(),
            nitrogens: Vec::new(),
            claims: Claims::default(),
            shortened: false,
            cites: false,
            on_benzene: None,
        }
    }
}

/// Las palabras de un acilo: en cadena, en anillo y en el benceno.
pub type Acyl = (&'static str, &'static str, &'static str);
pub const OYL: Acyl = ("oyl", "carbonyl", "benzoyl");
pub const AMIDO: Acyl = ("amido", "carboxamido", "benzamido");
pub const OIC: Acyl = ("oic acid", "carboxylic acid", "benzoic acid");

/// Cuántos esqueletos se construyen como mucho.
const STEPS: usize = 60_000;

type Memo = RefCell<HashMap<(usize, usize, bool), Named<Rc<Piece>>>>;

pub struct Builder<'a> {
    pub m: &'a Molecule,
    /// Los descriptores que hay que decir.
    pub letters: BTreeMap<Site, String>,
    /// Los carbonos que pueden ser de la cadena de un sustituyente.
    free: Vec<bool>,
    systems: Vec<Vec<usize>>,
    frames: RefCell<HashMap<usize, Rc<Vec<Frame>>>>,
    memo: Memo,
    steps: Cell<usize>,
}

/// Lo que se dice de los dobles de un esqueleto.
#[derive(Default)]
struct Bonds {
    stem: String,
    indicated: Vec<Label>,
    added: Vec<Label>,
    unsaturated: Vec<Label>,
    doubles: Vec<Label>,
    /// Los átomos a los que les toca un doble compartido.
    shared: Vec<usize>,
    /// Los enlaces con orden dicho; los demás del esqueleto son sencillos.
    orders: Vec<(usize, usize, Order)>,
}

impl<'a> Builder<'a> {
    pub fn new(m: &'a Molecule, found: &[Characteristic], letters: BTreeMap<Site, String>) -> Builder<'a> {
        Builder {
            m,
            letters,
            free: chain_carbons(m, found, &[]),
            systems: chemuson_cpe::characteristic::ring_systems(m).into_iter().map(|one| one.atoms).collect(),
            frames: RefCell::default(),
            memo: RefCell::default(),
            steps: Cell::new(0),
        }
    }

    fn spend(&self, steps: usize) -> Named<()> {
        self.steps.set(self.steps.get() + steps);
        if self.steps.get() > STEPS {
            Err(Fail::Limit)
        } else {
            Ok(())
        }
    }

    pub fn steps(&self) -> usize {
        self.steps.get()
    }

    // ── La molécula, sin los hidrógenos dibujados ──────────────────────

    pub fn z(&self, atom: usize) -> u8 {
        self.m.atom(atom).z
    }

    pub fn charge(&self, atom: usize) -> i32 {
        self.m.atom(atom).charge
    }

    pub fn ring(&self, atom: usize) -> bool {
        self.m.rings().atom_in_ring[atom]
    }

    /// Los vecinos con el orden del enlace.
    pub fn links(&self, atom: usize) -> Vec<(usize, i32)> {
        let near = self.m.neighbors(atom).iter().filter(|n| !self.m.is_drawn_hydrogen(n.atom));
        near.map(|n| (n.atom, self.m.order(n.bond))).collect()
    }

    /// Los demás, visto desde un vecino.
    pub fn others(&self, atom: usize, from: usize) -> Vec<(usize, i32)> {
        self.links(atom).into_iter().filter(|(other, _)| *other != from).collect()
    }

    fn order(&self, a: usize, b: usize) -> i32 {
        self.m.bond_between(a, b).map_or(0, |bond| self.m.order(bond))
    }

    pub fn end(&self, atom: usize) -> bool {
        self.links(atom).len() == 1
    }

    /// El átomo que hace de enlace, tal como lo cuenta su palabra, y su unión con el de antes.
    pub fn linked(&self, p: usize, s: usize, told: Told) -> Claims {
        let bonds = vec![(p, s, Order::Of(self.order(p, s)))];
        Claims { atoms: vec![(s, told)], bonds, sites: Vec::new() }
    }

    // ── Los esqueletos ─────────────────────────────────────────────────

    pub fn system_of(&self, atom: usize) -> Option<usize> {
        self.systems.iter().position(|system| system.contains(&atom))
    }

    fn sets_double(&self, atom: usize, inside: &[usize]) -> bool {
        self.links(atom).iter().any(|(other, order)| *order == 2 && inside.contains(other))
    }

    /// Las numeraciones de un sistema de anillos entero.
    pub fn system_frames(&self, system: usize) -> Rc<Vec<Frame>> {
        if let Some(known) = self.frames.borrow().get(&system) {
            return known.clone();
        }
        let atoms = &self.systems[system];
        let mut frames = ring_frames(self.m, atoms);
        let carbocycle = atoms.len() == 6 && atoms.iter().all(|atom| self.z(*atom) == 6);
        if carbocycle && atoms.iter().all(|atom| self.sets_double(*atom, atoms)) {
            let six = frames.iter().all(|frame| frame.uniform);
            if six {
                frames = frames.into_iter().map(benzene).collect();
            }
        }
        let frames = Rc::new(frames);
        self.frames.borrow_mut().insert(system, frames.clone());
        frames
    }

    /// Las parejas de anillos iguales unidas por un enlace sencillo.
    pub fn assemblies(&self) -> Vec<(usize, usize, (usize, usize))> {
        let mut out = Vec::new();
        for bond in 0..self.m.bond_count() {
            let (a, b) = self.m.ends(bond);
            if self.m.order(bond) != 1 || self.m.rings().bond_in_ring[bond] {
                continue;
            }
            let (Some(one), Some(two)) = (self.system_of(a), self.system_of(b)) else { continue };
            if one != two && self.systems[one].len() == self.systems[two].len() {
                out.push((one, two, (a, b)));
            }
        }
        out
    }

    pub fn assembly_frames(&self, one: usize, two: usize, link: (usize, usize)) -> Vec<Frame> {
        // Sólo con los dobles completos: con hidrógenos indicados el nombre es otro.
        let whole = |system: usize| {
            let atoms = &self.systems[system];
            atoms.iter().all(|atom| self.sets_double(*atom, atoms) || !matches!(self.z(*atom), 6 | 7))
        };
        if !whole(one) || !whole(two) {
            return Vec::new();
        }
        assembly(&self.system_frames(one), &self.system_frames(two), link)
    }

    pub fn system_atoms(&self, system: usize) -> &[usize] {
        &self.systems[system]
    }

    // ── Los dobles enlaces ─────────────────────────────────────────────

    fn unsaturation(&self, frame: &Frame, tail: &Tail) -> Named<Bonds> {
        match &frame.hydride {
            Hydride::Endings { before, length } => self.with_endings(frame, before, *length),
            Hydride::Mancude { name, saturated } => {
                self.with_hydro(frame, tail, name, saturated.as_deref(), None).map(|(bonds, _)| bonds)
            }
            Hydride::Spiro { parts, atom } => self.with_spiro(frame, tail, parts, *atom),
            Hydride::Whole { name } => Ok(Bonds { stem: (*name).to_owned(), ..self.bare(frame) }),
        }
    }

    /// Dos sistemas por un átomo: cada uno con su nombre, y lo que haya que añadir de los dos,
    /// delante (P-24.5).
    fn with_spiro(&self, frame: &Frame, tail: &Tail, parts: &[Frame; 2], atom: usize) -> Named<Bonds> {
        let mut whole = Bonds::default();
        let (mut names, mut hydro) = (Vec::new(), Vec::new());
        for (primed, part) in parts.iter().enumerate() {
            let own = Tail { at: tail.at.iter().copied().filter(|a| part.has(*a)).collect(), ..tail.clone() };
            let (one, added) = match &part.hydride {
                Hydride::Mancude { name, saturated } => {
                    self.with_hydro(part, &own, name, saturated.as_deref(), Some(atom))?
                }
                Hydride::Endings { before, length } => {
                    (self.with_endings(part, before, *length)?, Vec::new())
                }
                _ => return Err(Fail::Unsupported("un espirano de más de dos sistemas")),
            };
            let shift = |labels: Vec<Label>| -> Vec<Label> {
                labels.into_iter().map(|label| if primed == 1 { label.primed() } else { label }).collect()
            };
            names.push(one.stem);
            hydro.extend(shift(added));
            whole.indicated.extend(shift(one.indicated));
            whole.added.extend(shift(one.added));
            whole.unsaturated.extend(shift(one.unsaturated));
            whole.doubles.extend(shift(one.doubles));
            whole.shared.extend(one.shared);
            whole.orders.extend(one.orders);
        }
        if super::words::alphabetical(&names[0]) > super::words::alphabetical(&names[1]) {
            return Err(Fail::Unsupported("un espirano citado al revés"));
        }
        let at = |part: &Frame| part.label(atom).cloned().unwrap_or_default();
        let _ = frame;
        let mut stem =
            format!("spiro[{}-{},{}-{}]", names[0], at(&parts[0]), at(&parts[1]).primed(), names[1]);
        for list in [&mut whole.indicated, &mut whole.added, &mut whole.unsaturated, &mut whole.doubles] {
            list.sort();
        }
        hydro.sort();
        stem = with_front(stem, &whole.indicated, &hydro, false);
        Ok(Bonds { stem, ..whole })
    }

    fn bare(&self, frame: &Frame) -> Bonds {
        let pair: Vec<usize> = frame.atoms.iter().map(|(atom, _)| *atom).collect();
        let orders = match pair[..] {
            [a, b] => vec![(a, b, Order::Of(self.order(a, b)))],
            _ => Vec::new(),
        };
        Bonds { orders, ..Bonds::default() }
    }

    fn with_endings(&self, frame: &Frame, before: &str, length: usize) -> Named<Bonds> {
        let mut multiple: Vec<(usize, usize, i32)> = Vec::new();
        for (at, (a, _)) in frame.atoms.iter().enumerate() {
            for (b, order) in self.links(*a) {
                if order > 1 && frame.atoms[at + 1..].iter().any(|(one, _)| *one == b) {
                    multiple.push((*a, b, order));
                }
            }
        }
        // Un anillo aromático dentro de un nombre con «eno» tiene más de un reparto de los mismos
        // dobles: se escribe el de localizadores más bajos, y no el que traiga el dibujo.
        let doubled: Vec<usize> =
            multiple.iter().filter(|(_, _, order)| *order == 2).flat_map(|(a, b, _)| [*a, *b]).collect();
        let label = |atom: usize| frame.label(atom).cloned().unwrap_or_default();
        let pair = |a: usize, b: usize| {
            let (one, two) = (label(a), label(b));
            if one < two {
                (one, two)
            } else {
                (two, one)
            }
        };
        let mut shared = Vec::new();
        if frame.ring && doubled.len() >= 4 {
            let mut all = Vec::new();
            self.spend(1)?;
            // Por orden de localizador, para que el tope no dependa del dibujo.
            let mut sorted = doubled.clone();
            sorted.sort_by_key(|atom| label(*atom));
            self.pairings(&sorted, &mut vec![false; doubled.len()], &mut Vec::new(), &mut all);
            if all.len() > 1 {
                let best = all.into_iter().min_by_key(|pairs| {
                    let mut at: Vec<(Label, Label)> = pairs.iter().map(|(a, b)| pair(*a, *b)).collect();
                    at.sort();
                    at
                });
                multiple.retain(|(_, _, order)| *order != 2);
                multiple.extend(best.into_iter().flatten().map(|(a, b)| (a, b, 2)));
                shared = doubled;
            }
        }
        let mut written: Vec<(Label, Label, i32)> = multiple
            .iter()
            .map(|(a, b, order)| (pair(*a, *b), *order))
            .map(|((a, b), o)| (a, b, o))
            .collect();
        written.sort();
        // El último y el primero de un anillo: su doble se cita con el número alto.
        let around = before.ends_with("cyclo") && length > 2;
        if around {
            for bond in
                written.iter_mut().filter(|(low, high, _)| low.is_one() && *high == Label::new(length))
            {
                bond.0 = bond.1.clone();
                bond.1 = Label::new(length + 1);
            }
            written.sort();
        }
        let orders = if shared.is_empty() {
            multiple.iter().map(|(a, b, order)| (*a, *b, Order::Of(*order))).collect()
        } else {
            let mut orders = self.conjugated(frame, &shared);
            orders
                .extend(multiple.iter().filter(|(_, _, o)| *o == 3).map(|(a, b, o)| (*a, *b, Order::Of(*o))));
            orders
        };
        Ok(Bonds {
            stem: endings(before, length, &written, length > 2),
            unsaturated: written.iter().map(|(low, _, _)| low.clone()).collect(),
            doubles: written.iter().filter(|(_, _, o)| *o == 2).map(|(low, _, _)| low.clone()).collect(),
            shared,
            orders,
            ..Bonds::default()
        })
    }

    /// Los repartos posibles de dobles entre estos átomos, hasta un tope.
    fn pairings(
        &self,
        atoms: &[usize],
        used: &mut Vec<bool>,
        pairs: &mut Vec<(usize, usize)>,
        all: &mut Vec<Vec<(usize, usize)>>,
    ) {
        if all.len() >= 256 {
            return;
        }
        let Some(first) = used.iter().position(|used| !used) else {
            all.push(pairs.clone());
            return;
        };
        used[first] = true;
        // Con el compañero más lejano primero, el siguiente localizador bajo queda antes.
        for at in (first + 1..atoms.len()).rev() {
            let other = atoms[at];
            if used[at] || !self.together(atoms[first], other) || self.parts(atoms[first], other) {
                continue;
            }
            used[at] = true;
            pairs.push((atoms[first], other));
            self.pairings(atoms, used, pairs, all);
            pairs.pop();
            used[at] = false;
        }
        used[first] = false;
    }

    /// Si juntarlos quita de su sitio un doble enlace con configuración declarada: ése no se reparte.
    fn parts(&self, a: usize, b: usize) -> bool {
        self.letters.keys().any(|site| match site {
            Site::Bond(bond) => {
                let (one, two) = self.m.ends(*bond);
                let touches = [a, b].contains(&one) || [a, b].contains(&two);
                touches && (one, two) != (a, b) && (one, two) != (b, a)
            }
            _ => false,
        })
    }

    /// Si los une un enlace de anillo.
    fn together(&self, a: usize, b: usize) -> bool {
        self.m.bond_between(a, b).is_some_and(|bond| self.m.rings().bond_in_ring[bond])
    }

    fn conjugated(&self, frame: &Frame, shared: &[usize]) -> Vec<(usize, usize, Order)> {
        let mut out = Vec::new();
        for (at, (a, _)) in frame.atoms.iter().enumerate() {
            for (b, _) in &frame.atoms[at + 1..] {
                if shared.contains(a) && shared.contains(b) && self.together(*a, *b) {
                    out.push((*a, *b, Order::Conjugated));
                }
            }
        }
        out
    }

    /// Si a este átomo le puede tocar un doble del anillo en el hidruro con todos ellos.
    fn capable(&self, atom: usize, inside: &[usize]) -> bool {
        let degree = self.m.neighbors(atom).iter().filter(|n| self.together(atom, n.atom)).count();
        debug_assert!(inside.contains(&atom));
        match (self.z(atom), self.charge(atom)) {
            (6 | 14, _) => true,
            (7 | 15, 0) => degree == 2,
            (7 | 15 | 8 | 16, 1) => true,
            _ => false,
        }
    }

    /// El hidrógeno indicado, el añadido y los «hidro» (P-14.7, P-31.1.4).
    ///
    /// Del dibujo se toman las posiciones que no llevan doble en el anillo, y se reparten: las que el
    /// hidruro necesita de por sí, las que la terminación se lleva con su hidrógeno añadido, y las
    /// demás, que son pares de «hidro».
    ///
    /// `spiro` es el átomo que comparte con otro sistema: no lleva doble ni hidrógeno, y no se dice.
    /// Entonces el hidrógeno indicado y los «hidro» no van en la raíz, y se devuelven aparte.
    fn with_hydro(
        &self,
        frame: &Frame,
        tail: &Tail,
        name: &str,
        saturated: Option<&str>,
        spiro: Option<usize>,
    ) -> Named<(Bonds, Vec<Label>)> {
        const WHY: Fail =
            Fail::Unsupported("un sistema de anillos con dobles que este motor no sabe repartir");
        let atoms: Vec<usize> = frame.atoms.iter().map(|(atom, _)| *atom).collect();
        let label = |atom: usize| frame.label(atom).cloned().unwrap_or_default();
        let doubled = |atom: usize| {
            self.links(atom).iter().any(|(b, o)| *o == 2 && atoms.contains(b) && self.together(atom, *b))
        };
        let shared: Vec<usize> = atoms.iter().copied().filter(|atom| doubled(*atom)).collect();
        let capable: Vec<usize> =
            atoms.iter().copied().filter(|a| Some(*a) != spiro && self.capable(*a, &atoms)).collect();
        let lambda = self.lambda(frame);
        let mono = frame.atoms.len() == 1;
        let named =
            |name: &str| if lambda.is_empty() { name.to_owned() } else { with_lambda(name, &lambda, mono) };
        if shared.iter().any(|atom| !capable.contains(atom)) || capable.len() > 60 {
            return Err(WHY);
        }
        let orders = self.conjugated(frame, &shared);
        let mut plain: Vec<usize> = capable.iter().copied().filter(|atom| !shared.contains(atom)).collect();
        plain.sort_by_key(|atom| label(*atom));
        if let (Some(full), true) = (saturated, shared.is_empty()) {
            return Ok((Bonds { stem: named(full), orders, ..Bonds::default() }, Vec::new()));
        }
        let graph = Matching::new(self, &capable);
        let without = |out: &[usize]| graph.perfect(out);
        // Cuántos indicados pide el hidruro: es suyo, y no depende de esta molécula.
        let mut need = capable.len() % 2;
        let mut chosen: Vec<(Vec<usize>, Vec<usize>)> = Vec::new();
        while chosen.is_empty() && need <= 4 {
            for out in combinations(&capable, need) {
                self.spend(0)?;
                if without(&out) {
                    chosen.push((out, Vec::new()));
                }
            }
            if chosen.is_empty() {
                need += 2;
            }
        }
        // De ellas, las que la molécula tiene sin doble.
        chosen.retain(|(out, _)| out.iter().all(|atom| plain.contains(atom)));
        let pulled: Vec<usize> = if tail.pulls { tail.at.clone() } else { Vec::new() };
        let mut options = Vec::new();
        for (indicated, _) in chosen {
            let apart: Vec<usize> =
                pulled.iter().copied().filter(|a| plain.contains(a) && !indicated.contains(a)).collect();
            let left: Vec<usize> =
                plain.iter().copied().filter(|a| !indicated.contains(a) && !apart.contains(a)).collect();
            for size in (apart.len() % 2..=left.len().min(4)).step_by(2) {
                let mut found = false;
                for added in combinations(&left, size) {
                    let out = [&indicated[..], &apart, &added].concat();
                    if without(&out) {
                        found = true;
                        let at = |list: &[usize]| {
                            let mut labels: Vec<Label> = list.iter().map(|atom| label(*atom)).collect();
                            labels.sort();
                            labels
                        };
                        let rest: Vec<usize> =
                            left.iter().copied().filter(|atom| !added.contains(atom)).collect();
                        options.push((size, at(&indicated), at(&added), at(&rest)));
                    }
                }
                if found {
                    break;
                }
            }
        }
        let (_, indicated, added, hydro) = options.into_iter().min().ok_or(WHY)?;
        let stem = if spiro.is_some() {
            named(name)
        } else {
            with_front(named(name), &indicated, &hydro, hydro.len() == capable.len())
        };
        let mut unsaturated = [hydro.clone(), added.clone()].concat();
        unsaturated.sort();
        Ok((Bonds { stem, indicated, added, unsaturated, doubles: Vec::new(), shared, orders }, hydro))
    }

    /// Los átomos del esqueleto con más enlaces de los suyos: «1λ⁶».
    fn lambda(&self, frame: &Frame) -> Vec<(Label, i32)> {
        let mut out = Vec::new();
        for (atom, at) in &frame.atoms {
            let bound = self.links(*atom).iter().map(|(_, order)| order).sum::<i32>()
                + self.m.implicit_hydrogens(*atom);
            let z = self.z(*atom);
            if matches!(z, 15 | 16 | 34) && self.charge(*atom) == 0 && bound > Told::new(z).valence {
                out.push((at.clone(), bound));
            }
        }
        out
    }

    // ── El nombre de un esqueleto ──────────────────────────────────────

    /// El mejor de varios esqueletos con su terminación.
    pub fn best(&self, options: Vec<(Frame, Tail)>) -> Named<(Key, Piece)> {
        let mut best: Option<(Key, Piece)> = None;
        let mut failed = Fail::Unsupported("un sistema de anillos que este motor no sabe nombrar");
        for (frame, tail) in options {
            match self.frame(&frame, &tail) {
                Ok(new) if best.as_ref().is_none_or(|old| new.0 < old.0) => best = Some(new),
                Ok(_) => {}
                Err(Fail::Limit) => return Err(Fail::Limit),
                Err(why) => failed = why,
            }
        }
        best.ok_or(failed)
    }

    fn frame(&self, frame: &Frame, tail: &Tail) -> Named<(Key, Piece)> {
        self.spend(1)?;
        let label = |atom: usize| frame.label(atom).cloned().unwrap_or_default();
        let mono = frame.atoms.len() == 1;
        // Lo que cuelga.
        let mut parts: Vec<(Label, Rc<Piece>)> = Vec::new();
        for (atom, at) in &frame.atoms {
            for (other, _) in self.links(*atom) {
                if !frame.has(other) && !tail.skip.contains(&(*atom, other)) {
                    parts.push((at.clone(), self.branch(*atom, other, true)?));
                }
            }
        }
        let on_frame = parts.len();
        // Los nitrógenos de la terminación: N si es uno; N1, N4… si son varios.
        let sites: std::collections::BTreeSet<usize> = tail.nitrogens.iter().map(|n| n.at).collect();
        for (index, nitrogen) in tail.nitrogens.iter().enumerate() {
            let place = label(nitrogen.at);
            let same = |n: &&Nitrogen| n.at == nitrogen.at && n.primes == nitrogen.primes;
            let twins =
                if nitrogen.primes > 0 { 0 } else { tail.nitrogens[..index].iter().filter(same).count() };
            if tail.nitrogens[..index].iter().any(|n| same(&n)) && tail.nitrogens.iter().any(|n| n.primes > 0)
            {
                return Err(Fail::Unsupported("dos amidinas en la misma posición"));
            }
            let at = Label::nitrogen((sites.len() > 1).then_some(&place), nitrogen.primes.max(twins));
            for (other, _) in self.links(nitrogen.atom) {
                if !frame.has(other) && !tail.skip.contains(&(nitrogen.atom, other)) {
                    parts.push((at.clone(), self.branch(nitrogen.atom, other, false)?));
                }
            }
        }
        let bonds = self.unsaturation(frame, tail)?;
        let mut claims = tail.claims.clone();
        // Cargas, valencias fuera de lo normal e isótopos del propio esqueleto.
        let (mut cations, mut isotopes) = (Vec::new(), Vec::new());
        let lambda = self.lambda(frame);
        for (atom, at) in &frame.atoms {
            let seen = self.m.atom(*atom);
            let mut told = Told::charged(seen.z, 0);
            match (seen.z, seen.charge) {
                (_, 0) => {}
                (5, -1) if mono => told = Told::charged(5, -1),
                (7 | 8 | 15 | 16, 1) => {
                    cations.push(at.clone());
                    told = Told::charged(seen.z, 1);
                }
                _ => {
                    return Err(Fail::Unsupported(
                        "un átomo del esqueleto con una carga que no se sabe decir",
                    ))
                }
            }
            if let Some((_, bound)) = lambda.iter().find(|(one, _)| one == at) {
                told = told.valence(*bound);
            }
            if let Some(mass) = seen.isotope.filter(|mass| *mass != 0) {
                isotopes.push((at.clone(), format!("{mass}{}", seen.element)));
                told = told.isotope(Some(mass));
            }
            told.shared = bonds.shared.contains(atom);
            claims.atoms.push((*atom, told));
        }
        for (index, (a, _)) in frame.atoms.iter().enumerate() {
            for (b, _) in &frame.atoms[index + 1..] {
                if self.m.bond_between(*a, *b).is_none() {
                    continue;
                }
                let said = bonds.orders.iter().find(|(x, y, _)| (x, y) == (a, b) || (y, x) == (a, b));
                claims.bonds.push(said.copied().unwrap_or((*a, *b, Order::Of(1))));
            }
        }
        let bonds_plain = bonds.unsaturated.is_empty();
        // La raíz.
        let mut stem = bonds.stem.clone();
        if !lambda.is_empty() && !matches!(frame.hydride, Hydride::Mancude { .. } | Hydride::Spiro { .. }) {
            stem = with_lambda(&stem, &lambda, mono);
        }
        let nonstandard = lambda.iter().map(|(at, bound)| (at.clone(), Reverse(*bound))).collect();
        let retained = tail.on_benzene.filter(|_| {
            frame.is_benzene() && tail.at.len() == 1 && isotopes.is_empty() && tail.locate != Locate::Free
        });
        let mut at: Vec<Label> = tail.at.iter().map(|atom| label(*atom)).collect();
        at.sort();
        let alone = on_frame + tail.at.len() == 1;
        let body = match retained {
            Some(word) => word.to_owned(),
            None => {
                if !cations.is_empty() {
                    let some = (!mono).then_some(&cations[..]);
                    stem = suffixed(&stem, some, cations.len(), "ium");
                }
                self.ended(frame, tail, &stem, &at, &bonds, alone && cations.is_empty())
            }
        };
        let body = if isotopes.is_empty() {
            body
        } else {
            let one = |(at, what): &(Label, String)| if mono { what.clone() } else { format!("{at}-{what}") };
            let marks = format!("({})", isotopes.iter().map(one).collect::<Vec<_>>().join(","));
            // Detrás de los «hidro» y delante del esqueleto: «2,3-dihidro(1-15N)-1H-indol».
            match body.split_once("hydro") {
                Some((front, rest)) if front.chars().all(|c| !c.is_ascii_uppercase()) => {
                    format!("{front}hydro{}", joined(&marks, rest.trim_start_matches('-')))
                }
                _ => joined(&marks, &body),
            }
        };
        // Los prefijos.
        let some_nitrogen = parts.iter().any(|(at, _)| at.is_nitrogen());
        let uniform = frame.uniform && (frame.is_benzene() || bonds_plain);
        // «Cianometanamida» no diría si va en el C o en el N.
        let either = tail.word.contains("amid");
        let implied = (mono && !some_nitrogen && !either) || (uniform && alone && !some_nitrogen);
        let (prefix, cited, mut depth) = compose(&parts, |at| !implied || at.is_nitrogen());
        let mut text = joined(&prefix, &body);
        // La configuración de este trozo.
        let (marks, sites) = self.marks(frame, tail);
        claims.sites.extend(sites);
        if !marks.is_empty() {
            let written = marks.iter().map(|(at, letter)| {
                let at = if mono || matches!(at, Some(at) if at.is_nitrogen()) { None } else { at.as_ref() };
                format!("{}{letter}", at.map(Label::to_string).unwrap_or_default())
            });
            text = format!("({})-{text}", written.collect::<Vec<_>>().join(","));
        }
        depth = depth.max(usize::from(!marks.is_empty() || !isotopes.is_empty()));
        let mut lows: Vec<Label> = parts.iter().map(|(at, _)| at.clone()).collect();
        lows.sort();
        let mut plain: Vec<Label> = lows.iter().map(Label::without_place).collect();
        plain.sort();
        let yields = |letter: &str| letter.starts_with(['E', 'S', 'P', 's']);
        let key = Key {
            cations,
            indicated: bonds.indicated,
            tail: at,
            unsaturated: bonds.unsaturated,
            doubles: bonds.doubles,
            prefixes: (Reverse(parts.len()), plain, lows),
            cited,
            lambda: nonstandard,
            letters: super::words::alphabetical(&text),
            configuration: marks.iter().map(|(at, letter)| (at.clone(), yields(letter))).collect(),
            text: text.clone(),
        };
        let compound = !parts.is_empty()
            || tail.word.starts_with("sulf")
            || !marks.is_empty()
            || text.contains(|c: char| c.is_ascii_digit() || matches!(c, '-' | '('));
        let atoms = frame.atoms.clone();
        let alternative = frame.alternative;
        Ok((key, Piece { text, depth, compound, atoms, claims, parts, alternative }))
    }

    /// La raíz con la terminación.
    fn ended(
        &self,
        frame: &Frame,
        tail: &Tail,
        stem: &str,
        at: &[Label],
        bonds: &Bonds,
        alone: bool,
    ) -> String {
        if tail.word.is_empty() {
            return stem.to_owned();
        }
        let mono = frame.atoms.len() == 1;
        let chain = !frame.ring && matches!(frame.hydride, Hydride::Endings { .. });
        let full = bonds.unsaturated.is_empty();
        let two = chain && frame.atoms.len() == 2;
        let short = stem.strip_suffix("ane").filter(|_| full);
        let word = tail.word.as_str();
        // Los acilos y las amidas de uno y dos carbonos conservan su nombre (P-65.1.7.2).
        if tail.shortened && chain && full && frame.atoms.len() <= 2 {
            let end = if word == "oyl" { "yl" } else { "amido" };
            let root = if mono { "form" } else { "acet" };
            return format!("{root}{end}");
        }
        if let (Hydride::Whole { name: "silane" | "germane" | "stannane" }, Some(short)) =
            (&frame.hydride, short)
        {
            if tail.locate == Locate::Free {
                return format!("{short}{word}");
            }
        }
        let locants = match tail.locate {
            Locate::Never => None,
            Locate::Always | Locate::Needed if mono => None,
            Locate::Always => Some(at),
            Locate::Needed => {
                let free = (frame.uniform && alone) || (two && at[0].is_one() && alone);
                (!free).then_some(at)
            }
            Locate::Free => {
                if frame.is_benzene() {
                    return format!("phen{word}");
                }
                let cyclo = matches!(&frame.hydride, Hydride::Endings { before, .. } if before == "cyclo");
                if let Some(short) = short.filter(|_| (chain && at[0].is_one()) || cyclo) {
                    return format!("{short}{word}");
                }
                (!(two || mono || (!frame.ring && !chain && alone))).then_some(at)
            }
        };
        if !bonds.added.is_empty() {
            if let Some(at) = locants {
                let added = bonds.added.iter().map(Label::to_string).collect::<Vec<_>>().join("H,");
                let named = suffixed(stem, Some(at), at.len(), word);
                // «-2(1H)-ona»: el añadido va detrás del localizador de la terminación.
                let place = format!("-{}-", listed(at));
                return match named.rfind(&place) {
                    Some(found) => {
                        let (head, rest) = named.split_at(found + place.len() - 1);
                        format!("{head}({added}H){rest}")
                    }
                    None => named,
                };
            }
        }
        // «[1,1'-bifenil]-4-ol»: el nombre con localizadores propios se encierra.
        let stem =
            if stem.contains("-bi") && locants.is_some() { format!("[{stem}]") } else { stem.to_owned() };
        suffixed(&stem, locants, at.len(), word)
    }

    /// Los descriptores que le toca escribir a este trozo: los de sus átomos, los de sus dobles y los
    /// de los dobles que salen de él.
    fn marks(&self, frame: &Frame, tail: &Tail) -> (Vec<(Option<Label>, String)>, Vec<Site>) {
        let mut out: Vec<(Option<Label>, String)> = Vec::new();
        let mut sites = Vec::new();
        for (site, letter) in &self.letters {
            let at = match site {
                Site::Atom(atom) => frame.label(*atom).cloned(),
                Site::Bond(bond) => {
                    let (a, b) = self.m.ends(*bond);
                    match (frame.label(a), frame.label(b)) {
                        (Some(one), Some(two)) => Some(one.min(two).clone()),
                        // El que lleva a la valencia libre lo escribe el trozo de fuera.
                        (Some(one), None) if !tail.skip.contains(&(a, b)) || tail.cites => Some(one.clone()),
                        (None, Some(two)) if !tail.skip.contains(&(b, a)) || tail.cites => Some(two.clone()),
                        _ => None,
                    }
                }
                Site::Axis(_) => None,
            };
            if let Some(at) = at {
                out.push((Some(at), letter.clone()));
                sites.push(*site);
            }
        }
        for site in &tail.claims.sites {
            if let Some(letter) = self.letters.get(site) {
                out.push((None, letter.clone()));
            }
        }
        out.sort();
        (out, sites)
    }

    // ── Los sustituyentes ──────────────────────────────────────────────

    /// El sustituyente que empieza en `s`, visto desde `p`. `framed` dice si `p` es de un esqueleto
    /// numerado, que es quien escribe la configuración de un doble hacia fuera.
    pub fn branch(&self, p: usize, s: usize, framed: bool) -> Named<Rc<Piece>> {
        if let Some(known) = self.memo.borrow().get(&(p, s, framed)) {
            return known.clone();
        }
        self.spend(1)?;
        let named = self.substituent(p, s, framed).map(Rc::new);
        self.memo.borrow_mut().insert((p, s, framed), named.clone());
        named
    }

    /// Un esqueleto con valencia libre en `s`.
    pub fn rooted(&self, p: usize, s: usize, framed: bool) -> Named<Piece> {
        self.free_valence(p, s, self.around(p, s)?, framed)
    }

    /// Lo mismo, con los esqueletos ya elegidos.
    pub fn free_valence(&self, p: usize, s: usize, frames: Vec<Frame>, framed: bool) -> Named<Piece> {
        let order = self.order(p, s);
        let word = match order {
            1 => "yl",
            2 => "ylidene",
            3 => "ylidyne",
            _ => return Err(Fail::Unsupported("un enlace de orden desconocido")),
        };
        // Un nitrógeno de anillo sólo puede dar un enlace si pierde un hidrógeno.
        let pulls = order == 2 || (self.ring(s) && self.z(s) == 7);
        let claims = Claims { bonds: vec![(p, s, Order::Of(order))], ..Claims::default() };
        let tail = Tail {
            word: word.into(),
            locate: Locate::Free,
            at: vec![s],
            pulls,
            skip: vec![(s, p)],
            claims,
            cites: order == 2 && !framed,
            ..Tail::none()
        };
        let options = frames.into_iter().map(|frame| (frame, tail.clone())).collect();
        let (_, mut piece) = self.best(options)?;
        // Los que conservan su nombre sin nada puesto: P-29.6.
        let kept = match piece.text.as_str() {
            "2-methylpropan-2-yl" => "tert-butyl",
            "phenylmethyl" => "benzyl",
            "phenylmethylidene" => "benzylidene",
            _ => return Ok(piece),
        };
        piece.text = kept.into();
        (piece.depth, piece.compound) = (0, false);
        Ok(piece)
    }

    /// Los esqueletos que tienen a `s`: su sistema de anillos, o las cadenas más largas que pasan
    /// por él (P-46.1).
    fn around(&self, p: usize, s: usize) -> Named<Vec<Frame>> {
        if let Some(system) = self.system_of(s) {
            let mut frames = self.system_frames(system).to_vec();
            for (one, two, link) in self.assemblies() {
                if (one == system || two == system) && link.0 != p && link.1 != p {
                    let both = self.assembly_frames(one, two, link);
                    if !both.is_empty() {
                        frames = both;
                        break;
                    }
                }
            }
            return Ok(frames);
        }
        if let Some(name) = lonely(self.z(s), self.charge(s)) {
            return Ok(vec![Frame::whole(&[s], name)]);
        }
        if self.z(s) != 6 {
            return Err(Fail::Unsupported("un sustituyente que este motor no sabe decir"));
        }
        let arms = self.arms(p, s)?;
        let mut paths: Vec<Vec<usize>> = Vec::new();
        for (index, one) in arms.iter().enumerate() {
            paths.push(one.clone());
            for two in
                arms[index + 1..].iter().filter(|two| two.len() > 1 && one.len() > 1 && two[1] != one[1])
            {
                let path = one.iter().rev().chain(&two[1..]).copied().collect();
                paths.push(path);
            }
        }
        self.spend(paths.len() / 8)?;
        let mut frames = Vec::new();
        for path in self.longest(paths) {
            let back: Vec<usize> = path.iter().rev().copied().collect();
            frames.push(Frame::chain(&path));
            if back != path {
                frames.push(Frame::chain(&back));
            }
        }
        Ok(frames)
    }

    /// Las más largas, y de ellas las de más enlaces múltiples y más dobles.
    fn longest(&self, paths: Vec<Vec<usize>>) -> Vec<Vec<usize>> {
        let key = |path: &Vec<usize>| {
            let orders: Vec<i32> = path.windows(2).map(|pair| self.order(pair[0], pair[1])).collect();
            let of = |least: i32| orders.iter().filter(|order| **order >= least).count();
            (path.len(), of(2), orders.iter().filter(|order| **order == 2).count())
        };
        let best = paths.iter().map(key).max();
        paths.into_iter().filter(|path| Some(key(path)) == best).collect()
    }

    /// Los caminos de carbonos que salen de `s` hasta un final, sin pasar por `p`.
    fn arms(&self, p: usize, s: usize) -> Named<Vec<Vec<usize>>> {
        let mut done = Vec::new();
        let mut open = vec![vec![s]];
        while let Some(path) = open.pop() {
            self.spend(0)?;
            let last = path[path.len() - 1];
            let next: Vec<usize> = self
                .links(last)
                .into_iter()
                .map(|(other, _)| other)
                .filter(|other| self.free[*other] && *other != p && !path.contains(other))
                .collect();
            if next.is_empty() {
                done.push(path);
                continue;
            }
            open.extend(next.into_iter().map(|other| [&path[..], &[other]].concat()));
        }
        Ok(done)
    }

    /// Un acilo `–C(=O)–R` con la palabra que se pida: «-oílo», «-amido», «-oico».
    pub fn acyl(&self, p: usize, c: usize, words: Acyl) -> Named<Piece> {
        let others = self.others(c, p);
        let Some((oxygen, _)) = others.iter().find(|(o, order)| *order == 2 && self.z(*o) == 8) else {
            return Err(Fail::Unsupported("un acilo sin oxígeno"));
        };
        let rest: Vec<usize> = others.iter().map(|(other, _)| *other).filter(|o| o != oxygen).collect();
        let mut claims = Claims {
            atoms: vec![(*oxygen, Told::new(8))],
            bonds: vec![(c, *oxygen, Order::Of(2)), (p, c, Order::Of(1))],
            sites: Vec::new(),
        };
        let ring = rest.first().copied().filter(|r| self.ring(*r));
        let (frames, at, word, skip, locate) = match ring {
            Some(r) => {
                claims.atoms.push((c, Told::new(6)));
                claims.bonds.push((r, c, Order::Of(1)));
                let system = self.system_of(r).ok_or(Fail::Unsupported("un anillo perdido"))?;
                (self.system_frames(system).to_vec(), r, words.1, vec![(r, c)], Locate::Needed)
            }
            None => {
                let paths = self.longest(self.arms(p, c)?);
                let frames = paths.iter().map(|path| Frame::chain(path)).collect();
                (frames, c, words.0, vec![(c, p), (c, *oxygen)], Locate::Never)
            }
        };
        let on_benzene = ring.map(|_| words.2);
        let pulls = ring.is_some_and(|r| self.z(r) == 7);
        let shortened = words != OIC;
        let tail = Tail {
            word: word.into(),
            locate,
            at: vec![at],
            pulls,
            skip,
            claims,
            on_benzene,
            shortened,
            ..Tail::none()
        };
        self.best(frames.into_iter().map(|frame| (frame, tail.clone())).collect()).map(|(_, piece)| piece)
    }

    /// Un esqueleto de carbono con un grupo de azufre entre él y `p`: «metanosulfonilo».
    pub fn sulfonyl(&self, s: usize, r: usize, word: &str, claims: Claims) -> Named<Piece> {
        let mut claims = claims;
        claims.bonds.push((r, s, Order::Of(1)));
        let tail = Tail {
            word: word.into(),
            locate: Locate::Needed,
            at: vec![r],
            pulls: self.ring(r) && self.z(r) == 7,
            skip: vec![(r, s)],
            claims,
            ..Tail::none()
        };
        let options = self.around(s, r)?.into_iter().map(|frame| (frame, tail.clone())).collect();
        self.best(options).map(|(_, piece)| piece)
    }

    /// Prefijos sin localizadores delante de una palabra: «etil(metil)amino».
    pub fn before(&self, parts: Vec<Rc<Piece>>, word: &str, claims: Claims) -> Piece {
        let parts: Vec<(Label, Rc<Piece>)> = parts.into_iter().map(|part| (Label::default(), part)).collect();
        let (text, _, depth) = compose(&parts, |_| false);
        Piece {
            text: format!("{text}{word}"),
            depth,
            compound: !parts.is_empty(),
            parts,
            ..Piece::simple("", claims)
        }
    }

    /// Prefijos con sus localizadores delante de una palabra que no viene de un esqueleto.
    pub fn located(&self, parts: Vec<(Label, Rc<Piece>)>, word: &str, claims: Claims) -> (Vec<Label>, Piece) {
        let (text, cited, depth) = compose(&parts, |_| true);
        let text = joined(&text, word);
        (cited, Piece { text, depth, compound: !parts.is_empty(), parts, ..Piece::simple("", claims) })
    }

    pub fn plain(&self, text: impl Into<String>, claims: Claims) -> Piece {
        Piece::simple(text, claims)
    }
}

/// Los hidruros de un solo átomo que no es carbono.
pub fn lonely(z: u8, charge: i32) -> Option<&'static str> {
    Some(match (z, charge) {
        (5, 0) => "borane",
        (5, -1) => "boranuide",
        (14, 0) => "silane",
        (15, 0 | 1) => "phosphane",
        (32, 0) => "germane",
        (50, 0) => "stannane",
        _ => return None,
    })
}

/// Escribe los prefijos por orden alfabético. Devuelve también los localizadores en el orden en que
/// se citan y la profundidad de los paréntesis.
pub fn compose(
    parts: &[(Label, Rc<Piece>)],
    located: impl Fn(&Label) -> bool,
) -> (String, Vec<Label>, usize) {
    let mut groups: BTreeMap<(String, &str), (Vec<Label>, &Piece)> = BTreeMap::new();
    for (at, part) in parts {
        let entry = groups.entry((alphabetical(&part.text), &part.text)).or_insert((Vec::new(), part));
        entry.0.push(at.clone());
    }
    let (mut text, mut cited, mut depth) = (String::new(), Vec::new(), 0);
    // «Bromoclorometano»: entre halógenos no hay a quién confundir.
    let halogens =
        parts.iter().all(|(_, part)| matches!(&*part.text, "fluoro" | "chloro" | "bromo" | "iodo"));
    for (index, (labels, part)) in groups.values_mut().enumerate() {
        labels.sort();
        let shown = labels.iter().all(&located);
        // Sin localizadores, el segundo se encierra para que no parezca puesto en el primero.
        let many = labels.len();
        // «Di» delante de un isótopo tampoco se entiende.
        let doubtful = misread(&part.text) || part.text.starts_with('(');
        let apart = !part.compound && ((!shown && index > 0 && !halogens) || (many > 1 && doubtful));
        let (body, inner) = if apart { (enclosed(&part.text, part.depth), 1) } else { part.cited() };
        depth = depth.max(inner);
        let body = match (part.compound || (apart && doubtful), many) {
            (_, 1) => body,
            (true, _) => format!("{}{body}", times_complex(many)),
            (false, _) if body.starts_with("tert-") => format!("{}-{body}", times(many)),
            (false, _) => format!("{}{body}", times(many)),
        };
        let one = if shown { format!("{}-{body}", listed(labels)) } else { body };
        let dash = shown && !text.is_empty();
        text = if dash { format!("{text}-{one}") } else { format!("{text}{one}") };
        cited.extend(labels.iter().cloned());
    }
    (text, cited, depth)
}

/// El hidrógeno indicado y los «hidro», delante de la raíz: «2,3-dihidro-1H-». Si se hidrogenan
/// todas las posiciones no hace falta decir cuáles.
fn with_front(stem: String, indicated: &[Label], hydro: &[Label], every: bool) -> String {
    let mut stem = stem;
    if !indicated.is_empty() {
        let at = indicated.iter().map(Label::to_string).collect::<Vec<_>>();
        stem = format!("{}H-{stem}", at.join("H,"));
    }
    if !hydro.is_empty() {
        let word = format!("{}hydro", times(hydro.len()));
        let word = if every { word } else { format!("{}-{word}", listed(hydro)) };
        stem = joined(&word, &stem);
    }
    stem
}

/// Pone las valencias fuera de lo normal: dentro de los localizadores del nombre si los tiene, y
/// delante si no (P-14.1.3).
fn with_lambda(name: &str, lambda: &[(Label, i32)], mono: bool) -> String {
    let power = |bound: i32| match bound {
        4 => "λ⁴".to_owned(),
        5 => "λ⁵".to_owned(),
        6 => "λ⁶".to_owned(),
        other => format!("λ^{other}"),
    };
    if mono {
        return format!("{}-{name}", power(lambda[0].1));
    }
    let own = name.split_once('-').filter(|(at, _)| at.chars().all(|c| c.is_ascii_digit() || c == ','));
    if let Some((own, rest)) = own {
        let numbers: Vec<&str> = own.split(',').collect();
        if lambda.iter().all(|(at, _)| numbers.contains(&at.to_string().as_str())) {
            let written = numbers.iter().map(|number| {
                let found = lambda.iter().find(|(at, _)| at.to_string() == **number);
                format!("{number}{}", found.map(|(_, bound)| power(*bound)).unwrap_or_default())
            });
            return format!("{}-{rest}", written.collect::<Vec<_>>().join(","));
        }
    }
    let written = lambda.iter().map(|(at, bound)| format!("{at}{}", power(*bound)));
    format!("{}-{name}", written.collect::<Vec<_>>().join(","))
}

/// Los subconjuntos de un tamaño, hasta unos miles: hay pocas posiciones y se piden de cuatro en
/// cuatro como mucho.
fn combinations(items: &[usize], size: usize) -> Vec<Vec<usize>> {
    let mut out: Vec<Vec<usize>> = vec![Vec::new()];
    for _ in 0..size {
        let mut next = Vec::new();
        for one in &out {
            let from =
                one.last().map_or(0, |last| items.iter().position(|item| item == last).unwrap_or(0) + 1);
            for item in &items[from..] {
                next.push([&one[..], &[*item]].concat());
            }
        }
        out = next;
    }
    out
}

/// Si los átomos que quedan se pueden emparejar todos con dobles enlaces.
struct Matching {
    atoms: Vec<usize>,
    near: Vec<u64>,
}

impl Matching {
    fn new(builder: &Builder, atoms: &[usize]) -> Matching {
        let near = atoms.iter().map(|a| {
            let bits = atoms.iter().enumerate().filter(|(_, b)| builder.together(*a, **b));
            bits.fold(0u64, |sum, (at, _)| sum | 1 << at)
        });
        Matching { near: near.collect(), atoms: atoms.to_vec() }
    }

    fn perfect(&self, without: &[usize]) -> bool {
        let mut left = 0u64;
        for (at, atom) in self.atoms.iter().enumerate() {
            if !without.contains(atom) {
                left |= 1 << at;
            }
        }
        left.count_ones() % 2 == 0 && self.pair(left)
    }

    /// Empieza siempre por el que menos vecinos tiene: casi nunca hay que volver atrás.
    fn pair(&self, left: u64) -> bool {
        if left == 0 {
            return true;
        }
        let open = (0..self.atoms.len()).filter(|at| left >> at & 1 == 1);
        let Some(first) = open.min_by_key(|at| (self.near[*at] & left).count_ones()) else { return true };
        let mut options = self.near[first] & left;
        while options != 0 {
            let at = options.trailing_zeros();
            options &= options - 1;
            if self.pair(left & !(1 << first) & !(1 << at)) {
                return true;
            }
        }
        false
    }
}
