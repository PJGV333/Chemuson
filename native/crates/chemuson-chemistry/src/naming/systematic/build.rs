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
use chemuson_cpe::hydrides::{length_order, Pool};
use chemuson_cpe::ions::{center, standard, Center, Kind};
use chemuson_cpe::Molecule;

use chemuson_cpe::characteristic::{doubled_by, Doubled, Family, Joined, Swap};

use super::affixes::{words, Ending};
use super::cover::{Claims, Gap, Order, Site, Told};
use super::skeleton::{benzene, chain_frames, endings, endings_after, ring_frames, Frame, Hydride};
use super::words::{
    alphabetical, descriptors, enclosed, joined, listed, misread, paired, suffixed, times, times_complex,
    Label,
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

/// Lo que dice la norma y, si aún empata, los pares tal como se escriben: que no dependa del dibujo.
type PairKey = (usize, Vec<Label>, Vec<Label>, Vec<(Label, Label)>);

/// La búsqueda del mejor reparto de dobles en un sistema.
struct Pairing {
    near: Vec<Vec<usize>>,
    used: Vec<bool>,
    pairs: Vec<(usize, usize)>,
    best: Option<(PairKey, Vec<(usize, usize)>)>,
    found: usize,
}

impl Pairing {
    /// `split` es cuántos de los ya puestos llevan localizador compuesto: con más que el mejor, no se sigue.
    fn walk(
        &mut self,
        builder: &Builder,
        pair: &dyn Fn(usize, usize) -> (Label, Label),
        split: usize,
    ) -> Named<()> {
        if self.found > 1 && self.best.as_ref().is_some_and(|(best, _)| split > best.0) {
            return Ok(());
        }
        builder.spend(1)?;
        // El que tenga menos con quién: si alguno se ha quedado solo, por aquí no hay reparto.
        let free = |one: &Self, at: usize| one.near[at].iter().filter(|other| !one.used[**other]).count();
        let next = (0..self.used.len()).filter(|at| !self.used[*at]).min_by_key(|at| free(self, *at));
        let Some(first) = next else {
            self.found += 1;
            let mut named: Vec<(Label, Label)> = self.pairs.iter().map(|(a, b)| pair(*a, *b)).collect();
            let mut lows: Vec<Label> = named.iter().map(|(low, _)| low.clone()).collect();
            let mut all = lows.clone();
            all.extend(named.iter().filter(|(low, high)| !low.next_is(high)).map(|(_, high)| high.clone()));
            lows.sort();
            all.sort();
            named.sort();
            let key = (split, lows, all, named);
            if self.best.as_ref().is_none_or(|(best, _)| key < *best) {
                self.best = Some((key, self.pairs.clone()));
            }
            return Ok(());
        };
        self.used[first] = true;
        for other in self.near[first].clone() {
            if self.used[other] {
                continue;
            }
            let (low, high) = pair(first, other);
            self.used[other] = true;
            self.pairs.push((first, other));
            self.walk(builder, pair, split + usize::from(!low.next_is(&high)))?;
            self.pairs.pop();
            self.used[other] = false;
        }
        self.used[first] = false;
        Ok(())
    }
}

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
    /// El texto con cada descriptor una vez, si el nombre los repite por copias: «(2S,2'S)-».
    pub once: Option<String>,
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
            once: None,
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

    /// Los descriptores que un trozo se apunta y no escribe, o escribe cambiados: se leen en su texto y
    /// se ponen al lado de los que la molécula declara. Lo repetido va una vez: «bis[(1R)-1-cloroetil]».
    pub fn unwritten(&self, letters: &BTreeMap<Site, String>, gaps: &mut Vec<Gap>) {
        let inside: BTreeSet<&str> = self.parts.iter().map(|(_, part)| part.text.as_str()).collect();
        let mut expected: Vec<char> = inside.into_iter().flat_map(descriptors).collect();
        let own = self.claims.sites.iter().filter_map(|site| letters.get(site));
        expected.extend(own.filter_map(|letter| letter.chars().last()));
        expected.sort_unstable();
        if descriptors(self.once.as_ref().unwrap_or(&self.text)) != expected {
            gaps.extend(self.claims.sites.first().map(|site| Gap::Configuration(*site)));
        }
        self.parts.iter().for_each(|(_, part)| part.unwritten(letters, gaps));
    }

    /// Si es un sustituyente compuesto y no sólo uno que pide paréntesis: lleva prefijos, aunque sean
    /// «hidro».
    pub fn is_substituted(&self) -> bool {
        let hydro = self.text.match_indices("hydro").any(|(at, _)| {
            let after = &self.text[at + 5..];
            !after.starts_with("xy") && !after.starts_with("per")
        });
        !self.parts.is_empty() || hydro
    }

    pub fn is_alternative(&self) -> bool {
        self.alternative || self.parts.iter().any(|(_, part)| part.is_alternative())
    }
}

/// Un isótopo, antes el de mayor número atómico y luego el de mayor masa.
type Heavier = (Reverse<u8>, Reverse<i32>, Label);

/// Por qué se elige una numeración o un progenitor: P-14.4 y P-45, en su orden. Menor es mejor. El
/// texto va al final para que un empate no dependa de cómo se dibujó la molécula.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Key {
    /// Los centros con carga o radical, todos, y luego los de la clase que manda: P-73.5.2, P-75.2.
    indicated: Vec<Label>,
    ions: (Vec<Label>, Vec<Label>),
    tail: Vec<Label>,
    /// Los dobles de un nombre de von Baeyer: cuántos localizadores compuestos, los más bajos y, al final,
    /// todos con los de entre paréntesis (P-31.1.4.2, P-31.1.4.3).
    compounds: usize,
    unsaturated: Vec<Label>,
    doubles: Vec<Label>,
    ends: Vec<Label>,
    /// La unión de un nombre multiplicativo va por delante de los prefijos (P-15.3.2.4.2).
    joint: Vec<Label>,
    /// Cuántos, y dónde. El número de una N sólo cuenta si lo demás empata: «N4,2-dimetil», y no
    /// «N2,4-» (P-62.2.4.1.2).
    prefixes: (Reverse<usize>, Vec<Label>, Vec<Label>),
    /// En el orden en que se citan: P-14.4 (g) y P-45.2.3.
    cited: Vec<Label>,
    /// Los átomos con valencia fuera de lo normal, y antes el de más: P-14.4 (h).
    lambda: Vec<(Label, Reverse<i32>)>,
    /// Los isótopos, todos juntos y luego por número atómico y por masa: P-82.5.2.
    isotopes: (Vec<Label>, Vec<Heavier>),
    /// Las letras del nombre, sin nada más (P-45.5).
    letters: String,
    /// `true` para E, S, P y s, que ceden el localizador bajo a Z, R, M y r: P-14.4 (j).
    configuration: Vec<(Option<Label>, bool)>,
    pub text: String,
}

impl Key {
    /// La primera regla por la que ésta va delante de `other`, y qué dice.
    pub fn before(&self, other: &Key) -> Option<(&'static str, &'static str)> {
        let told: [(bool, &str, &str); 15] = [
            (self.indicated != other.indicated, "P-14.4(b)", "hidrógeno indicado más bajo"),
            (self.ions != other.ions, "P-73.5.2, P-75.2", "centros iónicos o radicales más bajos"),
            (self.tail != other.tail, "P-14.4(c)", "sufijos o valencias libres más bajos"),
            (self.compounds != other.compounds, "P-31.1.4.2", "menos localizadores compuestos"),
            (self.unsaturated != other.unsaturated, "P-14.4(e)(i)", "insaturaciones más bajas"),
            (self.doubles != other.doubles, "P-14.4(e)(ii)", "dobles enlaces más bajos"),
            (self.ends != other.ends, "P-31.1.4.3", "localizadores entre paréntesis más bajos"),
            (self.joint != other.joint, "P-15.3.2.4.2", "unión multiplicativa más baja"),
            (self.prefixes.0 != other.prefixes.0, "P-45.2.1", "más sustituyentes citados como prefijos"),
            (self.prefixes != other.prefixes, "P-14.4(f), P-45.2.2", "prefijos más bajos en conjunto"),
            (self.cited != other.cited, "P-14.4(g), P-45.2.3", "más bajo el que se cita primero"),
            (self.lambda != other.lambda, "P-14.4(h), P-45.3", "valencia fuera de lo normal más baja"),
            (self.isotopes != other.isotopes, "P-82.5.2, P-45.4", "isótopos más bajos"),
            (self.letters != other.letters, "P-45.5", "va antes en orden alfabético"),
            (self.configuration != other.configuration, "P-14.4(j), P-45.6", "Z, R, M o r más bajo"),
        ];
        told.into_iter().find(|one| one.0).map(|one| (one.1, one.2))
    }

    /// El nitrógeno de un óxido cuenta como los demás centros: cuanto más bajo, mejor.
    pub fn oxide(&mut self, at: Label, text: &str) {
        self.ions = (vec![at.clone()], vec![at]);
        self.text = text.to_owned();
    }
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
    /// Los átomos del esqueleto cuya carga ya dice la palabra: el carbono de «-oilio».
    pub quiet: Vec<usize>,
    /// Si escribe la configuración del doble que lleva a la terminación.
    pub cites: bool,
    /// Los de esas uniones que, aun así, escribe otro: el trozo de al lado o el progenitor.
    pub silent: Vec<(usize, usize)>,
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
            quiet: Vec::new(),
            cites: false,
            silent: Vec::new(),
            on_benzene: None,
        }
    }
}

/// El trabajo que se permite. Cada esqueleto cuesta por su tamaño, así que mide tiempo de verdad y da lo
/// mismo en cualquier máquina: agotarlo nunca cambia un nombre, sólo deja de haberlo.
const STEPS: usize = 3_000_000;

/// Los localizadores que toma cada átomo de un sistema en todas las numeraciones de su hidruro: los que
/// toman los mismos son la misma posición.
/// De cada átomo, su clase: los que pueden llevar los mismos localizadores tienen la misma.
type Kinds = HashMap<usize, usize>;

type Memo = RefCell<HashMap<(usize, usize, bool), Named<Rc<Piece>>>>;

pub struct Builder<'a> {
    pub m: &'a Molecule,
    /// Los descriptores que hay que decir.
    pub letters: BTreeMap<Site, String>,
    /// Los carbonos que pueden ser de la cadena de un sustituyente.
    free: Vec<bool>,
    /// Los que pueden ser de una cadena con heteroátomos.
    pub pool: Pool,
    systems: Vec<Vec<usize>>,
    frames: RefCell<HashMap<usize, Rc<Vec<Frame>>>>,
    kinds: RefCell<HashMap<usize, Rc<Kinds>>>,
    memo: Memo,
    /// Las uniones que se están nombrando como de un progenitor repetido.
    pub links: RefCell<BTreeSet<(usize, usize)>>,
    steps: Cell<usize>,
    /// Si alguna búsqueda se dejó a medias sin que falte nada en el nombre: puede no ser el preferido.
    pub cut: Cell<bool>,
    /// Si quien lo pidió ya no lo quiere.
    pub stop: &'a dyn Fn() -> bool,
    /// Si además del nombre se quiere saber por qué no es otro.
    pub explain: bool,
}

/// Lo que se dice de los dobles de un esqueleto.
#[derive(Default)]
pub struct Bonds {
    pub stem: String,
    pub indicated: Vec<Label>,
    pub added: Vec<Label>,
    pub unsaturated: Vec<Label>,
    pub doubles: Vec<Label>,
    /// Los hidrógenos que le faltan al hidruro: «didehidro».
    pub removed: Vec<Label>,
    /// Sus dobles y triples, si van en la terminación.
    pub multiple: Vec<(Label, Label, i32)>,
    /// Los átomos a los que les toca un doble compartido.
    pub shared: Vec<usize>,
    /// Si el nombre dice dónde están sus dobles.
    pub located: bool,
    /// Los enlaces con orden dicho; los demás del esqueleto son sencillos.
    pub orders: Vec<(usize, usize, Order)>,
}

impl<'a> Builder<'a> {
    pub fn new(
        m: &'a Molecule,
        found: &[Characteristic],
        letters: BTreeMap<Site, String>,
        stop: &'a dyn Fn() -> bool,
    ) -> Builder<'a> {
        Builder {
            m,
            letters,
            free: chain_carbons(m, found, &[]),
            pool: Pool::new(m, found, &[]),
            systems: chemuson_cpe::characteristic::ring_systems(m).into_iter().map(|one| one.atoms).collect(),
            frames: RefCell::default(),
            kinds: RefCell::default(),
            memo: RefCell::default(),
            links: RefCell::default(),
            steps: Cell::new(0),
            cut: Cell::new(false),
            stop,
            explain: false,
        }
    }

    fn spend(&self, steps: usize) -> Named<()> {
        self.steps.set(self.steps.get() + steps);
        if self.steps.get() > STEPS || (self.stop)() {
            Err(Fail::Limit)
        } else {
            Ok(())
        }
    }

    /// Si se acabó el trabajo, o si ya nadie lo espera.
    pub fn spent(&self) -> bool {
        self.spend(0).is_err()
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
        let hidden = |other: usize| self.m.is_drawn_hydrogen(other) || self.m.is_isotopic_hydrogen(other);
        let near = self.m.neighbors(atom).iter().filter(|n| !hidden(n.atom));
        near.map(|n| (n.atom, self.m.order(n.bond))).collect()
    }

    /// Todos sus hidrógenos, isotópicos o no.
    pub fn hydrogens(&self, atom: usize) -> i32 {
        self.m.implicit_hydrogens(atom) + self.m.isotopic_hydrogens(atom).len() as i32
    }

    /// Los demás, visto desde un vecino.
    pub fn others(&self, atom: usize, from: usize) -> Vec<(usize, i32)> {
        self.links(atom).into_iter().filter(|(other, _)| *other != from).collect()
    }

    pub fn order(&self, a: usize, b: usize) -> i32 {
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

    pub fn sets_double(&self, atom: usize, inside: &[usize]) -> bool {
        self.links(atom).iter().any(|(other, order)| *order == 2 && inside.contains(other))
    }

    /// Las numeraciones de un sistema de anillos entero.
    pub fn system_frames(&self, system: usize) -> Rc<Vec<Frame>> {
        if let Some(known) = self.frames.borrow().get(&system) {
            return known.clone();
        }
        let atoms = &self.systems[system];
        let mut frames = ring_frames(self.m, atoms, self.stop).unwrap_or_else(|| {
            // No se sabe cómo se llama: que no parezca que no tiene nombre.
            self.steps.set(STEPS + 1);
            Vec::new()
        });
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

    /// Si estas posiciones de un sistema de anillos son todas la misma.
    pub fn same_kind(&self, frame: &Frame, places: &[usize]) -> bool {
        let Some(system) = places.first().and_then(|atom| self.system_of(*atom)) else { return false };
        if self.systems[system].len() != frame.atoms.len() {
            return false;
        }
        let known = self.kinds.borrow().get(&system).cloned();
        let kinds = known.unwrap_or_else(|| {
            let frames = self.system_frames(system);
            let mut held: BTreeMap<usize, BTreeSet<&Label>> = BTreeMap::new();
            for (atom, label) in frames.iter().flat_map(|frame| &frame.atoms) {
                held.entry(*atom).or_default().insert(label);
            }
            let mut classes: BTreeMap<BTreeSet<&Label>, usize> = BTreeMap::new();
            let class = |(atom, labels)| {
                let next = classes.len();
                (atom, *classes.entry(labels).or_insert(next))
            };
            let kinds: Rc<Kinds> = Rc::new(held.into_iter().map(class).collect());
            self.kinds.borrow_mut().insert(system, kinds.clone());
            kinds
        });
        places.windows(2).all(|pair| kinds.get(&pair[0]) == kinds.get(&pair[1]))
    }

    pub fn system_atoms(&self, system: usize) -> &[usize] {
        &self.systems[system]
    }

    // ── Los dobles enlaces ─────────────────────────────────────────────

    fn unsaturation(&self, frame: &Frame, tail: &Tail, alone: bool) -> Named<Bonds> {
        match &frame.hydride {
            Hydride::Endings { before, length } => self.with_endings(frame, before, *length, alone),
            Hydride::Mancude { name, saturated } => {
                self.with_hydro(frame, tail, name, saturated.as_deref(), None).map(|(bonds, _)| bonds)
            }
            Hydride::Spiro { parts, atoms } => self.with_spiro(tail, parts, atoms),
            Hydride::Assembly { parts, links } => self.with_assembly(tail, parts, links),
            Hydride::Whole { name } => Ok(Bonds { stem: (*name).to_owned(), ..self.bare(frame) }),
        }
    }

    /// Varios sistemas en fila: cada uno con su nombre, y lo que haya que añadir de todos —hidrógenos,
    /// heteroátomos por reemplazo y dobles de los que no son mancudos—, fuera del corchete (P-24.3 a P-24.6).
    fn with_spiro(&self, tail: &Tail, parts: &[Frame], atoms: &[usize]) -> Named<Bonds> {
        let mut whole = Bonds::default();
        let (mut names, mut hydro, mut multiple, mut replaced) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for (primes, part) in parts.iter().enumerate() {
            let own = Tail { at: tail.at.iter().copied().filter(|a| part.has(*a)).collect(), ..tail.clone() };
            let shift = |labels: Vec<Label>| -> Vec<Label> {
                labels.into_iter().map(|label| label.prime(primes)).collect()
            };
            let (one, added) = match &part.hydride {
                Hydride::Mancude { name, saturated } => {
                    let found = self.with_hydro(part, &own, name, saturated.as_deref(), Some(atoms))?;
                    names.push(found.0.stem.clone());
                    found
                }
                Hydride::Endings { before, length } => {
                    names.push(endings(before, *length, &[], true));
                    // En los de hidrocarburo, los heteroátomos van por reemplazo.
                    let previous = &parts[primes.saturating_sub(1)];
                    let own = |atom: usize| primes == 0 || !previous.has(atom);
                    for (atom, label) in part.atoms.iter().filter(|(a, _)| self.z(*a) != 6 && own(*a)) {
                        replaced.push((self.z(*atom), label.clone().prime(primes), self.nonstandard(*atom)));
                    }
                    (self.with_endings(part, before, *length, false)?, Vec::new())
                }
                _ => return Err(Fail::Unsupported("un espirano dentro de otro")),
            };
            hydro.extend(shift(added));
            multiple.extend(
                one.multiple.iter().map(|(low, high, order)| {
                    (low.clone().prime(primes), high.clone().prime(primes), *order)
                }),
            );
            whole.indicated.extend(shift(one.indicated));
            whole.removed.extend(shift(one.removed));
            whole.added.extend(shift(one.added));
            whole.unsaturated.extend(shift(one.unsaturated));
            whole.doubles.extend(shift(one.doubles));
            whole.shared.extend(one.shared);
            whole.orders.extend(one.orders);
        }
        // Dónde está cada átomo que une, en los dos sistemas.
        let at = |part: usize, atom: usize| parts[part].label(atom).cloned().unwrap_or_default().prime(part);
        let links: Vec<[Label; 2]> =
            atoms.iter().enumerate().map(|(link, atom)| [at(link, *atom), at(link + 1, *atom)]).collect();
        let same = names.iter().all(|name| *name == names[0]);
        let order = |name: &str| super::spiro::cited(name);
        let (first, last) = (order(&names[0]), order(&names[names.len() - 1]));
        let wrong = if same {
            links.len() == 1 && links[0][1].clone().unprimed() < links[0][0]
        } else {
            first > last
        };
        if wrong {
            return Err(Fail::Unsupported("un espirano citado al revés"));
        }
        // El átomo que une puede tener más enlaces de los suyos (P-24.8).
        let lambda: Vec<(Label, i32)> = atoms
            .iter()
            .zip(&links)
            .filter(|(atom, _)| {
                !replaced.iter().any(|(_, label, _)| {
                    parts.iter().enumerate().any(|(primes, part)| {
                        part.label(**atom).is_some_and(|one| one.clone().prime(primes) == *label)
                    })
                })
            })
            .filter_map(|(atom, link)| {
                // Con el número más bajo de los dos que tiene.
                let at = link.iter().min_by_key(|at| at.value())?;
                Some((at.clone(), self.nonstandard(*atom)?))
            })
            .collect();
        let power = |label: &Label| {
            lambda
                .iter()
                .find(|(at, _)| at == label)
                .map_or(label.to_string(), |(at, bound)| lambda_at(at, *bound))
        };
        let count = match links.len() {
            1 => String::new(),
            count => times(count),
        };
        let mut stem = if same {
            let links: Vec<String> = links.iter().map(|[one, two]| format!("{},{two}", power(one))).collect();
            let word = if parts.len() == 2 {
                "spirobi".to_owned()
            } else {
                format!("{count}spiro{}", ["ter", "quater", "quinque"][(parts.len() - 3).min(2)])
            };
            format!("{}-{word}[{}]", links.join(":"), super::fusion::boxed(&names[0]))
        } else {
            let mut inside = super::fusion::boxed(&names[0]);
            for (link, name) in links.iter().zip(&names[1..]) {
                inside.push_str(&format!("-{},{}-{}", link[0], link[1], super::fusion::boxed(name)));
            }
            let front: Vec<String> = lambda.iter().map(|(at, bound)| lambda_at(at, *bound)).collect();
            let front = if front.is_empty() { String::new() } else { format!("{}-", front.join(",")) };
            format!("{front}{count}spiro[{inside}]")
        };
        multiple.sort();
        stem = endings_after(&stem, &multiple);
        // «3-tiaespiro[…]», «7-oxa-2,3':7',7''-dispiroter[…]».
        stem = with_replaced(stem, &replaced);
        for list in [&mut whole.indicated, &mut whole.added, &mut whole.unsaturated, &mut whole.doubles] {
            list.sort();
        }
        hydro.sort();
        stem = with_removed(with_front(stem, &whole.indicated, &hydro, false), &mut whole.removed);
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

    /// `alone` si el esqueleto no lleva nada puesto: entonces «propeno» y «ciclohexeno» no dicen dónde
    /// está su único doble (P-14.3.4.2 d).
    pub fn with_endings(&self, frame: &Frame, before: &str, length: usize, alone: bool) -> Named<Bonds> {
        let mut multiple: Vec<(usize, usize, i32)> = Vec::new();
        for (at, (a, _)) in frame.atoms.iter().enumerate() {
            for (b, order) in self.links(*a) {
                if order > 1 && frame.atoms[at + 1..].iter().any(|(one, _)| *one == b) {
                    multiple.push((*a, b, order));
                }
            }
        }
        let label = |atom: usize| frame.label(atom).cloned().unwrap_or_default();
        // El último y el primero de un anillo: su doble se cita con el número alto.
        let around = before.ends_with("cyclo") && length > 2;
        let pair = |a: usize, b: usize| {
            let (one, two) = (label(a), label(b));
            let (low, high) = if one < two { (one, two) } else { (two, one) };
            if around && low.is_one() && high == Label::new(length) {
                (high, Label::new(length + 1))
            } else {
                (low, high)
            }
        };
        // Un anillo aromático dentro de un nombre con «eno» tiene más de un reparto de los mismos
        // dobles: se escribe el que manda la norma, y no el que traiga el dibujo.
        let mut doubled: Vec<usize> =
            multiple.iter().filter(|(_, _, order)| *order == 2).flat_map(|(a, b, _)| [*a, *b]).collect();
        doubled.sort_by_key(|atom| label(*atom));
        let mut shared = Vec::new();
        if frame.ring && doubled.len() >= 4 {
            for system in self.conjugated_systems(&doubled) {
                if let Some(pairs) = self.lowest_pairs(&system, &pair)? {
                    multiple.retain(|(a, _, order)| *order != 2 || !system.contains(a));
                    multiple.extend(pairs.into_iter().map(|(a, b)| (a, b, 2)));
                    shared.extend(system);
                }
            }
        }
        let mut written: Vec<(Label, Label, i32)> = multiple
            .iter()
            .map(|(a, b, order)| (pair(*a, *b), *order))
            .map(|((a, b), o)| (a, b, o))
            .collect();
        written.sort();
        let carbon = frame.atoms.iter().all(|(atom, _)| self.z(*atom) == 6);
        let simple = (before.is_empty() && length == 3) || (before == "cyclo" && carbon);
        let implied = (!frame.ring && frame.atoms.len() < 3) || (alone && written.len() == 1 && simple);
        let orders = if shared.is_empty() {
            multiple.iter().map(|(a, b, order)| (*a, *b, Order::Of(*order))).collect()
        } else {
            let mut orders = self.conjugated(frame, &shared);
            let own = |a: &usize, order: i32| order == 2 && shared.contains(a);
            let fixed = multiple.iter().filter(|(a, _, order)| !own(a, *order));
            orders.extend(fixed.map(|(a, b, order)| (*a, *b, Order::Of(*order))));
            orders
        };
        Ok(Bonds {
            stem: endings(before, length, &written, !implied),
            located: !implied && !written.is_empty(),
            unsaturated: written.iter().map(|(low, _, _)| low.clone()).collect(),
            multiple: written.clone(),
            doubles: written.iter().filter(|(_, _, o)| *o == 2).map(|(low, _, _)| low.clone()).collect(),
            shared,
            orders,
            ..Bonds::default()
        })
    }

    /// Con quién puede compartir un doble cada uno de estos átomos.
    fn partners(&self, atoms: &[usize]) -> Vec<Vec<usize>> {
        // Un benceno se describe con sus tres dobles (P-31.1.4.2, 1): no se reparten con lo de fuera,
        // aunque un macrociclo conjugado entero lo permita. Uno fusionado a otro de cinco o seis sí.
        let rings = &self.m.rings().rings;
        let whole = |ring: &[usize]| {
            let order =
                |at: usize| self.m.bond_between(ring[at], ring[(at + 1) % 6]).map(|b| self.m.order(b));
            ring.len() == 6 && (0..6).filter(|at| order(*at) == Some(2)).count() == 3
        };
        let alone = |ring: &[usize]| {
            let shares = |other: &[usize]| other.iter().filter(|atom| ring.contains(atom)).count();
            rings.iter().all(|other| other.atoms.len() > 6 || other.atoms == ring || shares(&other.atoms) < 2)
        };
        let benzenes: Vec<&[usize]> =
            rings.iter().map(|ring| &ring.atoms[..]).filter(|ring| whole(ring) && alone(ring)).collect();
        let crosses = |a: usize, b: usize| benzenes.iter().any(|ring| ring.contains(&a) != ring.contains(&b));
        let fits = |a: usize, b: usize| a != b && self.together(a, b) && !self.parts(a, b) && !crosses(a, b);
        let near = |a: &usize| (0..atoms.len()).filter(|b| fits(*a, atoms[*b])).collect();
        atoms.iter().map(near).collect()
    }

    /// Los átomos con dobles, por sistemas: lo que se reparta en uno no cambia nada en otro.
    fn conjugated_systems(&self, atoms: &[usize]) -> Vec<Vec<usize>> {
        let near = self.partners(atoms);
        let mut seen = vec![false; atoms.len()];
        let mut out = Vec::new();
        for start in 0..atoms.len() {
            if std::mem::replace(&mut seen[start], true) {
                continue;
            }
            let (mut system, mut at) = (vec![start], 0);
            while at < system.len() {
                for next in &near[system[at]] {
                    if !std::mem::replace(&mut seen[*next], true) {
                        system.push(*next);
                    }
                }
                at += 1;
            }
            system.sort_unstable();
            out.push(system.into_iter().map(|at| atoms[at]).collect());
        }
        out
    }

    /// El reparto de los dobles de un sistema que se escribe, si hay más de uno: el de menos
    /// localizadores compuestos, «1(15)»; luego, los más bajos sin mirar los paréntesis, y luego todos
    /// (P-31.1.4.2).
    fn lowest_pairs(
        &self,
        atoms: &[usize],
        pair: &dyn Fn(usize, usize) -> (Label, Label),
    ) -> Named<Option<Vec<(usize, usize)>>> {
        let mut search = Pairing {
            near: self.partners(atoms),
            used: vec![false; atoms.len()],
            pairs: Vec::new(),
            best: None,
            found: 0,
        };
        let pair = |a: usize, b: usize| pair(atoms[a], atoms[b]);
        search.walk(self, &pair, 0)?;
        let several = search.found > 1;
        let best = search.best.filter(|_| several).map(|(_, pairs)| pairs);
        Ok(best.map(|pairs| pairs.into_iter().map(|(a, b)| (atoms[a], atoms[b])).collect()))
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
    pub fn together(&self, a: usize, b: usize) -> bool {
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
        // La carga y el radical se dicen con la terminación: lo que cuenta es su hidruro.
        let double = self.links(atom).iter().any(|(b, order)| *order > 1 && self.together(atom, *b));
        let bonds = match (center(self.m, atom), self.nonstandard(atom)) {
            (Some(Center { lambda: Some(_), valence, .. }), _) => valence,
            (Some(Center { kind: Kind::Ium | Kind::Uide, valence, .. }), _) if double => valence,
            (_, Some(bound)) => bound,
            _ => standard(self.z(atom)).unwrap_or(0),
        };
        (degree as i32) < bonds
    }

    /// El hidrógeno indicado, el añadido y los «hidro» (P-14.7, P-31.1.4).
    ///
    /// Del dibujo se toman las posiciones que no llevan doble en el anillo, y se reparten: las que el
    /// hidruro necesita de por sí, las que la terminación se lleva con su hidrógeno añadido, y las
    /// demás, que son pares de «hidro».
    ///
    /// `spiro` es el átomo que comparte con otro sistema: no lleva doble ni hidrógeno, y no se dice.
    /// Entonces el hidrógeno indicado y los «hidro» no van en la raíz, y se devuelven aparte.
    pub fn with_hydro(
        &self,
        frame: &Frame,
        tail: &Tail,
        name: &str,
        saturated: Option<&str>,
        spiro: Option<&[usize]>,
    ) -> Named<(Bonds, Vec<Label>)> {
        let (apart, spiro) = (spiro.is_some(), spiro.unwrap_or_default());
        const WHY: Fail =
            Fail::Unsupported("un sistema de anillos con dobles que este motor no sabe repartir");
        let fixed = &frame.fixed;
        let atoms: Vec<usize> =
            frame.atoms.iter().map(|(atom, _)| *atom).filter(|atom| !fixed.atoms.contains(atom)).collect();
        let label = |atom: usize| frame.label(atom).cloned().unwrap_or_default();
        // Cuántos enlaces de más tiene dentro del anillo: uno es lo normal; dos, que le falta un hidrógeno.
        let more = |atom: usize| -> i32 {
            let links = self.links(atom);
            // El doble de un anillo con un puente encima puede estar dibujado hacia el puente.
            let held = |b: usize| {
                let same = |one: &(usize, usize, Order)| {
                    one.2 == Order::Conjugated && ((one.0, one.1) == (atom, b) || (one.1, one.0) == (atom, b))
                };
                atoms.contains(&b) || fixed.orders.iter().any(same)
            };
            let inside = links.iter().filter(|(b, _)| held(*b) && self.together(atom, *b));
            inside.map(|(_, order)| order - 1).sum()
        };
        let mut shared: Vec<usize> = atoms.iter().copied().filter(|atom| more(*atom) > 0).collect();
        let stripped: Vec<usize> = shared.iter().copied().filter(|atom| more(*atom) > 1).collect();
        let capable: Vec<usize> =
            atoms.iter().copied().filter(|a| !spiro.contains(a) && self.capable(*a, &atoms)).collect();
        let mut lambda = self.lambda(frame);
        lambda.retain(|(at, _)| !spiro.iter().any(|atom| frame.label(*atom) == Some(at)));
        let mono = frame.atoms.len() == 1;
        let named =
            |name: &str| if lambda.is_empty() { name.to_owned() } else { with_lambda(name, &lambda, mono) };
        if capable.len() > 60 {
            return Err(Fail::Unsupported(
                "un sistema fusionado de más de sesenta posiciones, que aquí es el máximo",
            ));
        }
        if shared.iter().any(|atom| !capable.contains(atom)) {
            return Err(WHY);
        }
        let orders = [self.conjugated(frame, &shared), fixed.orders.clone()].concat();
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
        // De ellas, las que la molécula tiene sin doble. Si le faltan hidrógenos, puede faltarle también
        // ése: «1,2-didehidro-1H-perimidina» (P-31.2.4.1).
        chosen.retain(|(out, _)| {
            let lost = out.iter().filter(|atom| !plain.contains(atom)).count();
            lost == 0 || (stripped.len() + lost) % 2 == 0 && !stripped.is_empty()
        });
        let dehydro = |indicated: &[usize], twice: &[usize]| -> Vec<usize> {
            let lost = indicated.iter().copied().filter(|atom| !plain.contains(atom));
            stripped.iter().copied().chain(lost).chain(twice.iter().copied()).collect()
        };
        // Un carbono de fusión con la terminación puesta tampoco tiene doble: «naftalen-4a(2H)-amina».
        let mut pulled: Vec<usize> =
            tail.at.iter().copied().filter(|atom| tail.pulls || label(*atom).is_fusion()).collect();
        // Un centro al que no le queda nada fuera del anillo es como una «-ona»: «piridin-1(2H)-uro».
        pulled.extend(plain.iter().copied().filter(|atom| {
            let bare = self.hydrogens(*atom) == 0 && self.links(*atom).iter().all(|(o, _)| frame.has(*o));
            bare && center(self.m, *atom)
                .is_some_and(|c| c.lambda.is_none() && c.kind != Kind::Ium && c.kind != Kind::Uide)
        }));
        // «1,1-diona»: dos veces en el mismo átomo, y es uno.
        pulled.sort_unstable();
        pulled.dedup();
        let mut options = Vec::new();
        // Una posición puede ganar un hidrógeno y perder otro: «2,3-didehidro-1,2-dihidronaftaleno» es el
        // aleno de ese anillo (P-31.2.1). Sólo si sin eso no hay manera.
        let busy: Vec<usize> = shared.iter().copied().filter(|atom| !stripped.contains(atom)).collect();
        let twices = (0..=if stripped.is_empty() { 0 } else { 2 }).map(|size| combinations(&busy, size));
        let mut tried = None;
        for (size, twice) in
            twices.enumerate().flat_map(|(size, all)| all.into_iter().map(move |t| (size, t)))
        {
            if !options.is_empty() && tried != Some(size) {
                break;
            }
            tried = Some(size);
            self.spend(0)?;
            for (indicated, _) in &chosen {
                if dehydro(indicated, &twice).len() % 2 != 0
                    || indicated.iter().any(|atom| twice.contains(atom))
                {
                    continue;
                }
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
                            let rest = left.iter().filter(|atom| !added.contains(atom)).chain(&twice);
                            let rest: Vec<usize> = rest.copied().collect();
                            if !twice.is_empty() && rest.len() % 2 != 0 {
                                continue;
                            }
                            let lost = at(&dehydro(indicated, &twice));
                            options.push((size, lost, at(indicated), at(&added), at(&rest)));
                        }
                    }
                    if found {
                        break;
                    }
                }
            }
        }
        // P-58.2.3.1. Si los indicados dan para todos los grupos, van donde ellos, y los que sobren, en lo
        // más bajo que no sea de fusión: «2,3,7,8-tetrahidro-4H,6H-benzodipirano-4,6-diona». Si no dan, uno
        // va en lo más bajo, los otros donde menos haga falta añadir, y lo que falta se añade:
        // «1H-isoindol-1,3(2H)-diona», «2H,5H-benzodipiran-5,6(6aH)-diona».
        // También cuenta el carbono que lleva dos grupos, que no tiene doble ni hidrógeno.
        let double = |atom: &usize| tail.at.iter().filter(|one| *one == atom).count() > 1;
        let twos = capable.iter().filter(|atom| double(atom) && !pulled.contains(atom));
        let groups: Vec<Label> = pulled
            .iter()
            .filter(|atom| capable.contains(atom))
            .chain(twos)
            .map(|atom| label(*atom))
            .collect();
        let held = |at: &[Label]| groups.iter().filter(|one| at.contains(one)).count();
        let all = options.iter().any(|one| held(&one.2) == groups.len());
        let inner = |at: &[Label]| at.iter().filter(|one| one.is_fusion() && !groups.contains(one)).count();
        let several = groups.len() > 1;
        let place = |added: usize, at: &[Label]| {
            let fits = held(at) == groups.len();
            let first = if all { None } else { at.iter().find(|one| !one.is_fusion()).cloned() };
            (all && !fits, inner(at), first, added, at.to_vec())
        };
        let (_, mut removed, indicated, added, hydro) = options
            .into_iter()
            .min_by(|a, b| {
                let (one, two) = ((&a.1, place(a.0, &a.2)), (&b.1, place(b.0, &b.2)));
                if several || all {
                    (one, a).cmp(&(two, b))
                } else {
                    (a.0, one, a).cmp(&(b.0, two, b))
                }
            })
            .ok_or(WHY)?;
        let stem = if apart {
            named(name)
        } else {
            // Sin ningún doble que quede no hay nada que distinguir: «octahidro-1H-indol».
            let bridged =
                atoms.iter().any(|a| label(*a).is_fusion() && self.z(*a) == 6 && !capable.contains(a));
            let every = shared.is_empty() && stripped.is_empty() && !bridged;
            with_removed(with_front(named(name), &indicated, &hydro, every), &mut removed)
        };
        shared.extend(stripped);
        shared.extend(&fixed.shared);
        let mut unsaturated = [hydro.clone(), added.clone(), removed.clone()].concat();
        unsaturated.sort();
        let located = !unsaturated.is_empty() || !indicated.is_empty();
        Ok((
            Bonds {
                stem,
                indicated,
                added,
                unsaturated,
                doubles: Vec::new(),
                removed,
                multiple: Vec::new(),
                shared,
                orders,
                located,
            },
            hydro,
        ))
    }

    /// Los átomos del esqueleto con más enlaces de los suyos: «1λ⁶».
    fn lambda(&self, frame: &Frame) -> Vec<(Label, i32)> {
        let all = frame.atoms.iter().filter_map(|(atom, at)| Some((at.clone(), self.nonstandard(*atom)?)));
        let mut all: Vec<(Label, i32)> = all.collect();
        all.sort();
        all
    }

    /// El número de enlaces de un átomo, si no es el normal (P-14.1).
    pub fn nonstandard(&self, atom: usize) -> Option<i32> {
        let z = self.z(atom);
        if self.charge(atom) != 0 {
            return center(self.m, atom)?.lambda;
        }
        if !matches!(z, 15..=17 | 33..=35 | 51..=53 | 83) {
            return None;
        }
        let bound = self.links(atom).iter().map(|(_, order)| order).sum::<i32>() + self.hydrogens(atom);
        (bound > Told::new(z).valence).then_some(bound)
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
        self.spend(frame.atoms.len())?;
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
        // Los nitrógenos de la terminación: N si es uno; N1, N4… si son varios.
        let sites: std::collections::BTreeSet<usize> = tail.nitrogens.iter().map(|n| n.at).collect();
        // Con dos en la misma posición, también se dice cuál: «N3-etil-N'3-metilhexano-3,3-diamina».
        let numbered = sites.len() > 1
            || (tail.at.len() > 1
                && frame.atoms.len() > 1
                && tail.locate != Locate::Never
                && !sites.is_empty());
        for (index, nitrogen) in tail.nitrogens.iter().enumerate() {
            let place = label(nitrogen.at);
            let same = |n: &&Nitrogen| n.at == nitrogen.at && n.primes == nitrogen.primes;
            let twins =
                if nitrogen.primes > 0 { 0 } else { tail.nitrogens[..index].iter().filter(same).count() };
            if tail.nitrogens[..index].iter().any(|n| same(&n)) && tail.nitrogens.iter().any(|n| n.primes > 0)
            {
                return Err(Fail::Unsupported("dos amidinas en la misma posición"));
            }
            let at = Label::nitrogen(numbered.then_some(&place), nitrogen.primes.max(twins));
            for (other, _) in self.links(nitrogen.atom) {
                if !frame.has(other) && !tail.skip.contains(&(nitrogen.atom, other)) {
                    parts.push((at.clone(), self.branch(nitrogen.atom, other, false)?));
                }
            }
        }
        let ionic = frame.atoms.iter().any(|(atom, _)| center(self.m, *atom).is_some());
        let bare = parts.is_empty() && tail.word.is_empty() && !ionic && !self.is_marked(frame, tail);
        let bonds = self.unsaturation(frame, tail, bare)?;
        let mut claims = tail.claims.clone();
        // Cargas, valencias fuera de lo normal e isótopos del propio esqueleto.
        let mut ions: Vec<(Kind, Label)> = Vec::new();
        let mut isotopes: Vec<Nuclide> = Vec::new();
        let lambda = self.lambda(frame);
        for (atom, at) in &frame.atoms {
            let seen = self.m.atom(*atom);
            let mut told = match self.told_ion(*atom) {
                Some((told, center)) => {
                    if !tail.quiet.contains(atom) {
                        ions.extend(std::iter::repeat_n((center.kind, at.clone()), center.times));
                    }
                    told
                }
                None if seen.charge == 0 => Told::new(seen.z),
                None => {
                    return Err(Fail::Unsupported(
                        "un átomo del esqueleto con una carga que no se sabe decir",
                    ))
                }
            };
            if let Some((_, bound)) = lambda.iter().find(|(one, _)| one == at && told.charge == 0) {
                told = told.valence(*bound);
            }
            if let Some(mass) = seen.isotope.filter(|mass| *mass != 0) {
                isotopes.push(Nuclide::new(seen.z, &seen.element, mass, at.clone(), true));
                told = told.isotope(Some(mass));
            }
            told.tagged = self.m.isotopic_hydrogens(*atom);
            let many = self.hydrogens(*atom) > 1;
            isotopes.extend(told.tagged.iter().map(|mass| Nuclide::new(1, "H", *mass, at.clone(), many)));
            told.shared = bonds.shared.iter().filter(|one| *one == atom).count() as i32;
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
        // Los de los nitrógenos de la terminación van también delante: «(N-2H2)anilina».
        for nitrogen in &tail.nitrogens {
            let tagged = self.m.isotopic_hydrogens(nitrogen.atom);
            let many = self.hydrogens(nitrogen.atom) > 1;
            let at = Label::nitrogen(numbered.then(|| label(nitrogen.at)).as_ref(), nitrogen.primes);
            isotopes.extend(tagged.iter().map(|mass| Nuclide::new(1, "H", *mass, at.clone(), many)));
            let heavy = self.m.atom(nitrogen.atom).isotope.filter(|mass| *mass != 0);
            let single = (0..self.m.atom_count()).filter(|a| self.z(*a) == 7).count() == 1;
            if let Some((_, told)) = claims.atoms.iter_mut().find(|(atom, _)| *atom == nitrogen.atom) {
                told.tagged = tagged;
                if single && self.letter_word(tail) {
                    told.isotope = heavy;
                    isotopes.extend(heavy.map(|mass| Nuclide::bare(7, "N", mass, false)));
                }
            }
        }
        // La O de un ácido: «ácido (O-2H)acético».
        if tail.at.len() == 1 && tail.word.ends_with("ic acid") {
            let acid =
                claims.atoms.iter_mut().filter(|(atom, told)| told.z == 8 && self.hydrogens(*atom) == 1);
            for (atom, told) in acid {
                told.tagged = self.m.isotopic_hydrogens(*atom);
                let at = Label::lettered("O");
                isotopes
                    .extend(told.tagged.iter().map(|mass| Nuclide::new(1, "H", *mass, at.clone(), false)));
            }
            isotopes.extend(self.both_oxygens(tail.at[0], &mut claims));
        }
        // Y los del átomo del que toma nombre, si es uno solo, pegados a la palabra: «etan(2H)ol».
        let mut tail = tail.clone();
        let center = tail.skip.iter().find(|(place, _)| tail.at == [*place]).map(|(_, center)| *center);
        if let Some(center) = center.filter(|_| tail.locate != Locate::Free && tail.locate != Locate::Never) {
            let spoken = tail.nitrogens.iter().any(|n| n.atom == center);
            if let Some((_, told)) = claims.atoms.iter_mut().find(|(a, _)| *a == center && !spoken) {
                let seen = self.m.atom(center);
                let heavy = seen.isotope.filter(|mass| *mass != 0);
                let tagged = self.m.isotopic_hydrogens(center);
                let mut marks: Vec<Nuclide> =
                    tagged.iter().map(|mass| Nuclide::bare(1, "H", *mass, false)).collect();
                marks.extend(heavy.map(|mass| Nuclide::bare(seen.z, &seen.element, mass, false)));
                (told.isotope, told.tagged) = (heavy, tagged);
                if tail.word.ends_with("carboxylic acid") {
                    marks.extend(self.both_oxygens(center, &mut claims));
                }
                if !marks.is_empty() {
                    tail.word = format!("({}){}", nuclides(marks), tail.word);
                    tail.on_benzene = None;
                }
            }
        }
        let tail = &tail;
        // La raíz.
        let mut stem = bonds.stem.clone();
        if !lambda.is_empty() && !matches!(frame.hydride, Hydride::Mancude { .. } | Hydride::Spiro { .. }) {
            stem = with_lambda(&stem, &lambda, mono);
        }
        let nonstandard = lambda.iter().map(|(at, bound)| (at.clone(), Reverse(*bound))).collect();
        let retained = tail
            .on_benzene
            .filter(|_| frame.is_benzene() && tail.at.len() == 1 && tail.locate != Locate::Free);
        let mut at: Vec<Label> = tail.at.iter().map(|atom| label(*atom)).collect();
        at.sort();
        ions.sort();
        let radical = ions.iter().any(|(kind, _)| kind.is_radical());
        if radical && tail.locate == Locate::Free {
            return Err(Fail::Unsupported("un radical en un sustituyente"));
        }
        let key_ions = {
            let mut all: Vec<Label> = ions.iter().map(|one| one.1.clone()).collect();
            all.sort();
            let last = ions.last().map(|one| one.0);
            let first = ions.iter().filter(|one| Some(one.0) == last).map(|one| one.1.clone()).collect();
            (all, first)
        };
        let marked = !isotopes.is_empty() || !ions.is_empty();
        let mut omit = self.omission(frame, tail, &parts, &bonds, marked);
        let body = match retained {
            Some(word) => word.to_owned(),
            None => {
                if !ions.is_empty() {
                    // Todo ocupado por lo mismo: «pentametilhidracinio», «heptametiltrisilan-2-ilio».
                    let (one, two) = (ions.len() == 1 && tail.word.is_empty(), frame.atoms.len() == 2);
                    let full = frame.atoms.iter().all(|(atom, _)| self.hydrogens(*atom) == 0);
                    let alike = parts.windows(2).all(|pair| pair[0].1.text == pair[1].1.text);
                    let atoms: Vec<usize> = frame.atoms.iter().map(|(atom, _)| *atom).collect();
                    // «Bencenuro», «ciclohexanuro»: todas las posiciones son la misma.
                    let plain = bonds.unsaturated.is_empty() && bonds.indicated.is_empty();
                    let even = parts.is_empty()
                        && frame.ring
                        && plain
                        && !frame.numbered_name()
                        && self.same_kind(frame, &atoms);
                    let silent = one && (two && alike && (parts.is_empty() || full) || even)
                        || two && ions.len() == 2 && parts.is_empty() && full && ions[0].1 != ions[1].1;
                    let kinds = ions.iter().all(|one| one.0 == ions[0].0);
                    let worn = frame.atoms.iter().all(|(_, at)| parts.iter().any(|(on, _)| on == at));
                    let even = two || frame.atoms.iter().all(|(atom, _)| self.z(*atom) == 14);
                    omit.parts |= full && alike && kinds && worn && even && !frame.is_replaced();
                    // Una sola posición donde poner nada: «fenildisulfanilio» (P-14.3.4.6).
                    let open = |atom: usize| {
                        self.hydrogens(atom) > 0 || self.links(atom).iter().any(|(o, _)| !frame.has(*o))
                    };
                    let only = !frame.ring && frame.atoms.iter().filter(|(a, _)| open(*a)).count() == 1;
                    // «Acetilhidracina-1,1-diuro», pero «2,2-dimetilhidracina-1,1-bis(ilio)»: con varios
                    // y un localizador ya escrito se dicen todos.
                    let together = ions.iter().all(|one| one.1 == ions[0].1);
                    let few = ions.len() == 1 || (parts.len() == 1 && together);
                    let only = only && few && !bonds.located;
                    omit.parts |= only;
                    let edge = [0, frame.atoms.len() - 1].iter().any(|i| frame.atoms[*i].1 == ions[0].1);
                    let chalcogens = frame.atoms.iter().all(|(a, _)| matches!(self.z(*a), 8 | 16 | 34 | 52));
                    let silent = silent || (only && edge && ions.len() == 1 && chalcogens);
                    stem = self.charged_stem(frame, tail, &stem, &ions, &bonds, silent);
                }
                self.ended(frame, tail, &stem, &at, &bonds, omit.tail)
            }
        };
        let body = if isotopes.is_empty() {
            body
        } else {
            let unplaced = parts.is_empty() && self.unplaced(frame, tail, &bonds, &isotopes);
            for one in isotopes.iter_mut().filter(|one| !one.at.is_letter()) {
                let only = one.z > 1 && self.sole(frame, tail, one.z);
                one.many = match (mono || only, unplaced) {
                    (true, _) => one.many && one.z == 1,
                    (false, true) => true,
                    _ => one.many && one.z == 1,
                };
                one.shown = !(only || mono || unplaced);
            }
            let marks = format!("({})", nuclides(isotopes.clone()));
            // Detrás de los «hidro» y delante del esqueleto: «2,3-dihidro(1-15N)-1H-indol».
            match body.split_once("hydro") {
                Some((front, rest)) if front.chars().all(|c| !c.is_ascii_uppercase()) => {
                    format!("{front}hydro{}", joined(&marks, rest.trim_start_matches('-')))
                }
                _ => joined(&marks, &body),
            }
        };
        // Los prefijos.
        let (prefix, cited, mut depth) =
            compose(&parts, |at| if at.is_nitrogen() { !omit.nitrogens } else { !omit.parts });
        let mut text = joined(&prefix, &body);
        if frame.atoms.iter().all(|(atom, _)| self.z(*atom) == 8) && parts.len() == 1 && frame.atoms.len() < 3
        {
            if let Some(short) = self.oxyl(&parts[0].1, &text, mono) {
                text = short;
            }
        }
        // La cuenta de las cargas sale de la molécula: que el texto las diga de verdad se mira en el texto.
        let written = |kind: &Kind| match kind {
            Kind::Ium => text.contains("ium"),
            Kind::Ylium => text.contains("yli"),
            Kind::Ide => text.contains("id"),
            Kind::Uide => text.contains("uid"),
            Kind::Yl | Kind::Ylidene | Kind::Ylidyne => text.contains("yl"),
        };
        if !ions.iter().all(|(kind, _)| written(kind)) {
            return Err(Fail::Unsupported("una carga que este motor no sabe escribir en ese esqueleto"));
        }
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
            ions: key_ions,
            indicated: bonds.indicated,
            tail: at,
            compounds: bonds.multiple.iter().filter(|(low, high, _)| !low.next_is(high)).count(),
            unsaturated: bonds.unsaturated,
            doubles: bonds.doubles,
            ends: {
                let split = bonds.multiple.iter().filter(|(low, high, _)| !low.next_is(high));
                let mut all: Vec<Label> = bonds.multiple.iter().map(|(low, _, _)| low.clone()).collect();
                all.extend(split.map(|(_, high, _)| high.clone()));
                all.sort();
                all
            },
            joint: {
                let marked = parts.iter().filter(|(_, part)| part.text == super::multiplied::MARK);
                marked.map(|(at, _)| at.clone()).collect()
            },
            prefixes: (Reverse(parts.len()), plain, lows),
            cited,
            lambda: nonstandard,
            isotopes: {
                let mut all: Vec<Label> = isotopes.iter().map(|one| one.at.clone()).collect();
                all.sort();
                let mut each: Vec<_> =
                    isotopes.iter().map(|one| (Reverse(one.z), Reverse(one.mass), one.at.clone())).collect();
                each.sort();
                (all, each)
            },
            letters: super::words::alphabetical(&text),
            configuration: marks.iter().map(|(at, letter)| (at.clone(), yields(letter))).collect(),
            text: text.clone(),
        };
        // «(13C)metilo» no necesita más paréntesis que los suyos.
        let compound = !parts.is_empty()
            || tail.word.starts_with("sulf")
            || !marks.is_empty()
            || (isotopes.is_empty() || !mono)
                && text.contains(|c: char| c.is_ascii_digit() || matches!(c, '-' | '('));
        let atoms = frame.atoms.clone();
        let alternative = frame.alternative;
        Ok((key, Piece { text, depth, compound, atoms, claims, parts, alternative, once: None }))
    }

    /// Lo que es un átomo con carga o con electrones desapareados, y lo que cuenta su sufijo.
    pub fn told_ion(&self, atom: usize) -> Option<(Told, Center)> {
        let (found, seen) = (center(self.m, atom)?, self.m.atom(atom));
        let base = found.lambda.or(standard(seen.z))?;
        let times = found.times as i32;
        let (valence, charge) = match found.kind {
            Kind::Ium => (base + times, times),
            Kind::Ylium => (base - times, times),
            Kind::Ide => (base - times, -times),
            Kind::Uide => (base + times, -times),
            Kind::Yl => (base - 1, 0),
            Kind::Ylidene => (base - 2, 0),
            Kind::Ylidyne => (base - 3, 0),
        };
        let open = found.kind.is_radical() || (found.kind == Kind::Ylium && seen.z != 6);
        let told = Told { open, ..Told::charged(seen.z, charge).valence(valence) };
        Some((told, found))
    }

    /// «Metoxilo», «(cloroacetil)oxilo», «dimetilaminoxilo», «terc-butilperoxilo» (P-71.3.4, P-73.2.3.3).
    fn oxyl(&self, part: &Piece, text: &str, mono: bool) -> Option<String> {
        // «Dimetilaminóxido» (P-72.2.2.2.2).
        if let Some(amine) = text.strip_suffix("oxidanide").filter(|_| mono && part.text.ends_with("amino")) {
            let amine = if amine.ends_with([')', ']', '}']) { amine.get(1..amine.len() - 1)? } else { amine };
            return Some(format!("{}aminoxide", amine.strip_suffix("amino")?));
        }
        let (long, short) = if mono { ("oxidanyl", "oxyl") } else { ("dioxidanyl", "peroxyl") };
        let front = ["ium", ""].iter().find_map(|end| {
            let front = text.strip_suffix(&format!("{long}{end}"))?;
            Some((front, format!("{short}{end}")))
        });
        let (front, word) = front.filter(|(front, _)| !front.is_empty())?;
        if !mono {
            return Some(format!("{front}{word}"));
        }
        let alkyl =
            ["methyl", "ethyl", "propyl", "butyl", "phenyl"].iter().any(|end| part.text.ends_with(end));
        if alkyl && !part.atoms.is_empty() && part.text.ends_with("yl") {
            return Some(format!("{}{word}", &part.text[..part.text.len() - 2]));
        }
        if let Some(amine) = part.text.strip_suffix("amino") {
            return Some(format!("{amine}amin{word}"));
        }
        Some(format!("{front}{word}"))
    }

    /// La raíz con los sufijos de sus centros, en el orden de P-70.3.3.1.
    fn charged_stem(
        &self,
        frame: &Frame,
        tail: &Tail,
        stem: &str,
        ions: &[(Kind, Label)],
        bonds: &Bonds,
        silent: bool,
    ) -> String {
        let word = |kind: Kind| match kind {
            Kind::Ium => "ium",
            Kind::Ylium => "ylium",
            Kind::Ide => "ide",
            Kind::Uide => "uide",
            Kind::Yl => "yl",
            Kind::Ylidene => "ylidene",
            Kind::Ylidyne => "ylidyne",
        };
        let mono = frame.atoms.len() == 1;
        let (last, ending) = (ions[ions.len() - 1].0, tail.word.is_empty());
        if let ([(kind, at)], true) = (ions, ending) {
            let removed = matches!(kind, Kind::Ylium) || kind.is_radical();
            let hetero =
                frame.atoms.iter().find(|(_, label)| label == at).is_some_and(|(a, _)| self.z(*a) != 6);
            // «Pirilio», «xantilio»: P-73.3.2.
            if *kind == Kind::Ylium && hetero && bonds.indicated.is_empty() && bonds.added.is_empty() {
                let plain = stem.split_once('-').filter(|(front, _)| front.contains('λ')).map(|one| one.1);
                let kept = match plain {
                    Some("pyran" | "thiopyran" | "selenopyran" | "telluropyran") => plain,
                    Some("xanthene" | "thioxanthene" | "selenoxanthene" | "telluroxanthene") => plain,
                    _ => None,
                };
                if let Some(kept) = kept {
                    return format!("{}ylium", kept.trim_end_matches("ene").trim_end_matches("an"));
                }
            }
            if removed && frame.is_benzene() && *kind == Kind::Yl {
                return "phenyl".to_owned();
            }
            // «Metilio», «propilo», «ciclobutilio»: P-71.2.1.1, P-73.2.2.1.1.
            let cyclo = matches!(&frame.hydride, Hydride::Endings { before, .. } if before == "cyclo");
            let group = mono && matches!(self.z(frame.atoms[0].0), 6 | 14 | 32 | 50 | 82);
            let short = stem.strip_suffix("ane").filter(|_| bonds.unsaturated.is_empty());
            let fits = group || (frame.is_carbon_chain() && at.is_one()) || cyclo;
            if let Some(short) = short.filter(|_| removed && fits) {
                return format!("{short}{}", word(*kind));
            }
        }
        let mut stem = stem.to_owned();
        for same in ions.chunk_by(|one, two| one.0 == two.0) {
            let kind = same[0].0;
            let labels: Vec<Label> = same.iter().map(|one| one.1.clone()).collect();
            let shown = !(mono || silent);
            stem = suffixed(&stem, shown.then_some(&labels[..]), labels.len(), word(kind));
            // «Piridin-1(2H)-uro»: el hidrógeno añadido va con el último si no hay otra terminación.
            if kind == last && ending && shown && !bonds.added.is_empty() {
                let added = bonds.added.iter().map(Label::to_string).collect::<Vec<_>>().join("H,");
                let place = format!("-{}-", listed(&labels));
                if let Some(found) = stem.rfind(&place) {
                    let at = found + place.len() - 1;
                    stem = format!("{}({added}H){}", &stem[..at], &stem[at..]);
                }
            }
        }
        stem
    }

    /// La raíz con la terminación.
    fn ended(
        &self,
        frame: &Frame,
        tail: &Tail,
        stem: &str,
        at: &[Label],
        bonds: &Bonds,
        implied: bool,
    ) -> String {
        if tail.word.is_empty() {
            return stem.to_owned();
        }
        let mono = frame.atoms.len() == 1;
        let chain = frame.is_carbon_chain();
        let ionic = frame.atoms.iter().any(|(atom, _)| self.told_ion(*atom).is_some())
            && frame
                .atoms
                .iter()
                .any(|(atom, _)| !tail.quiet.contains(atom) && self.told_ion(*atom).is_some());
        let full = bonds.unsaturated.is_empty() && !ionic;
        // «Metóxido», «etóxido», «butóxido»: P-72.2.2.2.2.
        if tail.word == "olate" && chain && full && at.len() == 1 && (mono || at[0].is_one()) {
            let root = match frame.atoms.len() {
                1 => "meth",
                2 => "eth",
                3 => "prop",
                4 => "but",
                _ => "",
            };
            if !root.is_empty() {
                return format!("{root}oxide");
            }
        }
        let short = stem.strip_suffix("ane").filter(|_| full);
        let word = tail.word.as_str();
        // Los ácidos de uno y dos carbonos y lo que deriva de ellos conservan su nombre (P-65.1.1.1).
        if tail.locate == Locate::Never && chain && full && frame.atoms.len() <= 2 {
            let root = match (mono, tail.at.len()) {
                (true, _) => "form",
                (_, 1) => "acet",
                _ => "oxal",
            };
            let (root, end) = match word {
                "oic acid" => (root, "ic acid"),
                "oate" => (root, "ate"),
                "oyl" => (root, "yl"),
                "oylium" => (root, "ylium"),
                "amide" if root == "oxal" => ("ox", "amide"),
                "amide" | "amido" => (root, word),
                "nitrile" => (root, "onitrile"),
                "nitrilium" if root != "oxal" => (root, "onitrilium"),
                "amidium" | "amidylium" | "amidyl" | "amidylidene" if root != "oxal" => (root, word),
                "hydrazide" => (root, "ohydrazide"),
                "hydrazido" => (root, "ohydrazido"),
                // El de dos aldehídos es «etanodial», no uno de los conservados (P-66.6.1.1.1).
                "al" if root != "oxal" => (root, "aldehyde"),
                _ => ("", ""),
            };
            if !root.is_empty() {
                return format!("{root}{end}");
            }
        }
        if let (Hydride::Whole { name: "silane" | "germane" | "stannane" | "plumbane" }, Some(short)) =
            (&frame.hydride, short)
        {
            if tail.locate == Locate::Free {
                return format!("{short}{word}");
            }
        }
        let locants = match tail.locate {
            // «3,6,9,12-tetraoxatetradecano-1,14-dioico»: con numeración fija se dice siempre.
            Locate::Never => (frame.is_replaced() || ionic).then_some(at),
            Locate::Always | Locate::Needed if mono => None,
            Locate::Always | Locate::Needed => (!implied).then_some(at),
            Locate::Free => {
                if frame.is_benzene() && !ionic {
                    return format!("phen{word}");
                }
                let cyclo = matches!(&frame.hydride, Hydride::Endings { before, .. } if before == "cyclo");
                if let Some(short) = short.filter(|_| (chain && at[0].is_one()) || cyclo) {
                    return format!("{short}{word}");
                }
                (!(mono || implied)).then_some(at)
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
        suffixed(stem, locants, at.len(), word)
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
                    let told = |exit: (usize, usize)| {
                        !tail.skip.contains(&exit) || (tail.cites && !tail.silent.contains(&exit))
                    };
                    match (frame.label(a), frame.label(b)) {
                        (Some(one), Some(two)) => Some(one.min(two).clone()),
                        // El que lleva a la valencia libre lo escribe el trozo de fuera.
                        (Some(one), None) if told((a, b)) => Some(one.clone()),
                        (None, Some(two)) if told((b, a)) => Some(two.clone()),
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

    /// Si hay algún isótopo en el esqueleto.
    fn is_marked(&self, frame: &Frame, _tail: &Tail) -> bool {
        let of = |atom: usize| {
            self.m.atom(atom).isotope.is_some_and(|mass| mass != 0)
                || !self.m.isotopic_hydrogens(atom).is_empty()
        };
        frame.atoms.iter().any(|(atom, _)| of(*atom))
    }

    /// Si la terminación se dice con una palabra que no separa el nitrógeno: «acetamida», «anilina».
    fn letter_word(&self, tail: &Tail) -> bool {
        tail.nitrogens.len() == 1
    }

    /// Si en todo el trozo sólo hay un átomo de este elemento (P-82.6.1.2).
    fn sole(&self, frame: &Frame, tail: &Tail, z: u8) -> bool {
        let inside = frame.atoms.iter().filter(|(atom, _)| self.z(*atom) == z).count();
        inside + tail.claims.atoms.iter().filter(|(_, told)| told.z == z).count() == 1
    }

    /// Si los isótopos no necesitan localizador: una sola posición posible, o todas iguales y una
    /// sola marcada, o todas marcadas igual (P-82.6.1).
    /// Los dos oxígenos de un ácido con el mismo isótopo: «(18O2)». Si sólo lo lleva uno, el nombre
    /// tiene que decir cuál, y aquí no se sabe: se queda sin contar.
    fn both_oxygens(&self, center: usize, claims: &mut Claims) -> Vec<Nuclide> {
        let near = self.m.neighbors(center).iter().map(|n| n.atom).filter(|a| self.z(*a) == 8);
        let oxygens: Vec<usize> = near.collect();
        let mass = |atom: usize| self.m.atom(atom).isotope.filter(|mass| *mass != 0);
        let [one, two] = oxygens[..] else { return Vec::new() };
        let Some(heavy) = mass(one).filter(|_| mass(one) == mass(two)) else { return Vec::new() };
        let mut told = claims.atoms.iter_mut().filter(|(atom, _)| oxygens.contains(atom));
        told.by_ref().for_each(|(_, told)| told.isotope = Some(heavy));
        vec![Nuclide::bare(8, "O", heavy, true); 2]
    }

    fn unplaced(&self, frame: &Frame, tail: &Tail, bonds: &Bonds, isotopes: &[Nuclide]) -> bool {
        if tail.locate != Locate::Never && !tail.word.is_empty() && tail.locate != Locate::Free {
            return false;
        }
        if !isotopes.windows(2).all(|pair| (pair[0].z, pair[0].mass) == (pair[1].z, pair[1].mass)) {
            return false;
        }
        if frame.numbered_name() {
            return false;
        }
        let tail_free = tail.word.is_empty();
        let hydrogens = isotopes.iter().all(|one| one.z == 1);
        let acid = tail.claims.atoms.iter().any(|(atom, _)| self.hydrogens(*atom) > 0);
        let places: Vec<usize> = if hydrogens {
            frame.atoms.iter().map(|(atom, _)| *atom).filter(|atom| self.hydrogens(*atom) > 0).collect()
        } else {
            frame.atoms.iter().map(|(atom, _)| *atom).collect()
        };
        if acid {
            return false;
        }
        let total: i32 = places.iter().map(|atom| self.hydrogens(*atom)).sum();
        let every = hydrogens && total as usize == isotopes.len();
        let plain = bonds.unsaturated.is_empty() && bonds.indicated.is_empty();
        let sites: BTreeSet<&Label> = isotopes.iter().map(|one| &one.at).collect();
        places.len() == 1
            || every
            || (tail_free && plain && sites.len() == 1 && self.same_kind(frame, &places))
    }

    /// Qué localizadores sobran en este trozo: P-14.3.4. La pregunta es siempre la misma: si mover lo
    /// que lleva puesto daría otro isómero.
    fn omission(
        &self,
        frame: &Frame,
        tail: &Tail,
        parts: &[(Label, Rc<Piece>)],
        bonds: &Bonds,
        marked: bool,
    ) -> Omission {
        let mono = frame.atoms.len() == 1;
        let inner = tail.locate == Locate::Never;
        // Las posiciones sustituibles, con cuánto cabe en cada una: lo que hoy tienen de hidrógeno y de
        // sustituyentes. El hidrógeno de un «-al» no cuenta, ni los de los calcógenos.
        let mut places: Vec<(usize, i32)> = Vec::new();
        for (atom, _) in &frame.atoms {
            if inner && tail.at.contains(atom) && tail.word == "al" {
                continue;
            }
            let held = |other: usize| inner && tail.skip.contains(&(*atom, other));
            let out = self.links(*atom).into_iter().filter(|(other, _)| !frame.has(*other) && !held(*other));
            let room = self.hydrogens(*atom) + out.map(|(_, order)| order).sum::<i32>();
            if room > 0 {
                places.push((*atom, room));
            }
        }
        let mut in_nitrogens = 0;
        for nitrogen in &tail.nitrogens {
            let out = self.links(nitrogen.atom).into_iter();
            let out = out.filter(|(o, _)| !frame.has(*o) && !tail.skip.contains(&(nitrogen.atom, *o)));
            in_nitrogens += self.hydrogens(nitrogen.atom) + out.map(|(_, order)| order).sum::<i32>();
        }
        let on_nitrogens = parts.iter().filter(|(at, _)| at.is_nitrogen()).count();
        let on_frame = parts.len() - on_nitrogens;
        let outer = if inner { 0 } else { tail.at.len() };
        if mono && (in_nitrogens == 0 || (on_nitrogens == 0 && tail.nitrogens.len() > 1)) && !marked {
            return Omission { parts: true, tail: true, nitrogens: true };
        }
        if marked {
            return Omission { parts: mono && in_nitrogens == 0, tail: false, nitrogens: false };
        }
        // Todo lo sustituible lleva lo mismo: P-14.3.4.5.
        let named = frame.numbered_name();
        // Una valencia libre en el extremo no se escribe: «etilo», «ciclohexilo».
        let simple = matches!(&frame.hydride, Hydride::Endings { before, .. } if before == "cyclo")
            || (frame.is_carbon_chain()
                && frame.label(tail.at.first().copied().unwrap_or(0)).is_some_and(Label::is_one));
        let unspoken = tail.locate == Locate::Free && (simple || frame.is_benzene());
        let filled = !parts.is_empty()
            && parts.windows(2).all(|pair| pair[0].1.text == pair[1].1.text)
            && frame.atoms.iter().all(|(atom, _)| {
                self.hydrogens(*atom) == 0 || (inner && tail.at.contains(atom) && tail.word == "al")
            })
            && tail.nitrogens.iter().all(|n| self.hydrogens(n.atom) == 0)
            && bonds.unsaturated.is_empty()
            && !named
            && (mono || parts.len() > 1);
        let everywhere: Vec<usize> = frame.atoms.iter().map(|(atom, _)| *atom).collect();
        let even = mono || frame.atoms.len() == 2 || (frame.ring && self.same_kind(frame, &everywhere));
        // «1-(4-clorofenil)-2-fenildiaceno 1-óxido»: la clase de detrás nombra una de las dos posiciones.
        if !tail.quiet.is_empty() && tail.word.is_empty() && !filled {
            return Omission { parts: false, tail: false, nitrogens: false };
        }
        if filled && (outer == 0 || mono || (outer == 1 && (even || unspoken))) {
            return Omission { parts: true, tail: true, nitrogens: true };
        }
        // Una sola posición donde poner algo: P-14.3.4.6.
        let only = places.len() <= 1 && in_nitrogens == 0 && !named && !bonds.located;
        // Una sola cosa puesta, y todas las posiciones la misma: P-14.3.4.2 (b, c) y .3.
        let single = on_frame + outer == 1 && (in_nitrogens == 0 || on_frame == 0);
        let plain = bonds.unsaturated.is_empty() && bonds.indicated.is_empty() && bonds.added.is_empty();
        let atoms: Vec<usize> = places.iter().map(|(atom, _)| *atom).collect();
        let pair = |a: &(usize, i32), b: &(usize, i32)| a.1 == b.1 && self.z(a.0) == self.z(b.0);
        let chain = !frame.ring && places.len() == 2 && pair(&places[0], &places[1]) && {
            let turned = |atom: usize| frame.atoms.iter().position(|(one, _)| *one == atom);
            let (one, two) = (turned(places[0].0), turned(places[1].0));
            let ends = !inner || tail.at.len() == 2 || tail.at.is_empty();
            let mirrored = one.zip(two).is_some_and(|(one, two)| one + two + 1 == frame.atoms.len());
            ends && mirrored && (plain || frame.atoms.len() == 2)
        };
        // «Pirazin-2-ilo»: la omisión es para hidruros y compuestos, no para prefijos con dobles.
        let prefix = tail.locate == Locate::Free
            && matches!(&frame.hydride, Hydride::Mancude { saturated, .. } if !bonds.shared.is_empty() || saturated.is_none());
        let uniform = chain || (frame.ring && plain && !named && !prefix && self.same_kind(frame, &atoms));
        // Dos posiciones y un solo reparto posible: P-14.3.4.4.
        let pairwise = frame.atoms.len() == 2 || (!frame.ring && !frame.is_carbon_chain() && !named);
        let forced = pairwise
            && self.lambda(frame).is_empty()
            && places.len() == 2
            && (in_nitrogens == 0 || on_frame == 0)
            && {
                let mut held: Vec<(String, i32)> = parts
                    .iter()
                    .filter(|(at, _)| !at.is_nitrogen())
                    .map(|(_, one)| {
                        (
                            one.text.clone(),
                            if one.text.ends_with("ylidene") || matches!(&*one.text, "oxo" | "imino") {
                                2
                            } else if one.text.ends_with("ylidyne") {
                                3
                            } else {
                                1
                            },
                        )
                    })
                    .collect();
                if outer > 0 {
                    let once: BTreeSet<usize> = tail.at.iter().copied().collect();
                    for atom in once {
                        let each =
                            self.links(atom).into_iter().filter(|(o, _)| tail.skip.contains(&(atom, *o)));
                        held.extend(each.map(|(_, order)| ("*".to_owned(), order)));
                    }
                }
                let same = pair(&places[0], &places[1]);
                // En la hidrazina, un doble hacia fuera se lee igual como «=N–» que como «–NH–»: se dice.
                let doubles = held.iter().filter(|(_, order)| *order > 1).count();
                let hazy = self.z(places[0].0) == 7 && doubles > 0 && doubles < held.len()
                    || outer == 1 && doubles == 1;
                // «Etano-1,1,2-triil»: con dos en la misma posición se escriben todos.
                let doubled = tail.at.iter().collect::<BTreeSet<_>>().len() < tail.at.len();
                !hazy && !doubled && self.ways(&held, [places[0].1, places[1].1], same) == 1
            };
        let free = only || (single && uniform) || forced;
        Omission { parts: free || (mono && in_nitrogens == 0), tail: free || mono, nitrogens: false }
    }

    /// De cuántas maneras se reparte esto entre dos posiciones.
    fn ways(&self, held: &[(String, i32)], room: [i32; 2], same: bool) -> usize {
        if held.len() > 6 {
            return 2;
        }
        let mut seen = BTreeSet::new();
        for choice in 0u32..1 << held.len() {
            let mut sides: [Vec<&str>; 2] = [Vec::new(), Vec::new()];
            let mut used = [0, 0];
            for (at, (text, order)) in held.iter().enumerate() {
                let side = (choice >> at & 1) as usize;
                sides[side].push(text);
                used[side] += order;
            }
            if used[0] > room[0] || used[1] > room[1] {
                continue;
            }
            sides.iter_mut().for_each(|side| side.sort_unstable());
            if same {
                sides.sort();
            }
            seen.insert(sides);
        }
        seen.len()
    }

    // ── Los sustituyentes ──────────────────────────────────────────────

    /// El sustituyente que empieza en `s`, visto desde `p`. `framed` dice si `p` es de un esqueleto
    /// numerado, que es quien escribe la configuración de un doble hacia fuera.
    pub fn branch(&self, p: usize, s: usize, framed: bool) -> Named<Rc<Piece>> {
        if self.links.borrow().contains(&(p, s)) {
            return Ok(Rc::new(Piece::simple(super::multiplied::MARK, Claims::default())));
        }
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
            // Entre los más largos que lo contienen, sin volver por donde se viene.
            let rows = self.rows(system, self.system_of(p), &|_, _| true);
            let frames: Vec<Frame> = rows.iter().flat_map(|row| self.assembly_frames(row)).collect();
            return Ok(if frames.is_empty() { self.system_frames(system).to_vec() } else { frames });
        }
        // «Disilanilo», «disiloxan-1-ilo», y las de reemplazo: la que mande entre las que pasan por él.
        let mut chains = self.pool.hetero(self.m, p, s);
        chains.extend(self.pool.replaced(self.m, p, s));
        if !chains.is_empty() {
            self.spend(1 + chains.len() / 8)?;
            let most = chains.iter().map(|path| length_order(self.m, path)).max();
            chains.retain(|path| Some(length_order(self.m, path)) == most);
            let frames = self.longest(chains).iter().flat_map(|path| chain_frames(self.m, path)).collect();
            return Ok(frames);
        }
        let known = !matches!(self.z(s), 7..=9) || self.charge(s) != 0;
        if let Some(name) = lonely(self.z(s)).filter(|_| known) {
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

    /// Las cadenas más largas que contienen un tramo entero, sin salir por los átomos de `outside`, en los
    /// dos sentidos.
    pub fn longest_through(&self, run: &[usize], outside: &[usize]) -> Named<Vec<Vec<usize>>> {
        let (first, last) = (run[0], run[run.len() - 1]);
        let grown = |from: usize, taken: &[usize]| -> Named<Vec<Vec<usize>>> {
            let (mut done, mut open) = (Vec::new(), vec![vec![from]]);
            while let Some(path) = open.pop() {
                self.spend(1)?;
                let near = self.links(path[path.len() - 1]).into_iter().map(|(other, _)| other);
                let fits = |other: &usize| {
                    self.free[*other]
                        && !outside.contains(other)
                        && !path.contains(other)
                        && (!taken.contains(other) || *other == from)
                };
                let next: Vec<usize> = near.filter(fits).collect();
                if next.is_empty() {
                    done.push(path);
                } else {
                    open.extend(next.into_iter().map(|other| [&path[..], &[other]].concat()));
                }
            }
            Ok(done)
        };
        let mut paths = Vec::new();
        for left in grown(first, run)? {
            let taken = [run, &left].concat();
            for right in grown(last, &taken)? {
                let start = left.iter().rev().chain(&run[1..]);
                paths.push(start.chain(&right[1..]).copied().collect::<Vec<_>>());
            }
        }
        let mut out = self.longest(paths);
        let back: Vec<Vec<usize>> = out.iter().map(|path| path.iter().rev().copied().collect()).collect();
        out.extend(back);
        out.sort_unstable();
        out.dedup();
        Ok(out)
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

    /// El otro nitrógeno de una hidracina sin dobles, visto desde `from`.
    pub fn hydrazine(&self, n: usize, from: usize) -> Option<usize> {
        let simple = |n: usize| {
            self.z(n) == 7
                && !self.ring(n)
                && self.charge(n) == 0
                && self.links(n).iter().all(|(_, order)| *order == 1)
        };
        if !simple(n) {
            return None;
        }
        let far: Vec<usize> =
            self.others(n, from).into_iter().map(|(o, _)| o).filter(|o| simple(*o)).collect();
        match far[..] {
            [one] => Some(one),
            _ => None,
        }
    }

    /// Los dobles de un grupo que sale de un ácido, en el orden de sus infijos, si todos lo son.
    pub fn doubles_of(&self, c: usize) -> Option<Vec<(Doubled, usize, Option<usize>)>> {
        let doubles = self.links(c).into_iter().filter(|(_, order)| *order == 2);
        let all = doubles.map(|(x, _)| doubled_by(self.m, x, c).map(|(kind, far)| (kind, x, far)));
        let mut all = all.collect::<Option<Vec<_>>>()?;
        all.sort();
        Some(all)
    }

    /// El ácido del que sale el grupo de `c`.
    pub fn swap_of(
        &self,
        c: usize,
        doubles: &[(Doubled, usize, Option<usize>)],
        single: Joined,
    ) -> Option<Swap> {
        let family = match (self.z(c), doubles.len()) {
            (6, 1) => Family::Carboxylic,
            (16, 2) => Family::Sulfonic,
            (16, 1) => Family::Sulfinic,
            (34, 2) => Family::Selenonic,
            (34, 1) => Family::Seleninic,
            (52, 2) => Family::Telluronic,
            (52, 1) => Family::Tellurinic,
            _ => return None,
        };
        Some(Swap { family, double: doubles[0].0, second: doubles.get(1).map(|one| one.0), single })
    }

    /// Lo que cuentan los infijos de los dobles: sus átomos, con las constantes de la palabra. Devuelve
    /// los nitrógenos que pueden llevar algo.
    pub fn claim_doubles(
        &self,
        c: usize,
        doubles: &[(Doubled, usize, Option<usize>)],
        claims: &mut Claims,
    ) -> Vec<usize> {
        let mut nitrogens = Vec::new();
        for (kind, x, far) in doubles {
            let z = match kind {
                Doubled::Oxygen => 8,
                Doubled::Sulfur => 16,
                Doubled::Selenium => 34,
                Doubled::Tellurium => 52,
                Doubled::Imido | Doubled::Hydrazono => 7,
            };
            claims.atoms.push((*x, Told::new(z)));
            claims.bonds.push((c, *x, Order::Of(2)));
            match (kind, far) {
                (Doubled::Hydrazono, Some(far)) => {
                    claims.atoms.push((*far, Told::new(7)));
                    claims.bonds.push((*x, *far, Order::Of(1)));
                    nitrogens.push(*far);
                }
                (Doubled::Imido, _) => nitrogens.push(*x),
                _ => {}
            }
        }
        nitrogens
    }

    /// El átomo central de un grupo que no es del esqueleto.
    pub fn told_center(&self, swap: &Swap) -> Told {
        let (z, bound) = match swap.family {
            Family::Carboxylic => return Told::new(6),
            Family::Sulfonic => (16, 6),
            Family::Sulfinic => (16, 4),
            Family::Selenonic => (34, 6),
            Family::Seleninic => (34, 4),
            Family::Telluronic => (52, 6),
            Family::Tellurinic => (52, 4),
        };
        Told::new(z).valence(bound)
    }

    /// Un esqueleto con un grupo que sale de un ácido entre él y `p`, con la terminación que se pida:
    /// «acetilo», «metanosulfonilo», «etanotioílo», «acetamido», «bencenosulfonamido», «acetohidrazido».
    /// `outer` son los nitrógenos que hay entre el grupo y `p`, el de al lado del grupo primero.
    pub fn acyl(&self, p: usize, c: usize, ending: Ending, outer: &[usize]) -> Named<Piece> {
        const LOST: Fail = Fail::Unsupported("un acilo que no se sabe decir");
        let doubles = self.doubles_of(c).ok_or(LOST)?;
        let swap = self.swap_of(c, &doubles, Joined::Oxygen).ok_or(LOST)?;
        let words = words(&swap, ending);
        let first = outer.first().copied().unwrap_or(p);
        let mut claims = Claims { bonds: vec![(first, c, Order::Of(1))], ..Claims::default() };
        let imino = self.claim_doubles(c, &doubles, &mut claims);
        let rest: Vec<usize> =
            self.others(c, first).iter().filter(|(_, order)| *order != 2).map(|(other, _)| *other).collect();
        // En la cadena, el carbono del grupo es suyo; en lo demás, el grupo cuelga de ella.
        let hydrazine = rest.first().and_then(|r| self.hydrazine(*r, c).map(|far| (*r, far)));
        let apart = swap.family != Family::Carboxylic
            || hydrazine.is_some()
            || rest.first().is_some_and(|r| self.ring(*r));
        let mut skip: Vec<(usize, usize)> = doubles.iter().map(|(_, x, _)| (c, *x)).collect();
        skip.push((c, first));
        let mut nitrogens: Vec<Nitrogen> = Vec::new();
        let (frames, at) = if apart {
            let r = *rest.first().ok_or(LOST)?;
            claims.atoms.push((c, self.told_center(&swap)));
            claims.bonds.push((r, c, Order::Of(1)));
            skip.push((r, c));
            match hydrazine {
                Some((one, two)) => (vec![Frame::whole(&[one, two], "hydrazine")], r),
                None => (self.around(c, r)?, r),
            }
        } else {
            let paths = self.longest(self.arms(first, c)?);
            (paths.iter().map(|path| Frame::chain(path)).collect(), c)
        };
        for (index, atom) in outer.iter().chain(&imino).enumerate() {
            nitrogens.push(Nitrogen { atom: *atom, at, primes: index });
        }
        for (index, atom) in outer.iter().enumerate() {
            let (near, far) =
                (if index == 0 { c } else { outer[index - 1] }, outer.get(index + 1).copied().unwrap_or(p));
            skip.extend([(*atom, near), (*atom, far)]);
            claims.atoms.push((*atom, Told::new(7)));
            claims.bonds.push((*atom, far, Order::Of(1)));
        }
        for (_, x, far) in &doubles {
            skip.push((*x, c));
            skip.extend(far.iter().flat_map(|far| [(*x, *far), (*far, *x)]));
            if apart {
                let bond = self.m.bond_between(c, *x).map(Site::Bond);
                claims.sites.extend(bond.filter(|site| self.letters.contains_key(site)));
            }
        }
        if apart && self.letters.contains_key(&Site::Atom(c)) {
            claims.sites.push(Site::Atom(c));
        }
        let tail = Tail {
            word: if apart { words.outer } else { words.inner },
            locate: if apart { Locate::Needed } else { Locate::Never },
            at: vec![at],
            pulls: apart && self.ring(at) && self.z(at) == 7,
            skip,
            nitrogens,
            claims,
            quiet: Vec::new(),
            cites: true,
            silent: Vec::new(),
            on_benzene: words.benzene.filter(|_| apart),
        };
        // «(Etanotioil)», «(ciclohexanocarbonil)»: sólo los acilos de una cadena y el benzoílo van sueltos.
        let simple = words.benzene.is_some();
        let (_, mut piece) = self.best(frames.into_iter().map(|frame| (frame, tail.clone())).collect())?;
        piece.compound |= !simple || (apart && !words.benzene.is_some_and(|word| piece.text.ends_with(word)));
        Ok(piece)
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
    pub fn located(
        &self,
        parts: Vec<(Label, Rc<Piece>)>,
        word: &str,
        claims: Claims,
        shown: bool,
    ) -> (Vec<Label>, Piece) {
        let (text, cited, depth) = compose(&parts, |_| shown);
        let text = joined(&text, word);
        (cited, Piece { text, depth, compound: !parts.is_empty(), parts, ..Piece::simple("", claims) })
    }

    pub fn plain(&self, text: impl Into<String>, claims: Claims) -> Piece {
        Piece::simple(text, claims)
    }
}

/// Qué localizadores sobran.
struct Omission {
    /// Los de los prefijos del esqueleto.
    parts: bool,
    /// El de la terminación.
    tail: bool,
    /// Los de los prefijos de los nitrógenos de la terminación.
    nitrogens: bool,
}

/// Un isótopo puesto en una posición.
#[derive(Clone, Debug)]
pub struct Nuclide {
    pub z: u8,
    element: String,
    pub mass: i32,
    pub at: Label,
    /// Si cabría más de uno en su posición: entonces se dice cuántos hay aunque sea uno (P-82.2.1).
    pub many: bool,
    /// Si se escribe su localizador.
    pub shown: bool,
}

impl Nuclide {
    pub fn new(z: u8, element: &str, mass: i32, at: Label, many: bool) -> Nuclide {
        Nuclide { z, element: element.to_owned(), mass, at, many, shown: true }
    }

    /// El de un átomo que no tiene posición: se escribe pegado a su palabra.
    pub fn bare(z: u8, element: &str, mass: i32, many: bool) -> Nuclide {
        Nuclide { shown: false, ..Nuclide::new(z, element, mass, Label::default(), many) }
    }
}

/// Los isótopos de un trozo, por orden alfabético y de masa: «2-14C,3-2H1».
pub fn nuclides(all: Vec<Nuclide>) -> String {
    let mut groups: BTreeMap<(String, i32), Vec<Nuclide>> = BTreeMap::new();
    for one in all {
        groups.entry((one.element.clone(), one.mass)).or_default().push(one);
    }
    let written = groups.into_iter().map(|((element, mass), mut group)| {
        group.sort_by(|a, b| a.at.cmp(&b.at));
        let shown = group[0].shown;
        let labels: Vec<Label> = group.iter().map(|one| one.at.clone()).collect();
        let counted = group.len() > 1 || group[0].many;
        let count = if counted { group.len().to_string() } else { String::new() };
        // «(N-2H2)anilina»: la N se dice una vez.
        let mut labels = labels;
        if labels.iter().all(Label::is_nitrogen) {
            labels.dedup();
        }
        let at = if shown { format!("{}-", listed(&labels)) } else { String::new() };
        format!("{at}{mass}{element}{count}")
    });
    written.collect::<Vec<_>>().join(",")
}

/// Los hidruros de un solo átomo que no es carbono.
pub fn lonely(z: u8) -> Option<&'static str> {
    Some(match z {
        5 => "borane",
        13 => "alumane",
        31 => "gallane",
        49 => "indigane",
        81 => "thallane",
        7 => "azane",
        8 => "oxidane",
        9 => "fluorane",
        14 => "silane",
        15 => "phosphane",
        16 => "sulfane",
        17 => "chlorane",
        32 => "germane",
        33 => "arsane",
        34 => "selane",
        35 => "bromane",
        50 => "stannane",
        51 => "stibane",
        52 => "tellane",
        53 => "iodane",
        82 => "plumbane",
        83 => "bismuthane",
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
    for (index, (labels, part)) in groups.values_mut().enumerate() {
        labels.sort();
        let shown = labels.iter().all(&located);
        // Sin localizadores, el segundo se encierra para que no parezca puesto en el primero.
        let many = labels.len();
        // «Di» delante de un isótopo tampoco se entiende.
        let twin = many > 1 && paired(&part.text);
        let doubtful = twin || misread(&part.text) || part.text.starts_with('(');
        let first = index == 0 || text == super::multiplied::MARK;
        let apart = !part.compound && ((!shown && !first) || (many > 1 && doubtful));
        // «Bis» es para lo que lleva algo puesto; lo demás es «di», aunque vaya encerrado (P-14.2.3).
        let substituted = twin || (part.compound && part.is_substituted());
        let (body, inner) = if apart { (enclosed(&part.text, part.depth), 1) } else { part.cited() };
        // El paréntesis de un isótopo también cuenta: «[3-(2H2)amino…]».
        depth = depth.max(inner).max(usize::from(part.text.starts_with('(')));
        let body = match (substituted, many) {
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
/// Pone delante los heteroátomos que entran por reemplazo, con su número de enlaces si no es el suyo.
pub fn with_replaced(stem: String, replaced: &[(u8, Label, Option<i32>)]) -> String {
    let mut words: Vec<String> = Vec::new();
    for (z, word) in super::skeleton::REPLACEMENT {
        let mut here: Vec<(&Label, Option<i32>)> =
            replaced.iter().filter(|(one, _, _)| *one == z).map(|(_, at, bound)| (at, *bound)).collect();
        here.sort();
        if !here.is_empty() {
            let list: Vec<String> = here
                .iter()
                .map(|(at, bound)| bound.map_or(at.to_string(), |bound| lambda_at(at, bound)))
                .collect();
            words.push(format!("{}-{}{word}", list.join(","), times(here.len())));
        }
    }
    if words.is_empty() {
        return stem;
    }
    let dash = if stem.starts_with(|c: char| c.is_ascii_digit()) { "-" } else { "" };
    format!("{}{dash}{stem}", words.join("-"))
}

pub fn with_front(stem: String, indicated: &[Label], hydro: &[Label], every: bool) -> String {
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

/// «Didehidro», que va delante de los «hidro» (P-31.2.1).
pub fn with_removed(stem: String, removed: &mut [Label]) -> String {
    removed.sort();
    match removed.len() {
        0 => stem,
        count => joined(&format!("{}-{}dehydro", listed(removed), times(count)), &stem),
    }
}

fn power(bound: i32) -> String {
    match bound {
        2 => "λ²".to_owned(),
        3 => "λ³".to_owned(),
        4 => "λ⁴".to_owned(),
        5 => "λ⁵".to_owned(),
        6 => "λ⁶".to_owned(),
        7 => "λ⁷".to_owned(),
        other => format!("λ^{other}"),
    }
}

/// «5λ⁵».
fn lambda_at(at: &Label, bound: i32) -> String {
    format!("{at}{}", power(bound))
}

/// Pone las valencias fuera de lo normal: dentro de los localizadores del nombre si los tiene, y
/// delante si no (P-14.1.3).
fn with_lambda(name: &str, lambda: &[(Label, i32)], mono: bool) -> String {
    if mono {
        return format!("{}-{name}", power(lambda[0].1));
    }
    // Cada una detrás de su localizador: «3,6-dioxa-1λ5,8λ5-difosfaoctano».
    let mut left: Vec<&(Label, i32)> = lambda.iter().collect();
    let parts = name.split('-').map(|part| {
        if part.is_empty() || !part.chars().all(|c| c.is_ascii_digit() || c == ',') {
            return part.to_owned();
        }
        let numbers =
            part.split(',').map(|number| match left.iter().position(|(at, _)| at.to_string() == number) {
                Some(at) => format!("{number}{}", power(left.remove(at).1)),
                None => number.to_owned(),
            });
        numbers.collect::<Vec<_>>().join(",")
    });
    let inside = parts.collect::<Vec<_>>().join("-");
    if left.is_empty() {
        return inside;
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
