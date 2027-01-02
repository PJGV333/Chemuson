//! Nomenclatura multiplicativa (P-15.3, P-51.3.1): varios progenitores iguales unidos por un
//! sustituyente polivalente simétrico. «4,4'-oxidi(ácido benzoico)», «2,2',2''-nitrilotri(etan-1-ol)».
//!
//! Que dos progenitores son iguales no se decide comparando sus nombres de antes, sino nombrando cada uno
//! con su unión marcada: si el texto entero coincide, con la posición de la marca, son la misma pieza en
//! la misma posición, con la misma configuración y los mismos isótopos.

use std::collections::BTreeSet;
use std::rc::Rc;

use super::build::{lonely, Builder, Fail, Key, Locate, Named, Piece, Tail};
use super::cover::{Claims, Order, Site, Told};
use super::skeleton::{chain_frames, Frame};
use super::words::{enclosed, listed, misread, times, times_complex, Label};

/// Lo que se escribe en el sitio de la unión mientras se nombra cada mitad. Ordena antes que cualquier
/// prefijo: a igualdad de lo demás, la unión se queda con el localizador más bajo.
pub const MARK: &str = "\u{1}";

/// Un progenitor que opta a repetirse.
pub struct Unit<'f> {
    /// Los átomos de su esqueleto y de su terminación.
    pub atoms: Vec<usize>,
    /// Cuántos nitrógenos con letra tiene, para que los del segundo sigan la cuenta de primas.
    pub nitrogens: usize,
    /// Si admite «di»: los hidruros de un heteroátomo y los oxoácidos piden «bis».
    pub simple: bool,
    pub make: Box<dyn Fn() -> Named<Piece> + 'f>,
}

/// Una salida: el átomo del trozo y el vecino de fuera.
pub type Exit = (usize, usize);

/// Un trozo elemental de la unión: «oxi», «metileno», «etano-1,2-diil».
struct Segment {
    atoms: Vec<usize>,
    kind: Kind,
}

enum Kind {
    Ring(usize),
    /// «1,1'-bifenil-4,4'-diilo».
    Pair(Vec<Frame>),
    Chain,
    /// Un heteroátomo o varios iguales seguidos.
    Hetero,
    /// Un carbono o un azufre con sus oxígenos: «carbonil», «sulfonil».
    Oxo(&'static str),
    /// Un esqueleto con un acilo en cada punta: «butanodioílo», «benceno-1,2-dicarbonilo» (P-65.1.7.4).
    /// Dentro, lo que hay entre los dos acilos, y la palabra de éstos.
    Diacyl(Vec<usize>, [usize; 2], &'static str),
}

impl Builder<'_> {
    /// Lo que se alcanza desde `to` sin volver por `from`.
    fn beyond(&self, from: usize, to: usize) -> BTreeSet<usize> {
        let mut seen = BTreeSet::from([to]);
        let mut open = vec![to];
        while let Some(atom) = open.pop() {
            for (other, _) in self.links(atom) {
                if (atom, other) != (to, from) && seen.insert(other) {
                    open.push(other);
                }
            }
        }
        seen
    }

    /// El nombre multiplicativo, si hay al menos dos de los progenitores iguales y una unión simétrica.
    pub(super) fn multiplied(&self, units: &[Unit<'_>]) -> Named<Option<Piece>> {
        if units.len() < 2 {
            return Ok(None);
        }
        let mut found: Vec<(usize, Exit, Piece)> = Vec::new();
        for (index, unit) in units.iter().enumerate() {
            let Some(exit) = self.exit(unit, units) else { continue };
            self.links.borrow_mut().insert(exit);
            let named = (unit.make)();
            self.links.borrow_mut().remove(&exit);
            match named {
                Ok(piece) if piece.text.matches(MARK).count() == 1 => found.push((index, exit, piece)),
                Err(Fail::Limit) => return Err(Fail::Limit),
                _ => {}
            }
        }
        // Los que dicen lo mismo, y de ellos los más; luego, los de localizador más bajo.
        let mut texts: Vec<&str> = found.iter().map(|one| one.2.text.as_str()).collect();
        texts.sort_unstable();
        texts.dedup();
        let count = |text: &str| found.iter().filter(|one| one.2.text == text).count();
        texts.sort_by_key(|text| (std::cmp::Reverse(count(text)), text.to_string()));
        for text in texts.into_iter().filter(|text| count(text) > 1) {
            let same: Vec<&(usize, Exit, Piece)> = found.iter().filter(|one| one.2.text == text).collect();
            // Los más que se puedan decir juntos (P-51.3.2.1); los demás son sustituyentes de la unión.
            let mut best: Option<Piece> = None;
            for some in subsets(&same) {
                if best.as_ref().is_some_and(|piece| piece.parts.len() > some.len() + 1) {
                    break;
                }
                // Dos que comparten átomos son el mismo progenitor visto de dos maneras.
                let atoms: Vec<usize> = some.iter().flat_map(|at| units[same[*at].0].atoms.clone()).collect();
                if atoms.iter().collect::<BTreeSet<_>>().len() != atoms.len() {
                    continue;
                }
                // Las configuraciones que ya escriben los progenitores.
                let mut told = Vec::new();
                some.iter().for_each(|at| same[*at].2.told(&mut told));
                let cited: BTreeSet<Site> = told.iter().flat_map(|one| one.sites.iter().copied()).collect();
                let exits: Vec<Exit> = some.iter().map(|at| same[*at].1).collect();
                let Some((linker, order)) = self.linker(&exits, &cited)? else { continue };
                let pieces: Vec<&Piece> = order.iter().map(|at| &same[some[*at]].2).collect();
                if let Some(piece) = repeated(linker, &pieces, &units[same[0].0]) {
                    let word = |one: &Piece| (super::words::alphabetical(&one.text), one.text.clone());
                    if best.as_ref().is_none_or(|old| word(&piece) < word(old)) {
                        best = Some(piece);
                    }
                }
            }
            if best.is_some() {
                return Ok(best);
            }
        }
        Ok(None)
    }

    /// Por dónde sale de este progenitor el camino a **todos** los demás, si es por un solo enlace.
    fn exit(&self, unit: &Unit<'_>, units: &[Unit<'_>]) -> Option<Exit> {
        let mut out = None;
        for atom in &unit.atoms {
            for (other, _) in self.links(*atom) {
                if unit.atoms.contains(&other) {
                    continue;
                }
                let far = self.beyond(*atom, other);
                if far.contains(atom) || !units.iter().any(|one| far.contains(&one.atoms[0])) {
                    continue;
                }
                if out.replace((*atom, other)).is_some() {
                    return None;
                }
            }
        }
        out
    }

    /// El nombre de la unión y el orden en que toca a cada salida, si es simétrica.
    pub(super) fn linker(
        &self,
        exits: &[Exit],
        cited: &BTreeSet<Site>,
    ) -> Named<Option<(Piece, Vec<usize>)>> {
        // Los átomos de los caminos entre salidas.
        let outside: BTreeSet<usize> = exits.iter().map(|(unit, _)| *unit).collect();
        if exits.iter().any(|(_, first)| outside.contains(first)) {
            return Ok(None);
        }
        let mut spine: BTreeSet<usize> = BTreeSet::new();
        for (index, (_, one)) in exits.iter().enumerate() {
            for (_, two) in &exits[index + 1..] {
                match self.path(*one, *two, &outside) {
                    Some(path) => spine.extend(path),
                    None => return Ok(None),
                }
            }
        }
        let Some(segments) = self.segments(&spine) else { return Ok(None) };
        let home = |atom: usize| segments.iter().position(|one| one.atoms.contains(&atom));
        // Los enlaces entre trozos y los que salen a los progenitores.
        let mut joints: Vec<Vec<(usize, usize, Option<usize>)>> =
            segments.iter().map(|_| Vec::new()).collect();
        for (index, segment) in segments.iter().enumerate() {
            for atom in &segment.atoms {
                for (other, _) in self.links(*atom) {
                    if let Some(next) = home(other).filter(|next| *next != index) {
                        joints[index].push((*atom, other, Some(next)));
                    }
                }
            }
        }
        for (unit, first) in exits {
            let Some(index) = home(*first) else { return Ok(None) };
            joints[index].push((*first, *unit, None));
        }
        if segments.len() == 1 {
            let joints: Vec<Exit> = joints[0].iter().map(|one| (one.0, one.1)).collect();
            return Ok(self.segment(&segments[0], &joints, &self.by_parent(&joints, cited), false)?.map(
                |(piece, order)| {
                    let at = |exit: &Exit| exits.iter().position(|one| one.0 == exit.1 && one.1 == exit.0);
                    (piece, order.iter().filter_map(at).collect())
                },
            ));
        }
        // El centro: el trozo con tantas salidas como progenitores desde el que los brazos son iguales.
        for (center, segment) in segments.iter().enumerate() {
            if joints[center].len() < 2 || joints[center].iter().any(|one| one.2.is_none()) {
                continue;
            }
            let mut arms = Vec::new();
            for joint in &joints[center] {
                match self.arm(&segments, &joints, (center, *joint), cited)? {
                    Some(arm) => arms.push(arm),
                    None => break,
                }
            }
            let same = arms.windows(2).all(|pair| pair[0].0.text == pair[1].0.text);
            if arms.len() != joints[center].len() || !same {
                continue;
            }
            let out: Vec<Exit> = joints[center].iter().map(|one| (one.0, one.1)).collect();
            let Some((middle, order)) = self.segment(segment, &out, &[], false)? else { continue };
            let lone = arms[0].2;
            let count = arms.len();
            let arm = &arms[0].0;
            // «Etano-1,2-diildinitrilo»; pero «bis(oxi)», que «dioxi» sería otra cosa.
            let nitrilo = arm.text == "nitrilo";
            let multiplier = if lone || nitrilo { times(count) } else { times_complex(count) };
            let inside = if nitrilo { arm.text.clone() } else { enclosed(&arm.text, arm.depth) };
            // «Oxibis(metileno)»; un centro con algo puesto se encierra.
            let front = if middle.parts.is_empty() {
                middle.text.clone()
            } else {
                enclosed(&middle.text, middle.depth)
            };
            let depth =
                (arm.depth + usize::from(!nitrilo)).max(middle.depth + usize::from(!middle.parts.is_empty()));
            let mut units = Vec::new();
            for exit in &order {
                let Some(at) = out.iter().position(|one| one == exit) else { return Ok(None) };
                for last in &arms[at].1 {
                    let Some(unit) = exits.iter().position(|one| (one.1, one.0) == *last) else {
                        return Ok(None);
                    };
                    units.push(unit);
                }
            }
            let parts = std::iter::once(middle).chain(arms.into_iter().map(|one| one.0));
            let parts = parts.map(|one| (Label::default(), Rc::new(one))).collect();
            let text = format!("{front}{multiplier}{inside}");
            let whole = self.plain(text, Claims::default());
            return Ok(Some((Piece { depth, compound: true, parts, ..whole }, units)));
        }
        Ok(None)
    }

    /// El camino entre dos átomos de la unión: fuera de los anillos sólo hay uno.
    fn path(&self, one: usize, two: usize, outside: &BTreeSet<usize>) -> Option<Vec<usize>> {
        let mut before = std::collections::BTreeMap::from([(one, one)]);
        let mut open = std::collections::VecDeque::from([one]);
        while let Some(atom) = open.pop_front() {
            if atom == two {
                let mut path = vec![two];
                while path[path.len() - 1] != one {
                    path.push(before[&path[path.len() - 1]]);
                }
                return Some(path);
            }
            for (other, _) in self.links(atom) {
                if !outside.contains(&other) && !before.contains_key(&other) {
                    before.insert(other, atom);
                    open.push_back(other);
                }
            }
        }
        None
    }

    /// Los trozos elementales de la unión.
    fn segments(&self, spine: &BTreeSet<usize>) -> Option<Vec<Segment>> {
        let mut out = self.diacyls(spine);
        for start in spine {
            if out.iter().any(|one| one.atoms.contains(start)) {
                continue;
            }
            if let Some(system) = self.system_of(*start) {
                // Lo que va de punta a punta de la unión: «1,1'-bifenil-4,4'-diilo».
                let inside = |a: usize, b: usize| spine.contains(&a) && spine.contains(&b);
                let row = self.rows(system, None, &inside).into_iter().next();
                let joined = row.map(|row| (self.assembly_frames(&row), row));
                match joined.filter(|(frames, _)| !frames.is_empty()) {
                    Some((frames, row)) => {
                        let atoms = row
                            .systems
                            .iter()
                            .flat_map(|one| self.system_atoms(*one).iter().copied())
                            .collect();
                        out.push(Segment { atoms, kind: Kind::Pair(frames) });
                    }
                    None => {
                        let atoms = self.system_atoms(system).to_vec();
                        out.push(Segment { atoms, kind: Kind::Ring(system) });
                    }
                }
                continue;
            }
            let oxo = self.oxo_word(*start);
            let chained = |atom: usize| {
                !self.ring(atom) && self.z(atom) == self.z(*start) && self.oxo_word(atom).is_none()
            };
            let mut atoms = vec![*start];
            // «Ditioxanodiil»: un O entre dos S es de los dos.
            if let Some(path) = self.alternate(*start, spine) {
                out.push(Segment { atoms: path, kind: Kind::Hetero });
                continue;
            }
            if oxo.is_none() && self.z(*start) != 5 {
                let mut at = 0;
                while at < atoms.len() {
                    for (other, _) in self.links(atoms[at]) {
                        if spine.contains(&other) && chained(other) && !atoms.contains(&other) {
                            atoms.push(other);
                        }
                    }
                    at += 1;
                }
            }
            // Una cadena sin ramas, en su orden.
            let inside = |atom: usize| self.links(atom).iter().filter(|(o, _)| atoms.contains(o)).count();
            if atoms.iter().any(|atom| inside(*atom) > 2) {
                return None;
            }
            if let Some(end) = atoms.iter().copied().find(|atom| inside(*atom) < 2) {
                let mut path = vec![end];
                while let Some((next, _)) = self
                    .links(path[path.len() - 1])
                    .into_iter()
                    .find(|(other, _)| atoms.contains(other) && !path.contains(other))
                {
                    path.push(next);
                }
                atoms = path;
            }
            let kind = match (oxo, self.z(*start)) {
                (Some(word), _) => Kind::Oxo(word),
                (None, 6) => Kind::Chain,
                _ => Kind::Hetero,
            };
            out.push(Segment { atoms, kind });
        }
        Some(out)
    }

    /// Los pares de acilos de un mismo esqueleto: entre los dos, sólo una cadena de carbonos o un anillo.
    fn diacyls(&self, spine: &BTreeSet<usize>) -> Vec<Segment> {
        let near = |atom: usize| -> Vec<usize> {
            self.links(atom).into_iter().map(|one| one.0).filter(|o| spine.contains(o)).collect()
        };
        let word = |atom: usize| {
            self.oxo_word(atom).filter(|word| matches!(*word, "carbonyl" | "sulfonyl" | "sulfinyl"))
        };
        let mut out: Vec<Segment> = Vec::new();
        for one in spine.iter().copied() {
            let Some(own) = word(one).filter(|_| !out.iter().any(|old| old.atoms.contains(&one))) else {
                continue;
            };
            for next in near(one) {
                let (body, two) = if let Some(system) = self.system_of(next) {
                    let atoms = self.system_atoms(system).to_vec();
                    let exits = atoms.iter().flat_map(|a| near(*a)).filter(|o| !atoms.contains(o));
                    let exits: BTreeSet<usize> = exits.filter(|o| *o != one).collect();
                    let [two] = exits.iter().copied().collect::<Vec<_>>()[..] else { continue };
                    (atoms, two)
                } else {
                    let (mut before, mut at, mut path) = (one, next, Vec::new());
                    while self.z(at) == 6 && !self.ring(at) && self.oxo_word(at).is_none() {
                        path.push(at);
                        let far: Vec<usize> = near(at).into_iter().filter(|o| *o != before).collect();
                        let [far] = far[..] else { break };
                        (before, at) = (at, far);
                    }
                    (path, at)
                };
                let apart = self.z(one) == 6 || !body.is_empty();
                if two == one || word(two) != Some(own) || !apart || near(two).len() > 2 {
                    continue;
                }
                let atoms = body.iter().copied().chain([one, two]).collect();
                out.push(Segment { atoms, kind: Kind::Diacyl(body, [one, two], own) });
                break;
            }
        }
        out
    }

    /// «Butanodioílo», «benceno-1,2-dicarbonilo», «benceno-1,3-disulfonilo».
    fn diacyl(
        &self,
        body: &[usize],
        ends: [usize; 2],
        word: &str,
        joints: &[Exit],
        arm: bool,
    ) -> Named<Option<(Piece, Vec<Exit>)>> {
        let mut claims = Claims::default();
        let mut skip: Vec<Exit> = joints.to_vec();
        let within = word == "carbonyl" && !body.iter().any(|atom| self.ring(*atom));
        let z = self.z(ends[0]);
        let mut at = Vec::new();
        for end in ends {
            for (oxygen, _) in self.links(end).into_iter().filter(|(_, order)| *order == 2) {
                claims.atoms.push((oxygen, Told::new(8)));
                claims.bonds.push((end, oxygen, Order::Of(2)));
                skip.push((end, oxygen));
            }
            if self.letters.contains_key(&Site::Atom(end)) {
                return Ok(None);
            }
            if within {
                at.push(end);
                continue;
            }
            let Some(root) = body.iter().copied().find(|a| self.order(*a, end) == 1) else { return Ok(None) };
            let told = match word {
                "sulfonyl" => Told::new(z).valence(6),
                "sulfinyl" => Told::new(z).valence(4),
                _ => Told::new(z),
            };
            claims.atoms.push((end, told));
            claims.bonds.push((root, end, Order::Of(1)));
            skip.push((root, end));
            at.push(root);
        }
        if joints.len() != 2 || joints.iter().any(|one| self.order(one.0, one.1) != 1) {
            return Ok(None);
        }
        claims.bonds.extend(joints.iter().map(|one| (one.0, one.1, Order::Of(1))));
        let frames: Vec<Frame> = match self.system_of(body.first().copied().unwrap_or(ends[0])) {
            Some(system) => self.system_frames(system).to_vec(),
            None if within => {
                let inside = body.iter().copied();
                let path: Vec<usize> = std::iter::once(ends[0]).chain(inside).chain([ends[1]]).collect();
                vec![Frame::chain(&path), Frame::chain(&path.iter().rev().copied().collect::<Vec<_>>())]
            }
            None => vec![Frame::chain(body), Frame::chain(&body.iter().rev().copied().collect::<Vec<_>>())],
        };
        let tail = Tail {
            word: if within { "oyl".into() } else { word.into() },
            locate: if within { Locate::Never } else { Locate::Needed },
            at: at.clone(),
            skip,
            claims,
            cites: true,
            ..Tail::none()
        };
        let named = self.best(frames.into_iter().map(|frame| (frame, tail.clone())).collect());
        let (_, mut piece): (Key, Piece) = match named {
            Ok(named) => named,
            Err(Fail::Limit) => return Err(Fail::Limit),
            Err(_) => return Ok(None),
        };
        // En un brazo no se dice cuál de las dos puntas mira hacia dentro: han de ser la misma.
        if arm && !piece.parts.is_empty() {
            return Ok(None);
        }
        piece.compound |= !within;
        let label = |end: usize| {
            let index = ends.iter().position(|one| *one == end).unwrap_or(0);
            piece.atoms.iter().find(|one| one.0 == at[index]).map(|one| one.1.clone())
        };
        let mut said: Vec<(Option<Label>, Exit)> = joints.iter().map(|one| (label(one.0), *one)).collect();
        if arm && body.iter().any(|atom| self.ring(*atom)) && !self.same_places(&piece, &at) {
            return Ok(None);
        }
        said.sort_by(|one, two| one.0.cmp(&two.0));
        Ok(Some((piece, said.into_iter().map(|one| one.1).collect())))
    }

    /// Si las dos posiciones de un anillo son la misma: las de un benceno lo son siempre.
    fn same_places(&self, piece: &Piece, at: &[usize]) -> bool {
        let atoms: Vec<(usize, Label)> = piece.atoms.clone();
        atoms.len() == 6 && atoms.iter().all(|(atom, _)| self.z(*atom) == 6) && at.len() == 2
    }

    /// Los de un tramo de dos elementos que se alternan, enteros dentro de la unión.
    fn alternate(&self, start: usize, spine: &BTreeSet<usize>) -> Option<Vec<usize>> {
        let all = self.pool.hetero(self.m, usize::MAX, start);
        let fits = |path: &Vec<usize>| {
            path.iter().all(|atom| spine.contains(atom)) && self.z(path[0]) != self.z(path[1])
        };
        all.into_iter().filter(fits).max_by_key(Vec::len)
    }

    /// «Carbonil», «sulfonil» o «sulfinil», si es un átomo con sus oxígenos y nada más.
    fn oxo_word(&self, atom: usize) -> Option<&'static str> {
        if self.ring(atom) || self.charge(atom) != 0 {
            return None;
        }
        let links = self.links(atom);
        let oxygens = links
            .iter()
            .filter(|(o, order)| *order == 2 && self.end(*o) && self.charge(*o) == 0)
            .collect::<Vec<_>>();
        let all = |z: u8| oxygens.iter().all(|(o, _)| self.z(*o) == z);
        if oxygens.is_empty() || links.len() != oxygens.len() + 2 {
            return None;
        }
        Some(match (self.z(atom), oxygens.len()) {
            (6, 1) if all(8) => "carbonyl",
            (6, 1) if all(16) => "carbonothioyl",
            (16, 2) if all(8) => "sulfonyl",
            (16, 1) if all(8) => "sulfinyl",
            (6, 1) if all(7) && self.others(oxygens[0].0, atom).is_empty() => "carbonimidoyl",
            _ => return None,
        })
    }

    /// Los trozos desde el centro hacia un progenitor, juntos: «etano-2,1-diiloxi». Devuelve también la
    /// salida a la que llega y si es un trozo solo que admite «di».
    fn arm(
        &self,
        segments: &[Segment],
        joints: &[Vec<(usize, usize, Option<usize>)>],
        (center, first): (usize, (usize, usize, Option<usize>)),
        cited: &BTreeSet<Site>,
    ) -> Named<Option<(Piece, Vec<Exit>, bool)>> {
        let (mut from, mut joint) = (center, first);
        let (mut text, mut depth, mut parts) = (String::new(), 0, Vec::new());
        let (mut count, mut plain) = (0, true);
        while let Some(index) = joint.2 {
            let out: Vec<_> = joints[index].iter().filter(|one| one.2 != Some(from)).copied().collect();
            let Some(next) = out.first().copied() else { return Ok(None) };
            if out.len() > 1 && out.iter().any(|one| one.2.is_some()) {
                return Ok(None);
            }
            let mut ways = vec![(joint.1, joint.0)];
            ways.extend(out.iter().map(|one| (one.0, one.1)));
            // La configuración de una unión la escribe una vez el de dentro, y la del progenitor, él.
            let inner = next.2.is_some().then_some((next.0, next.1));
            let mut silent = self.by_parent(&ways[1..], cited);
            silent.extend(ways[..1].iter().filter(|one| Some(**one) != inner));
            silent.retain(|one| Some(*one) != inner);
            let Some((mut piece, said)) = self.segment(&segments[index], &ways, &silent, true)? else {
                return Ok(None);
            };
            // El enlace de dentro ya lo cuenta el trozo de antes.
            piece.claims.bonds.retain(|bond| (bond.0, bond.1) != ways[0]);
            count += 1;
            plain &= piece.parts.is_empty()
                && !matches!(segments[index].kind, Kind::Hetero | Kind::Oxo(_) | Kind::Diacyl(..));
            plain &= segments[index].atoms.len() > 1;
            let word = if piece.parts.is_empty() || (next.2.is_none() && count == 1) {
                depth = depth.max(piece.depth);
                piece.text.clone()
            } else {
                depth = depth.max(piece.depth + 1);
                enclosed(&piece.text, piece.depth)
            };
            text = super::words::joined(&text, &word);
            // La unión con el trozo de antes la cuenta éste; la de fuera, el último.
            parts.push((Label::default(), Rc::new(piece)));
            if next.2.is_none() {
                let whole = self.plain(text, Claims::default());
                let piece = Piece { depth, compound: true, parts, ..whole };
                let ends = said.into_iter().filter(|exit| *exit != ways[0]).collect();
                return Ok(Some((piece, ends, count == 1 && plain)));
            }
            (from, joint) = (index, next);
        }
        Ok(None)
    }

    /// Las salidas cuya configuración ya escribe el progenitor.
    fn by_parent(&self, exits: &[Exit], cited: &BTreeSet<Site>) -> Vec<Exit> {
        let told =
            |one: &Exit| self.m.bond_between(one.0, one.1).is_some_and(|b| cited.contains(&Site::Bond(b)));
        exits.iter().copied().filter(told).collect()
    }

    /// El nombre de un trozo con sus valencias libres y el orden en que las dice. Si es de un brazo, sólo
    /// cuenta la unión del lado de dentro y dice primero ese localizador: «etano-2,1-diil».
    fn segment(
        &self,
        segment: &Segment,
        joints: &[Exit],
        silent: &[Exit],
        arm: bool,
    ) -> Named<Option<(Piece, Vec<Exit>)>> {
        let order = |one: &Exit| {
            self.links(one.0).into_iter().find(|(other, _)| *other == one.1).map_or(0, |(_, order)| order)
        };
        let orders: Vec<i32> = joints.iter().map(order).collect();
        // Un enlace lo cuenta un solo trozo: el de un brazo, los dos suyos hacia fuera; el centro, sólo los
        // que salen a un progenitor cuando no hay brazos.
        let told: Vec<&Exit> = joints.iter().collect();
        let mut claims = Claims::default();
        for (exit, order) in told.iter().zip(&orders) {
            claims.bonds.push((exit.0, exit.1, Order::Of(*order)));
        }
        let skip: Vec<Exit> = joints.to_vec();
        let first = segment.atoms[0];
        if let Kind::Diacyl(body, ends, word) = &segment.kind {
            return self.diacyl(body, *ends, word, joints, arm);
        }
        if let Kind::Oxo(word) = segment.kind {
            let center = match (self.z(first), word) {
                (16, "sulfonyl") => Told::new(16).valence(6),
                (16, _) => Told::new(16).valence(4),
                (z, _) => Told::new(z),
            };
            claims.atoms.push((first, center));
            for (oxygen, order) in self.links(first).into_iter().filter(|(_, order)| *order == 2) {
                let z = match word {
                    "carbonothioyl" => 16,
                    "carbonimidoyl" => 7,
                    _ => 8,
                };
                claims.atoms.push((oxygen, Told::new(z)));
                claims.bonds.push((first, oxygen, Order::Of(order)));
            }
            let bonds = self.links(first).into_iter().filter_map(|(x, _)| self.m.bond_between(first, x));
            let mut sites = bonds.map(Site::Bond).chain([Site::Atom(first)]);
            if sites.any(|site| self.letters.contains_key(&site)) {
                return Ok(None);
            }
            return Ok(Some((self.plain(word, claims), joints.to_vec())));
        }
        let frames: Vec<Frame> = match (&segment.kind, self.z(first), segment.atoms.len()) {
            (Kind::Ring(system), _, _) => self.system_frames(*system).to_vec(),
            (Kind::Pair(frames), _, _) => frames.clone(),
            (Kind::Chain, _, _) => {
                let outside: Vec<usize> = joints.iter().map(|one| one.1).collect();
                let chains = self.longest_through(&segment.atoms, &outside)?;
                chains.iter().map(|path| Frame::chain(path)).collect()
            }
            (_, 8, 1 | 2) if orders.iter().all(|one| *one == 1) => {
                claims.atoms.extend(segment.atoms.iter().map(|atom| (*atom, Told::new(8))));
                if let [one, two] = segment.atoms[..] {
                    claims.bonds.push((one, two, Order::Of(1)));
                }
                let marked = segment.atoms.iter().any(|atom| self.m.atom(*atom).isotope.is_some());
                let word = if segment.atoms.len() == 1 { "oxy" } else { "peroxy" };
                return Ok((!marked).then(|| (self.plain(word, claims), joints.to_vec())));
            }
            (_, z, 1) => {
                let name = match z {
                    7 => "azane",
                    16 => "sulfane",
                    34 => "selane",
                    52 => "tellane",
                    _ => match lonely(z) {
                        Some(name) => name,
                        None => return Ok(None),
                    },
                };
                vec![Frame::whole(&segment.atoms, name)]
            }
            _ => chain_frames(self.m, &segment.atoms),
        };
        if segment.atoms.iter().any(|atom| self.charge(*atom) != 0) {
            return Ok(None);
        }
        let word = match (
            orders.iter().filter(|one| **one == 1).count(),
            orders.iter().filter(|one| **one == 2).count(),
        ) {
            (_, 0) => "yl",
            (0, 2) => "ylidene",
            (1, 1) if segment.atoms.len() == 1 => "ylylidene",
            _ => return Ok(None),
        };
        let mixed = word == "ylylidene";
        let at: Vec<usize> = if mixed { vec![first] } else { joints.iter().map(|one| one.0).collect() };
        let tail = Tail {
            word: word.into(),
            locate: Locate::Always,
            at: at.clone(),
            pulls: orders.contains(&2) || at.iter().any(|atom| self.ring(*atom) && self.z(*atom) == 7),
            skip,
            claims,
            cites: true,
            silent: silent.to_vec(),
            ..Tail::none()
        };
        // La valencia de fuera, la más baja si se puede elegir.
        let sorted = |frame: &Frame, atoms: &[usize]| {
            let mut all: Vec<Label> = atoms.iter().filter_map(|atom| frame.label(*atom).cloned()).collect();
            all.sort();
            all
        };
        let places = |frame: &Frame| {
            (sorted(frame, &at), sorted(frame, if arm { &at[at.len().min(1)..] } else { &[] }))
        };
        let Some(lowest) = frames.iter().map(places).min() else { return Ok(None) };
        let options: Vec<(Frame, Tail)> = frames
            .into_iter()
            .filter(|frame| places(frame) == lowest)
            .map(|frame| (frame, tail.clone()))
            .collect();
        let (_, mut piece): (Key, Piece) = match self.best(options) {
            Ok(named) => named,
            Err(Fail::Limit) => return Err(Fail::Limit),
            Err(_) => return Ok(None),
        };
        piece.text = shortened(&piece.text);
        let label = |atom: usize| piece.atoms.iter().find(|one| one.0 == atom).map(|one| one.1.clone());
        let mut said: Vec<(Option<Label>, Exit)> = joints.iter().map(|one| (label(one.0), *one)).collect();
        // En un brazo va primero la valencia de dentro: «etano-2,1-diil», «piridazina-4,3,5-triil».
        let listed_now: Option<Vec<Label>> = said.iter().map(|one| one.0.clone()).collect();
        if let Some(labels) = listed_now.filter(|labels| arm && labels.len() > 1) {
            let (inner, mut rest) = (labels[0].clone(), labels[1..].to_vec());
            rest.sort();
            let mut all = labels;
            all.sort();
            let wanted: Vec<Label> = std::iter::once(inner).chain(rest).collect();
            if wanted != all {
                let now = format!("{}-", listed(&all));
                match piece.text.rfind(&now) {
                    Some(start) => {
                        piece.text.replace_range(start..start + now.len(), &format!("{}-", listed(&wanted)));
                    }
                    None => return Ok(None),
                }
            }
        }
        said.sort_by(|one, two| one.0.cmp(&two.0));
        Ok(Some((piece, said.into_iter().map(|one| one.1).collect())))
    }
}

/// Los polivalentes que tienen su propia palabra (P-29.3, P-29.6, P-62.2.5).
fn shortened(text: &str) -> String {
    if let Some(front) = text.strip_suffix("methanediyl") {
        return format!("{front}methylene");
    }
    if text == "azanetriyl" {
        return "nitrilo".into();
    }
    for at in ["1,2", "1,3", "1,4"] {
        if let Some(front) = text.strip_suffix(&format!("benzene-{at}-diyl")) {
            return super::words::joined(front, &format!("{at}-phenylene"));
        }
    }
    text.to_owned()
}

/// Junta la unión y los progenitores: «4,4'-oxidi(…)», «2,2'-metilenobis(2-bromo…)».
fn repeated(linker: Piece, units: &[&Piece], unit: &Unit<'_>) -> Option<Piece> {
    let count = units.len();
    let first = units[0];
    let (front, rest) = first.text.split_once(MARK)?;
    let rest = rest.trim_start_matches('-');
    let (at, _) = first.parts.iter().find(|(_, part)| part.text == MARK)?;
    // «3,3'-oxidibenzoato de dimetilo»: los alcoholes van delante de todo (P-65.6.3.3.2.2.1).
    let (alkyl, front) = match front.rsplit_once(' ') {
        Some((_, front)) => {
            let own: Vec<&(Label, Rc<Piece>)> = first
                .parts
                .iter()
                .filter(|(_, part)| first.text.starts_with(&format!("{} ", part.text)))
                .collect();
            let [(_, one)] = own[..] else { return None };
            (format!("{} ", super::parent::alike(one, count)), front)
        }
        None => (String::new(), front),
    };
    // Lo que va delante de la marca es su localizador, y quizá la configuración.
    let located = front.ends_with('-') && front.contains(|c: char| c.is_ascii_digit() || c == 'N');
    let digits = at.to_string();
    let before = if located { front.strip_suffix(&format!("{digits}-"))? } else { front };
    if before.contains(' ')
        || rest.matches(' ').count() > usize::from(rest.ends_with(" acid") || rest.ends_with("amide"))
    {
        return None;
    }
    // «(2S,2'S)-2,2'-{…}dipropanoico»: la configuración de cada copia va delante de todo.
    let (own, before) = match before.strip_prefix('(').and_then(|text| text.split_once(")-")) {
        // Sin número no se sabe de quién es cada uno: se queda dentro, «bis[(E)-metanotiol]».
        Some((own, after)) if own.split(',').all(|mark| is_descriptor(mark) && mark.len() > 1) => {
            (own, after)
        }
        _ => ("", before),
    };
    let series = first.atoms.iter().map(|(_, label)| label.series()).max().unwrap_or(1);
    let front = match own {
        "" => String::new(),
        own => {
            let copies = (0..count).map(|copy| {
                let primes = "'".repeat(copy * series);
                let marks = own.split(',').map(|mark| {
                    let (at, letter) = mark.split_at(mark.len() - 1);
                    format!("{at}{primes}{letter}")
                });
                marks.collect::<Vec<_>>().join(",")
            });
            format!("({})-", copies.collect::<Vec<_>>().join(","))
        }
    };
    let body = format!("{before}{rest}");
    let mono = first.atoms.len() == 1 && !at.is_nitrogen() || *at == Label::default() && !at.is_nitrogen();
    let silent = mono || (at.is_letter() && !at.is_nitrogen() && !located);
    let labels: Vec<Label> = (0..count).map(|index| at.repeated(index, unit.nitrogens, series)).collect();
    let parts =
        first.parts.iter().filter(|(_, part)| part.text != MARK).count() - usize::from(!alkyl.is_empty());
    let substituted = parts > 0 || before.contains('(') || body.contains("hydro");
    // «Bis(1-azaciclododecano)»: una cifra delante se confundiría con el multiplicador.
    let simple = unit.simple && !body.starts_with(|c: char| c.is_ascii_digit());
    let plain = !substituted && simple && !misread(&body);
    let bare = plain && !body.contains(|c: char| !c.is_ascii_lowercase() && c != ' ');
    let depth = first.depth;
    let (repeated, depth) = match (bare, substituted || !simple) {
        (true, _) => (format!("{}{body}", times(count)), 0),
        (false, true) => (format!("{}{}", times_complex(count), enclosed(&body, depth)), depth + 1),
        (false, false) => (format!("{}{}", times(count), enclosed(&body, depth)), depth + 1),
    };
    let wide = linker.compound || linker.text.contains(|c: char| !c.is_ascii_lowercase());
    let link = if wide { enclosed(&linker.text, linker.depth) } else { linker.text.clone() };
    let text = if silent {
        format!("{alkyl}{front}{link}{repeated}")
    } else {
        format!("{alkyl}{front}{}-{link}{repeated}", listed(&labels))
    };
    let depth = depth.max(linker.depth + usize::from(wide));
    // El número de cada átomo lleva las primas de su copia.
    let atoms = units.iter().enumerate().flat_map(|(index, one)| {
        one.atoms.iter().map(move |(atom, label)| (*atom, label.clone().prime(index * series)))
    });
    let atoms = atoms.collect();
    let mut all = vec![(Label::default(), Rc::new(linker))];
    for one in units {
        let mut own = (*one).clone();
        own.parts.retain(|(_, part)| part.text != MARK);
        own.text = first.text.replace(MARK, "");
        // Los números de las copias los da el nombre entero, con sus primas.
        own.atoms.clear();
        all.push((at.clone(), Rc::new(own)));
    }
    let alternative = first.alternative;
    // Los descriptores de la unión y los de una copia, una vez.
    let once = Some(format!("{link} {}", first.text.replace(MARK, "")));
    Some(Piece {
        text,
        depth,
        compound: true,
        atoms,
        claims: Claims::default(),
        parts: all,
        alternative,
        once,
    })
}

/// «2R», «1E», «R»: la configuración de una posición.
fn is_descriptor(mark: &str) -> bool {
    let (at, letter) = mark.split_at(mark.len().saturating_sub(1));
    matches!(letter, "R" | "S" | "r" | "s" | "E" | "Z" | "M" | "P")
        && at.chars().all(|c| (c.is_ascii_alphanumeric() && !c.is_ascii_uppercase()) || "^{}".contains(c))
}

/// Todos, los que cuelgan del mismo átomo y las parejas, de más a menos.
fn subsets(same: &[&(usize, Exit, Piece)]) -> Vec<Vec<usize>> {
    let count = same.len();
    let mut out = vec![(0..count).collect::<Vec<_>>()];
    if count > 2 {
        for index in 0..count {
            let first = same[index].1 .1;
            let near: Vec<usize> = (0..count).filter(|at| same[*at].1 .1 == first).collect();
            if near.len() > 1 && near[0] == index {
                out.push(near);
            }
        }
        for one in 0..count.min(8) {
            out.extend((one + 1..count.min(8)).map(|two| vec![one, two]));
        }
        out.sort_by_key(|some| std::cmp::Reverse(some.len()));
        out.dedup();
    }
    out
}
