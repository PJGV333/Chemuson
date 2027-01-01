//! El progenitor de la molécula entera: qué grupo manda, qué esqueleto lo lleva y con qué
//! terminación. Las decisiones de P-41 y P-44 las toma el CPE sobre el grafo completo; aquí se les
//! pone la palabra.

use chemuson_cpe::characteristic::{principal, senior_parents, Characteristic, Function};
use chemuson_cpe::priorities::Candidate;

use super::build::{lonely, Builder, Fail, Key, Locate, Named, Nitrogen, Piece, Tail, OIC};
use super::cover::{Claims, Order, Site, Told};
use super::skeleton::Frame;
use super::words::Label;

/// Lo que se decidió, para poder contarlo.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Decision {
    /// La función principal, si alguna da sufijo.
    pub function: Option<Function>,
    /// Los átomos que la definen.
    pub centers: Vec<usize>,
    /// Los átomos del progenitor.
    pub parent: Vec<usize>,
}

/// Las palabras de una función: en la cadena que tiene su carbono, fuera de ella, y en el benceno.
fn words(function: Function) -> (&'static str, &'static str, Option<&'static str>) {
    match function {
        Function::Acid => ("oic acid", "carboxylic acid", Some("benzoic acid")),
        Function::Carboxylate | Function::Ester => ("oate", "carboxylate", Some("benzoate")),
        Function::Thioester => ("thioate", "carbothioate", None),
        Function::AcylHalide => ("oyl", "carbonyl", Some("benzoyl")),
        Function::Amide => ("amide", "carboxamide", Some("benzamide")),
        Function::Thioamide => ("thioamide", "carbothioamide", None),
        Function::Amidine => ("imidamide", "carboximidamide", None),
        Function::Nitrile => ("nitrile", "carbonitrile", Some("benzonitrile")),
        Function::Aldehyde => ("al", "carbaldehyde", Some("benzaldehyde")),
        Function::Ketone => ("one", "one", None),
        Function::Thioketone => ("thione", "thione", None),
        Function::Alcohol => ("ol", "ol", Some("phenol")),
        Function::Thiol => ("thiol", "thiol", None),
        Function::Amine => ("amine", "amine", Some("aniline")),
        Function::Imine => ("imine", "imine", None),
        Function::Olate => ("olate", "olate", Some("phenolate")),
        Function::Thiolate => ("thiolate", "thiolate", None),
        Function::Aminium => ("aminium", "aminium", Some("anilinium")),
        Function::Iminium => ("iminium", "iminium", None),
        Function::SulfonicAcid => ("sulfonic acid", "sulfonic acid", None),
        Function::Sulfonate | Function::SulfonicEster => ("sulfonate", "sulfonate", None),
        Function::SulfonylHalide => ("sulfonyl", "sulfonyl", None),
        Function::Sulfonamide => ("sulfonamide", "sulfonamide", None),
        Function::Anhydride
        | Function::CarbonicAcid
        | Function::CarbonicEster
        | Function::Urea
        | Function::Guanidine
        | Function::PhosphorusAcid
        | Function::PhosphorusEster
        | Function::BoronicAcid => ("", "", None),
    }
}

/// Los compuestos que conservan su nombre cuando no llevan nada puesto, y sólo entonces (P-22.1.3,
/// P-31.1.2.4, P-63.2.4): con un sustituyente vuelven a ser «metilbenceno» o «metoxibenceno».
fn kept_whole(text: &str) -> Option<&'static str> {
    Some(match text {
        "methylbenzene" => "toluene",
        "1,2-dimethylbenzene" => "1,2-xylene",
        "1,3-dimethylbenzene" => "1,3-xylene",
        "1,4-dimethylbenzene" => "1,4-xylene",
        "methoxybenzene" => "anisole",
        "ethyne" => "acetylene",
        _ => return None,
    })
}

const LOST: Fail = Fail::Unsupported("un grupo principal que no se sabe colgar de su esqueleto");

/// Los alcoholes de los ésteres, con la posición del carboxilo de cada uno.
type Alkyls = Vec<(Label, std::rc::Rc<Piece>)>;

impl Builder<'_> {
    /// El nombre de la molécula entera.
    pub fn whole(&self, found: &[Characteristic]) -> Named<(Piece, Decision)> {
        let mut senior = principal(found);
        let anionic = senior.first().is_some_and(|group| group.function.class().number < 6);
        let cation = self.cationic_rings().filter(|_| !anionic);
        if let Some(rings) = &cation {
            // P-41: un catión va por delante de cualquier sufijo neutro. El suyo se dice en el
            // esqueleto, y el sufijo es el del grupo más antiguo que ese esqueleto lleve.
            let near: Vec<Characteristic> = found
                .iter()
                .filter(|group| rings.iter().any(|ring| group.on(ring, false)))
                .cloned()
                .collect();
            senior = principal(&near);
        }
        if let Some(first) = senior.first() {
            if first.function.is_carbonic() || first.function == Function::Anhydride {
                return self.functional(&senior);
            }
        }
        if senior.is_empty() && cation.is_none() {
            if let Some(named) = self.heteroatomic() {
                return named;
            }
        }
        let extra = self.extras();
        let parents =
            senior_parents(self.m, found, &senior, extra.iter().map(|(one, _)| one.clone()).collect());
        if !parents.complete {
            return Err(Fail::Limit);
        }
        let mut candidates = parents.candidates;
        if let Some(rings) = cation {
            let on = |one: &Candidate| senior.iter().filter(|group| group.on(one, false)).count();
            let most = rings.iter().map(on).max().unwrap_or(0);
            candidates = rings.into_iter().filter(|one| on(one) == most).collect();
        }
        if parents.carried == 0 && !senior.is_empty() && candidates.is_empty() {
            return Err(LOST);
        }
        let mut best: Option<(Key, Piece, Decision)> = None;
        let mut failed = Fail::Unsupported("una molécula sin un esqueleto que este motor sepa nombrar");
        for candidate in &candidates {
            let groups: Vec<&Characteristic> =
                senior.iter().filter(|group| group.on(candidate, parents.outside)).collect();
            for frame in self.numbered(candidate, &extra) {
                match self.with_groups(&frame, &groups, parents.outside) {
                    Ok((key, piece)) => {
                        if best.as_ref().is_none_or(|(old, _, _)| key < *old) {
                            let decision = Decision {
                                function: groups.first().map(|group| group.function),
                                centers: groups.iter().map(|group| group.center).collect(),
                                parent: frame.atoms.iter().map(|(atom, _)| *atom).collect(),
                            };
                            best = Some((key, piece, decision));
                        }
                    }
                    Err(Fail::Limit) => return Err(Fail::Limit),
                    Err(why) => failed = why,
                }
            }
        }
        let (_, mut piece, decision) = best.ok_or(failed)?;
        if let Some(kept) = kept_whole(&piece.text) {
            piece.text = kept.into();
        }
        Ok((piece, decision))
    }

    /// Los anillos con más cationes en su esqueleto, si hay alguno que no compense un vecino.
    fn cationic_rings(&self) -> Option<Vec<Candidate>> {
        let cations = |one: &Candidate| {
            let charged = one.atoms.iter().filter(|atom| {
                self.charge(**atom) > 0 && self.links(**atom).iter().all(|(near, _)| self.charge(*near) >= 0)
            });
            charged.count()
        };
        let rings = chemuson_cpe::characteristic::ring_systems(self.m);
        let most = rings.iter().map(cations).max().filter(|most| *most > 0)?;
        Some(rings.into_iter().filter(|one| cations(one) == most).collect())
    }

    /// Los conjuntos de dos anillos iguales, como candidatos.
    fn extras(&self) -> Vec<(Candidate, Vec<Frame>)> {
        let mut out = Vec::new();
        for (one, two, link) in self.assemblies() {
            let frames = self.assembly_frames(one, two, link);
            if !frames.is_empty() {
                let mut atoms = [self.system_atoms(one), self.system_atoms(two)].concat();
                atoms.sort_unstable();
                out.push((Candidate { atoms, ring: true, rings: 2 }, frames));
            }
        }
        out
    }

    fn numbered(&self, one: &Candidate, extra: &[(Candidate, Vec<Frame>)]) -> Vec<Frame> {
        if !one.ring {
            let back: Vec<usize> = one.atoms.iter().rev().copied().collect();
            return vec![Frame::chain(&one.atoms), Frame::chain(&back)];
        }
        // Un anillo que es la mitad de un bifenilo se nombra con la otra mitad (P-28.2).
        let whole = extra.iter().find(|(both, _)| one.atoms.iter().all(|atom| both.atoms.contains(atom)));
        match (whole, self.system_of(one.atoms[0])) {
            (Some((_, frames)), _) => frames.clone(),
            (None, Some(system)) => self.system_frames(system).to_vec(),
            _ => Vec::new(),
        }
    }

    /// Sin grupo principal, un heteroátomo que pueda ser progenitor va antes que el carbono
    /// (P-44.1.2): fosfanos, silanos, hidracinas, diacenos.
    fn heteroatomic(&self) -> Option<Named<(Piece, Decision)>> {
        let mut options: Vec<Frame> = Vec::new();
        let free = |atom: usize| !self.ring(atom) && self.charge(atom) == 0;
        let count = self.m.atom_count();
        for a in (0..count).filter(|a| self.z(*a) == 7 && free(*a)) {
            for (b, order) in self.links(a) {
                let single =
                    |atom: usize, other: usize| self.others(atom, other).iter().all(|(_, o)| *o == 1);
                if self.z(b) != 7 || !free(b) || order > 2 || (order == 2 && !(single(a, b) && single(b, a)))
                {
                    continue;
                }
                // Un nitroso o un nitro no son diacenos ni hidracinas.
                if [a, b].iter().any(|n| self.links(*n).iter().any(|(o, k)| self.z(*o) == 8 && *k == 2)) {
                    continue;
                }
                options.push(Frame::whole(&[a, b], if order == 1 { "hydrazine" } else { "diazene" }));
            }
        }
        for z in [15, 14, 32, 50, 5] {
            if options.is_empty() {
                let these = (0..count).filter(|atom| self.z(*atom) == z && free(*atom));
                options.extend(these.filter_map(|atom| lonely(z, 0).map(|name| Frame::whole(&[atom], name))));
            }
        }
        if options.is_empty() {
            return None;
        }
        let options = options.into_iter().map(|frame| (frame, Tail::none())).collect();
        // Si por ahí no sale, queda el camino del carbono.
        let (_, piece) = self.best(options).ok()?;
        let parent = piece.atoms.iter().map(|(atom, _)| *atom).collect();
        Some(Ok((piece, Decision { function: None, centers: Vec::new(), parent })))
    }

    fn with_groups(&self, frame: &Frame, groups: &[&Characteristic], outside: bool) -> Named<(Key, Piece)> {
        let Some(first) = groups.first() else { return self.best(vec![(frame.clone(), Tail::none())]) };
        let (tail, alkyls, halide) = self.ending(frame, groups, first.function, outside)?;
        let places = tail.at.clone();
        let (mut key, mut piece) = self.best(vec![(frame.clone(), tail)])?;
        if let Some(halide) = halide {
            let count = super::words::times(groups.len());
            piece.text = format!("{} {count}{halide}", piece.text);
        }
        if !alkyls.is_empty() {
            // «Propanodioato de etilo y metilo»: cambiarlos de sitio da lo mismo.
            let even = piece.parts.is_empty()
                && groups.len() == 2
                && (!frame.ring || self.same_kind(frame, &places));
            piece = if even && first.function == Function::Ester {
                self.spelled(piece, alkyls)
            } else {
                self.with_alkyls(piece, alkyls)
            };
        }
        key.text.clone_from(&piece.text);
        Ok((key, piece))
    }

    /// Los alcoholes de un éster, delante y separados: «etil metil …».
    fn with_alkyls(&self, mut piece: Piece, alkyls: Alkyls) -> Piece {
        let mut alkyls = alkyls;
        let same = alkyls.windows(2).all(|pair| pair[0].1.text == pair[1].1.text);
        let front = if same {
            let one = &alkyls[0].1;
            let text = match (alkyls.len(), one.compound) {
                (1, _) => one.text.clone(),
                (many, true) => {
                    let inside = super::words::enclosed(&one.text, one.depth);
                    let substituted = !one.parts.is_empty();
                    let times = if substituted { super::words::times_complex } else { super::words::times };
                    format!("{}{inside}", times(many))
                }
                (many, false) if super::words::misread(&one.text) => {
                    format!("{}({})", super::words::times(many), one.text)
                }
                (many, false) if one.text.starts_with("tert-") => {
                    format!("{}-{}", super::words::times(many), one.text)
                }
                (many, false) => format!("{}{}", super::words::times(many), one.text),
            };
            text
        } else {
            alkyls.sort_by_key(|(at, one)| (super::words::alphabetical(&one.text), at.clone()));
            let written = alkyls.iter().map(|(at, one)| {
                let inside = if one.compound {
                    super::words::enclosed(&one.text, one.depth)
                } else {
                    one.text.clone()
                };
                format!("{at}-{inside}")
            });
            written.collect::<Vec<_>>().join(" ")
        };
        piece.text = format!("{front} {}", piece.text);
        piece.parts.extend(alkyls);
        piece
    }

    /// La terminación de estos grupos sobre este esqueleto.
    fn ending(
        &self,
        frame: &Frame,
        groups: &[&Characteristic],
        function: Function,
        outside: bool,
    ) -> Named<(Tail, Alkyls, Option<&'static str>)> {
        let (inner, outer, on_benzene) = words(function);
        let within = groups[0].inside && !frame.ring && !outside;
        let double =
            matches!(function, Function::Ketone | Function::Thioketone | Function::Imine | Function::Iminium);
        let mut tail = Tail {
            word: if within { inner } else { outer }.into(),
            on_benzene,
            locate: match (within, outer) {
                (true, _) => Locate::Never,
                (_, word) if word.starts_with("carb") || word.starts_with("sulf") => Locate::Needed,
                _ if frame.is_benzene() => Locate::Needed,
                _ => Locate::Always,
            },
            pulls: double,
            cites: true,
            ..Tail::none()
        };
        let mut alkyls: Alkyls = Vec::new();
        let mut halide: Option<&'static str> = None;
        for group in groups {
            let center = group.center;
            let place = if within {
                center
            } else {
                let place = group.hangs.iter().copied().find(|atom| frame.has(*atom)).ok_or(LOST)?;
                tail.skip.push((place, center));
                let order = self.links(place).iter().find(|(o, _)| *o == center).map_or(1, |(_, o)| *o);
                debug_assert!(double == (order == 2));
                tail.claims.bonds.push((place, center, Order::Of(if double { 2 } else { 1 })));
                let bound = if self.z(center) == 16 && groups[0].atoms.len() > 1 { 6 } else { 0 };
                let told = Told::charged(self.z(center), self.charge(center));
                tail.claims.atoms.push((center, if bound == 6 { told.valence(6) } else { told }));
                if self.ring(place) && self.z(place) == 7 {
                    tail.pulls = true;
                }
                place
            };
            tail.at.push(place);
            for atom in group.atoms.iter().copied().filter(|atom| *atom != center) {
                let order = self.links(center).iter().find(|(o, _)| *o == atom).map_or(0, |(_, o)| *o);
                tail.skip.push((center, atom));
                tail.claims.bonds.push((center, atom, Order::Of(order)));
                tail.claims.atoms.push((atom, Told::charged(self.z(atom), self.charge(atom))));
            }
            // Lo que llevan los heteroátomos del grupo.
            let label = frame.label(place).cloned().unwrap_or_default();
            match function {
                Function::Ester | Function::Thioester | Function::SulfonicEster => {
                    let bridge = group.atoms.iter().copied().filter(|a| *a != center).find(|a| !self.end(*a));
                    let bridge = bridge.ok_or(LOST)?;
                    let (far, _) = *self.others(bridge, center).first().ok_or(LOST)?;
                    alkyls.push((label, self.branch(bridge, far, false)?));
                }
                Function::AcylHalide | Function::SulfonylHalide => {
                    let atom = group.atoms.iter().copied().find(|a| matches!(self.z(*a), 9 | 17 | 35 | 53));
                    let word = match atom.map(|a| self.z(a)).ok_or(LOST)? {
                        9 => "fluoride",
                        17 => "chloride",
                        35 => "bromide",
                        _ => "iodide",
                    };
                    if halide.is_some_and(|old| old != word) {
                        return Err(Fail::Unsupported("un haluro de acilo con dos halógenos distintos"));
                    }
                    halide = Some(word);
                }
                Function::Amide | Function::Thioamide | Function::Sulfonamide | Function::Amidine => {
                    for atom in group.atoms.iter().copied().filter(|a| self.z(*a) == 7) {
                        let double = self.links(center).iter().any(|(o, order)| *o == atom && *order == 2);
                        tail.skip.push((atom, center));
                        tail.nitrogens.push(Nitrogen { atom, at: place, primes: usize::from(double) });
                        let bond = self.m.bond_between(center, atom).map(Site::Bond);
                        if double && !within {
                            tail.claims.sites.extend(bond.filter(|site| self.letters.contains_key(site)));
                        }
                    }
                }
                Function::Amine | Function::Aminium | Function::Imine | Function::Iminium => {
                    tail.skip.push((center, place));
                    tail.nitrogens.push(Nitrogen { atom: center, at: place, primes: 0 });
                }
                _ => {}
            }
        }
        if function == Function::Thioester && alkyls.len() > 1 {
            return Err(Fail::Unsupported("más de un tioéster"));
        }
        if function == Function::Thioester {
            alkyls = alkyls.into_iter().map(|(at, one)| (at, self.lettered(&one, "S"))).collect();
        }
        Ok((tail, alkyls, halide))
    }

    /// «S-metil», para el alcohol de un tioéster.
    fn lettered(&self, one: &Piece, letter: &str) -> std::rc::Rc<Piece> {
        let inside =
            if one.compound { super::words::enclosed(&one.text, one.depth) } else { one.text.clone() };
        std::rc::Rc::new(Piece { text: format!("{letter}-{inside}"), compound: false, ..one.clone() })
    }

    /// Los que no cuelgan de ningún esqueleto: ureas, guanidinas, carbamatos, carbonatos, anhídridos.
    fn functional(&self, senior: &[Characteristic]) -> Named<(Piece, Decision)> {
        type Rank = (usize, Vec<Label>, String);
        let mut best: Option<(Rank, Piece, Decision)> = None;
        let mut failed = LOST;
        for group in senior {
            let named = if group.function == Function::Anhydride {
                self.anhydride(group).map(|piece| vec![(Vec::new(), piece)])
            } else if group.function.is_phosphorus() {
                self.phosphoric(group).map(|piece| vec![(Vec::new(), piece)])
            } else if group.function == Function::BoronicAcid {
                self.boronic(group).map(|piece| vec![(Vec::new(), piece)])
            } else {
                self.carbonic(group)
            };
            match named {
                Err(Fail::Limit) => return Err(Fail::Limit),
                Err(why) => failed = why,
                Ok(options) => {
                    for (cited, piece) in options {
                        // Con más sustituyentes, menos queda por decir dentro de cada uno (P-45.2.1).
                        let key = (usize::MAX - piece.parts.len(), cited, piece.text.clone());
                        if best.as_ref().is_none_or(|(old, _, _)| key < *old) {
                            let decision = Decision {
                                function: Some(group.function),
                                centers: vec![group.center],
                                parent: group.atoms.clone(),
                            };
                            best = Some((key, piece, decision));
                        }
                    }
                }
            }
        }
        best.map(|(_, piece, decision)| (piece, decision)).ok_or(failed)
    }

    fn anhydride(&self, group: &Characteristic) -> Named<Piece> {
        let c = group.center;
        let bridge = group.atoms.iter().copied().find(|o| *o != c && !self.end(*o)).ok_or(LOST)?;
        let (far, _) = *self.others(bridge, c).first().ok_or(LOST)?;
        let mut sides = [self.acyl(bridge, c, OIC)?, self.acyl(bridge, far, OIC)?];
        sides.sort_by_key(|side| super::words::alphabetical(&side.text));
        let word = |side: &Piece| side.text.trim_end_matches(" acid").to_owned();
        let (one, two) = (word(&sides[0]), word(&sides[1]));
        let text = if one == two { format!("{one} anhydride") } else { format!("{one} {two} anhydride") };
        let claims = Claims { atoms: vec![(bridge, Told::new(8))], ..Claims::default() };
        let whole = self.plain(text, claims);
        let parts = sides.into_iter().map(|side| (Label::default(), std::rc::Rc::new(side))).collect();
        Ok(Piece { parts, ..whole })
    }

    /// Los ácidos y ésteres del fósforo(V): fosfatos, fosfonatos y fosfinatos (P-67.1.2).
    fn phosphoric(&self, group: &Characteristic) -> Named<Piece> {
        let p = group.center;
        let mut claims = Claims { atoms: vec![(p, Told::new(15).valence(5))], ..Claims::default() };
        let (mut alkyls, mut hydrogens, mut bodies): (Alkyls, usize, Vec<_>) = (Vec::new(), 0, Vec::new());
        for (atom, order) in self.links(p) {
            if self.z(atom) == 6 || self.ring(atom) {
                bodies.push(self.branch(p, atom, false)?);
                continue;
            }
            claims.atoms.push((atom, Told::new(8)));
            claims.bonds.push((p, atom, Order::Of(order)));
            if order == 1 {
                match self.others(atom, p)[..] {
                    [(far, _)] => alkyls.push((Label::default(), self.branch(atom, far, false)?)),
                    _ => hydrogens += 1,
                }
            }
        }
        let site = Site::Atom(p);
        if self.letters.contains_key(&site) {
            claims.sites.push(site);
        }
        let word = match bodies.len() {
            0 => "phosph",
            1 => "phosphon",
            _ => "phosphin",
        };
        if alkyls.is_empty() {
            let end = if bodies.is_empty() { "oric acid" } else { "ic acid" };
            return Ok(self.with_letters(self.before(bodies, &format!("{word}{end}"), claims)));
        }
        let mut piece = self.with_letters(self.before(bodies, &format!("{word}ate"), claims));
        if hydrogens > 0 {
            piece.text = format!("{}hydrogen {}", super::words::times(hydrogens), piece.text);
        }
        Ok(self.spelled(piece, alkyls))
    }

    fn boronic(&self, group: &Characteristic) -> Named<Piece> {
        let b = group.center;
        let mut claims = Claims { atoms: vec![(b, Told::new(5))], ..Claims::default() };
        let mut body = Vec::new();
        for (atom, _) in self.links(b) {
            if self.z(atom) == 6 {
                body.push(self.branch(b, atom, false)?);
            } else {
                claims.atoms.push((atom, Told::new(8)));
                claims.bonds.push((b, atom, Order::Of(1)));
            }
        }
        Ok(self.before(body, "boronic acid", claims))
    }

    fn carbonic(&self, group: &Characteristic) -> Named<Vec<(Vec<Label>, Piece)>> {
        let c = group.center;
        let mut claims = Claims { atoms: vec![(c, Told::new(6))], ..Claims::default() };
        let (mut double, mut nitrogens, mut bridges) = (0, Vec::new(), Vec::new());
        for (atom, order) in self.links(c) {
            // Las palabras de abajo sólo hablan de estos tres elementos.
            let z = [7, 8, 16].into_iter().find(|z| *z == self.z(atom)).ok_or(LOST)?;
            claims.atoms.push((atom, Told::new(z)));
            claims.bonds.push((c, atom, Order::Of(order)));
            match (z, order) {
                (_, 2) => double = atom,
                (7, _) => nitrogens.push(atom),
                _ => bridges.push(atom),
            }
        }
        let thio = self.z(double) == 16;
        let mut alkyls: Alkyls = Vec::new();
        for bridge in &bridges {
            if let Some((far, _)) = self.others(*bridge, c).first() {
                let one = self.branch(*bridge, *far, false)?;
                // Con azufre de por medio hay que decir de cuál de los dos cuelga.
                let one = match (self.z(*bridge), thio, group.function) {
                    (16, false, _) => self.lettered(&one, "S"),
                    (8, true, _) => self.lettered(&one, "O"),
                    _ => one,
                };
                alkyls.push((Label::default(), one));
            }
        }
        let sulfur = bridges.iter().any(|atom| self.z(*atom) == 16);
        let word = match group.function {
            Function::Urea if thio => "thiourea",
            Function::Urea => "urea",
            Function::Guanidine => "guanidine",
            Function::CarbonicAcid if !nitrogens.is_empty() => "carbamic acid",
            Function::CarbonicAcid if alkyls.is_empty() => "carbonic acid",
            Function::CarbonicAcid => "hydrogen carbonate",
            _ if nitrogens.is_empty() && !sulfur => "carbonate",
            _ if nitrogens.is_empty() => return Err(LOST),
            _ => match (thio, sulfur) {
                (false, false) => "carbamate",
                (true, true) => "carbamodithioate",
                _ => "carbamothioate",
            },
        };
        let mut orders = vec![nitrogens.clone()];
        if nitrogens.len() == 2 {
            orders.push(nitrogens.iter().rev().copied().collect());
        }
        let mut out = Vec::new();
        for order in orders {
            let mut order = order;
            let mut claims = claims.clone();
            if group.function == Function::Guanidine {
                order.push(double);
                let bond = self.m.bond_between(c, double).map(super::cover::Site::Bond);
                claims.sites.extend(bond.filter(|site| self.letters.contains_key(site)));
            }
            let mut parts = Vec::new();
            for (primes, n) in order.iter().enumerate() {
                for (far, _) in self.others(*n, c) {
                    parts.push((Label::nitrogen(None, primes), self.branch(*n, far, false)?));
                }
            }
            // Un solo nitrógeno, un solo sustituyente en una urea, o todo ocupado por lo mismo: no hay
            // otro isómero (P-14.3.4).
            let same =
                parts.windows(2).all(|pair: &[(Label, std::rc::Rc<Piece>)]| pair[0].1.text == pair[1].1.text);
            let full = same && order.iter().all(|n| self.hydrogens(*n) == 0);
            let one = parts.len() < 2 && group.function == Function::Urea;
            let shown = !(order.len() == 1 || one || (full && parts.len() > 2));
            let (cited, piece) = self.located(parts, word, claims, shown);
            let mut piece = self.with_letters(piece);
            if !alkyls.is_empty() {
                piece = self.spelled(piece, alkyls.clone());
            }
            out.push((cited, piece));
        }
        Ok(out)
    }

    /// Los alcoholes de un carbonato, un carbamato o un fosfato: no hay posiciones que decir.
    fn spelled(&self, mut piece: Piece, mut alkyls: Alkyls) -> Piece {
        alkyls.sort_by_key(|(_, one)| super::words::alphabetical(&one.text));
        if alkyls.windows(2).any(|pair| pair[0].1.text != pair[1].1.text) {
            let mut words: Vec<(String, usize)> = Vec::new();
            for (_, one) in &alkyls {
                let inside = if one.compound {
                    super::words::enclosed(&one.text, one.depth)
                } else {
                    one.text.clone()
                };
                match words.last_mut() {
                    Some((text, count)) if *text == inside => *count += 1,
                    _ => words.push((inside, 1)),
                }
            }
            let written = words.into_iter().map(|(text, count)| match text.starts_with(['(', '[', '{']) {
                true => format!("{}{text}", super::words::times_complex(count)),
                false => format!("{}{text}", super::words::times(count)),
            });
            piece.text = format!("{} {}", written.collect::<Vec<_>>().join(" "), piece.text);
            piece.parts.extend(alkyls);
            return piece;
        }
        self.with_alkyls(piece, alkyls)
    }
}
