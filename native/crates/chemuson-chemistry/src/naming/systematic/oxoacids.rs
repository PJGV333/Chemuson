//! Los oxoácidos de un solo átomo que no es carbono —fósforo, arsénico, antimonio, boro, azufre y
//! silicio— y lo que sale de ellos: sales, ésteres, haluros, amidas e hidracidas (P-67.1).
//!
//! La palabra se compone de la raíz que dicen los carbonos del átomo («fosforo», «fosfono», «fosfino»),
//! los infijos de lo que ocupa el sitio de un oxígeno y la terminación de la clase.

use std::rc::Rc;

use chemuson_cpe::characteristic::polyacids::{polyacid, PolyAcid};
use chemuson_cpe::characteristic::{nitric, oxo_parts, Characteristic, Doubled, Function, Joined, Oxo};

use super::affixes;
use super::build::{Builder, Fail, Named, Piece};
use super::cover::{Claims, Order, Site, Told};
use super::words::{times, Label};

const LOST: Fail = Fail::Unsupported("un oxoácido que no se sabe decir");

/// El infijo de un haluro o de lo que hace de él, de su palabra de clase.
pub fn infix(word: &str) -> Option<&'static str> {
    Some(match word {
        "fluoride" => "fluorido",
        "chloride" => "chlorido",
        "bromide" => "bromido",
        "iodide" => "iodido",
        "cyanide" => "cyanido",
        "azide" => "azido",
        "isocyanide" => "isocyanido",
        "isocyanate" => "isocyanatido",
        "isothiocyanate" => "isothiocyanatido",
        "cyanate" => "cyanatido",
        _ => return None,
    })
}

/// La raíz con «-ic» o «-ous» sin escribir.
fn stem(z: u8, bodies: usize) -> Option<&'static str> {
    Some(match (z, bodies) {
        (7, 0) => "azor",
        (7, 1) => "azon",
        (7, 2) => "azin",
        (15, 0) => "phosphor",
        (15, 1) => "phosphon",
        (15, 2) => "phosphin",
        (33, 0) => "arsor",
        (33, 1) => "arson",
        (33, 2) => "arsin",
        (51, 0) => "stibor",
        (51, 1) => "stibon",
        (51, 2) => "stibin",
        (5, 0) => "bor",
        (5, 1) => "boron",
        (5, 2) => "borin",
        (16, 0) => "sulfur",
        (34, 0) => "selen",
        (52, 0) => "tellur",
        (14, 0) => "silic",
        _ => return None,
    })
}

impl Builder<'_> {
    fn oxo_center(&self, oxo: &Oxo) -> Told {
        let z = self.z(oxo.center);
        let told = Told::charged(z, self.charge(oxo.center));
        match (z, oxo.doubles.len()) {
            (15 | 33 | 51, 1) => told.valence(5),
            (16 | 34 | 52, 2) => told.valence(6),
            (16 | 34 | 52, 1) => told.valence(4),
            _ => told,
        }
    }

    /// Los dobles y los grupos de un oxoácido apuntados, y sus nitrógenos con lo que llevan.
    fn oxo_nitrogens(&self, oxo: &Oxo, claims: &mut Claims) -> Named<Vec<(Label, Rc<Piece>)>> {
        let c = oxo.center;
        // El «=O» de un N(V) dibujado con cargas es un O⁻ con un enlace sencillo.
        if self.z(c) == 7 && self.charge(c) == 1 {
            for (_, o, _) in &oxo.doubles {
                claims.atoms.push((*o, Told::charged(8, -1)));
                claims.bonds.push((c, *o, Order::Of(1)));
            }
            return Ok(Vec::new());
        }
        let imino = self.claim_doubles(c, &oxo.doubles, claims);
        let mut amines = Vec::new();
        for n in &oxo.amines {
            claims.atoms.push((*n, Told::new(7)));
            claims.bonds.push((c, *n, Order::Of(1)));
            let others = self.others(*n, c);
            amines
                .push(others.iter().map(|(far, _)| self.branch(*n, *far, false)).collect::<Named<Vec<_>>>()?);
        }
        // La N sin prima, la de más sustituyentes: los localizadores más bajos (P-31.1.4).
        let names = |all: &[Rc<Piece>]| all.iter().map(|one| one.text.clone()).collect::<Vec<_>>();
        amines.sort_by_key(|all| (std::cmp::Reverse(all.len()), names(all)));
        for n in imino {
            let others = self.others(n, c);
            amines
                .push(others.iter().map(|(far, _)| self.branch(n, *far, false)).collect::<Named<Vec<_>>>()?);
        }
        let labelled = amines.into_iter().enumerate();
        Ok(labelled
            .flat_map(|(primes, all)| all.into_iter().map(move |one| (Label::nitrogen(None, primes), one)))
            .collect())
    }

    /// «Dimetilfosfinoílio»: el acilo de un ácido fosfínico, con su carga (P-73.2.3.1).
    fn oxo_acylium(&self, group: &Characteristic) -> Named<Piece> {
        let c = group.center;
        let doubles = self.doubles_of(c).ok_or(LOST)?;
        let told = Told::charged(self.z(c), 1).valence(4);
        let mut claims = Claims { atoms: vec![(c, told)], ..Claims::default() };
        self.claim_doubles(c, &doubles, &mut claims);
        let bodies = self.links(c).into_iter().filter(|(_, order)| *order == 1);
        let parts = bodies.map(|(body, _)| self.branch(c, body, false)).collect::<Named<Vec<Rc<Piece>>>>()?;
        let body = affixes::infixes(affixes::of(group.swap.double, &[]));
        let stem = stem(self.z(c), 2).ok_or(LOST)?;
        let word = match body.is_empty() {
            true => format!("{stem}oylium"),
            false => affixes::open(stem, &affixes::close(&body, "oylium")),
        };
        Ok(self.before(parts, &word, claims))
    }

    /// Un oxoácido o lo que sale de él.
    pub(super) fn oxoacid(&self, group: &Characteristic) -> Named<Piece> {
        if self.z(group.center) == 7 && nitric(self.m, group.center).is_some() {
            return self.nitric(group);
        }
        if group.function == Function::OxoAcylium {
            return self.oxo_acylium(group);
        }
        if let Some(acid) = polyacid(self.m, group.center) {
            return self.polyacid(group, &acid);
        }
        let oxo = oxo_parts(self.m, group.center).ok_or(LOST)?;
        let (c, z) = (oxo.center, self.z(oxo.center));
        let bodies = oxo.own();
        // «Nitrórico» y «azoroso», los dos del nitrógeno sin sustituyentes, no comparten raíz.
        let nitroric = z == 7 && bodies == 0 && !oxo.doubles.is_empty();
        let stem = if nitroric { "nitror" } else { stem(z, bodies).ok_or(LOST)? };
        let mut claims = Claims { atoms: vec![(c, self.oxo_center(&oxo))], ..Claims::default() };
        let mut parts = self.oxo_nitrogens(&oxo, &mut claims)?;
        let places = 2 * oxo.amines.len() + oxo.doubles.iter().filter(|one| one.0 == Doubled::Imido).count();
        let nitrogenous = places > 0;
        // «Hexametilfosfórico»: todo ocupado por lo mismo, no hay nada que localizar.
        let full = oxo.bodies.is_empty()
            && parts.len() == places
            && oxo.amines.len() > 1
            && parts.windows(2).all(|pair| pair[0].1.text == pair[1].1.text);
        let element = match z {
            15 => "P",
            33 => "As",
            51 => "Sb",
            5 => "B",
            7 => "N",
            _ => "S",
        };
        for body in &oxo.bodies {
            parts.push((Label::lettered(element), self.branch(c, *body, false)?));
        }
        // Lo que ocupa el sitio de los «–OH».
        let (mut singles, mut alkyls, mut acids) = (Vec::new(), Vec::new(), Vec::new());
        for (atom, joined, far) in &oxo.chalcogens {
            let told = match joined {
                Joined::Sulfur => 16,
                Joined::Selenium => 34,
                Joined::Tellurium => 52,
                _ => 8,
            };
            claims.atoms.push((*atom, Told::charged(told, self.charge(*atom))));
            claims.bonds.push((c, *atom, Order::Of(1)));
            singles.push(*joined);
            match far {
                Some(far) => {
                    let at = Label::lettered(affixes::letter(*joined));
                    alkyls.push((at, self.branch(*atom, *far, false)?));
                }
                None if self.charge(*atom) == 0 => acids.push(*joined),
                None => {}
            }
        }
        let mut halides = Vec::new();
        for one in &oxo.halides {
            let (word, more) = self.halide(c, *one)?;
            claims.atoms.extend(more.atoms);
            claims.bonds.extend(more.bonds);
            halides.push(word);
        }
        if self.letters.contains_key(&Site::Atom(c)) {
            claims.sites.push(Site::Atom(c));
        }
        // Un haluro es de clase si no hay nada más antiguo; con dos clases, la de los halógenos.
        let simple = |word: &String| matches!(&**word, "fluoride" | "chloride" | "bromide" | "iodide");
        let senior =
            |word: &String| if halides.iter().any(simple) { simple(word) } else { *word == halides[0] };
        let class: Vec<String> = match group.function {
            Function::OxoHalide => halides.iter().filter(|word| senior(word)).cloned().collect(),
            _ => Vec::new(),
        };
        let mut all: Vec<&'static str> = affixes::of(Doubled::Oxygen, &singles).collect();
        all.extend(oxo.doubles.iter().flat_map(|one| affixes::of(one.0, &[])));
        for word in halides.iter().filter(|word| group.function != Function::OxoHalide || !senior(word)) {
            all.push(infix(word).ok_or(LOST)?);
        }
        let amide = matches!(group.function, Function::OxoAmide | Function::OxoHydrazide);
        // «Sulfámico», contracción de «sulfuramídico».
        let imido = oxo.doubles.iter().any(|one| one.0 == Doubled::Imido);
        let contracted = z == 16 && !imido && oxo.doubles.len() == 2 && !amide && oxo.amines.len() == 1;
        if !amide && !contracted {
            all.extend(oxo.amines.iter().map(|_| "amido"));
        }
        let high = z == 5
            || z == 14
            || match z {
                16 | 34 | 52 => oxo.doubles.len() == 2,
                _ => oxo.doubles.len() == 1,
            };
        let salt = matches!(group.function, Function::OxoEster | Function::OxoAnion) || !alkyls.is_empty();
        let (acid, ate) = if high { ("ic", "ate") } else { ("ous", "ite") };
        let body = affixes::infixes(all.iter().copied());
        let stem = if contracted { "sulfam" } else { stem };
        let end = if salt { ate } else { acid };
        // Una letra cuando el hidrógeno o el alcohol podrían estar en otro calcógeno.
        let doubled: Vec<&str> = oxo.doubles.iter().filter_map(|one| affixes::chalcogen(one.0)).collect();
        let different: std::collections::BTreeSet<&str> =
            singles.iter().map(|one| affixes::letter(*one)).chain(doubled.iter().copied()).collect();
        let lettered = different.len() > 1;
        if !lettered {
            alkyls.iter_mut().for_each(|(at, _)| *at = Label::default());
        }
        let word = match (z, body.is_empty()) {
            // El silícico se modifica con prefijos, no con infijos (P-67.1.2.2).
            (14, _) => format!("{body}silic{}", if salt { "ate" } else { "ic" }),
            (15, true) if salt && bodies == 0 => format!("phosph{end}"),
            (16, true) if salt && !contracted => format!("sulf{end}"),
            (_, true) => format!("{stem}{end}"),
            _ => affixes::open(stem, &affixes::close(&body, end)),
        };
        let same = class.windows(2).all(|pair| pair[0] == pair[1]);
        let classes = |class: &[String]| {
            let mut class = class.to_vec();
            class.sort();
            let words: Vec<String> = class
                .chunk_by(|one, two| one == two)
                .map(|same| format!("{}{}", times(same.len()), same[0]))
                .collect();
            words.join(" ")
        };
        let word = match group.function {
            _ if salt => word,
            Function::OxoAcid if lettered && !doubled.is_empty() => {
                format!("{word} {}-acid", affixes::acid_letters(&acids))
            }
            Function::OxoAcid => format!("{word} acid"),
            Function::OxoHalide => {
                let bare = body.is_empty() && bodies == 0 && same && high;
                let acyl = match z {
                    _ if contracted => "sulfamoyl".into(),
                    15 if bare => "phosphoryl".into(),
                    16 if bare && oxo.amines.is_empty() => "sulfuryl".into(),
                    _ => word,
                };
                format!("{acyl} {}", classes(&class))
            }
            Function::OxoAmide => format!("{word} {}amide", times(oxo.amines.len())),
            _ => word,
        };
        let shown = nitrogenous && !full;
        // El del átomo del centro va pegado a la palabra, que no tiene posiciones: «(32P)phosphate».
        let seen = self.m.atom(c);
        let word = match seen.isotope.filter(|mass| *mass != 0 && !word.contains("hydrogen")) {
            Some(mass) => {
                claims
                    .atoms
                    .iter_mut()
                    .filter(|(a, _)| *a == c)
                    .for_each(|(_, told)| told.isotope = Some(mass));
                format!("({mass}{}){word}", seen.element)
            }
            None => word,
        };
        let mut piece = self.with_letters(self.located(parts, &word, claims, shown).1);
        if salt && !acids.is_empty() {
            let at = match lettered {
                true => {
                    let letters: Vec<&str> = acids.iter().map(|one| affixes::letter(*one)).collect();
                    format!("{}-", letters.join(","))
                }
                false => String::new(),
            };
            piece.text = format!("{at}{}hydrogen {}", times(acids.len()), piece.text);
        }
        Ok(if alkyls.is_empty() { piece } else { self.spelled(piece, alkyls) })
    }

    /// «Difosfato de tetrametilo», «ácido 2-tiodisulfúrico», «tetraamida hipodifosfórica» (P-67.2).
    fn polyacid(&self, group: &Characteristic, acid: &PolyAcid) -> Named<Piece> {
        let (z, count) = (self.z(group.center), acid.centers.len());
        let hypo = acid.is_hypo();
        let own = acid.centers[0].bodies.len() + acid.centers[0].hydrogens;
        let high = match z {
            5 | 14 => true,
            16 | 34 | 52 => acid.centers[0].doubles.len() == 2,
            _ => acid.centers[0].doubles.len() == 1,
        };
        let last = if hypo { count } else { 2 * count - 1 };
        let place = |index: usize, turned: bool| {
            let at = if hypo { index + 1 } else { 2 * index + 1 };
            if turned {
                last + 1 - at
            } else {
                at
            }
        };
        let acidic = |oxo: &Oxo| oxo.chalcogens.iter().filter(|one| one.2.is_none()).count();
        // Lo que se cita: en qué sitio, qué palabra; y el número bajo, al ácido y luego a los prefijos.
        let replaced = |turned: bool| {
            let mut all: Vec<(&'static str, usize)> = Vec::new();
            for (index, oxo) in acid.centers.iter().enumerate() {
                for (kind, _, _) in &oxo.doubles {
                    all.extend(affixes::of(*kind, &[]).map(|word| (word, place(index, turned))));
                }
            }
            for (index, bridge) in acid.bridges.iter().enumerate() {
                let at = 2 * index + 2;
                let at = if turned { last + 1 - at } else { at };
                match self.z(*bridge) {
                    16 => all.push(("thio", at)),
                    7 => all.push(("imido", at)),
                    _ => {}
                }
            }
            all.sort_unstable();
            all
        };
        let order = |turned: bool| {
            let sites = |of: &dyn Fn(&Oxo) -> usize| {
                let centers = acid.centers.iter().enumerate();
                let mut out: Vec<usize> = centers
                    .flat_map(|(index, oxo)| std::iter::repeat_n(place(index, turned), of(oxo)))
                    .collect();
                out.sort_unstable();
                out
            };
            let mut prefixes: Vec<usize> = replaced(turned).iter().map(|one| one.1).collect();
            prefixes.sort_unstable();
            let words = |oxo: &Oxo| {
                let bodies = oxo.bodies.iter().map(|body| (oxo.center, *body));
                let esters = oxo.chalcogens.iter().filter_map(|one| one.2.map(|far| (one.0, far)));
                let worn = |n: &usize| self.others(*n, oxo.center).into_iter().map(move |one| one.0);
                let amines = oxo.amines.iter().flat_map(|n| worn(n).map(|far| (*n, far)));
                let all = bodies
                    .chain(esters)
                    .chain(amines)
                    .map(|(p, s)| self.branch(p, s, false).map(|one| one.text.clone()));
                let mut all = all.collect::<Named<Vec<String>>>()?;
                all.sort();
                Ok(all)
            };
            let mut cited = Vec::new();
            for (index, oxo) in acid.centers.iter().enumerate() {
                cited.extend(words(oxo)?.into_iter().map(|word| (word, place(index, turned))));
            }
            cited.sort();
            Ok((sites(&acidic), prefixes, sites(&|oxo| oxo.bodies.len()), cited))
        };
        let turned = order(true)? < order(false)?;
        let mut claims = Claims::default();
        let (mut parts, mut alkyls, mut amines) = (Vec::new(), Vec::new(), Vec::new());
        let (mut acids, mut halides, mut letters) = (0, Vec::new(), Vec::new());
        for (index, oxo) in acid.centers.iter().enumerate() {
            let (c, at) = (oxo.center, place(index, turned));
            claims.atoms.push((c, self.oxo_center(oxo)));
            self.claim_doubles(c, &oxo.doubles, &mut claims);
            for body in &oxo.bodies {
                parts.push((Label::new(at), self.branch(c, *body, false)?));
            }
            for (o, _, far) in &oxo.chalcogens {
                claims.atoms.push((*o, Told::charged(8, self.charge(*o))));
                claims.bonds.push((c, *o, Order::Of(1)));
                match far {
                    Some(far) => alkyls.push((at, self.branch(*o, *far, false)?)),
                    None if self.charge(*o) == 0 => acids += 1,
                    None => {}
                }
            }
            for one in &oxo.halides {
                let (word, more) = self.halide(c, *one)?;
                claims.atoms.extend(more.atoms);
                claims.bonds.extend(more.bonds);
                halides.push(word);
            }
            let mut worn = Vec::new();
            for n in &oxo.amines {
                claims.atoms.push((*n, Told::new(7)));
                claims.bonds.push((c, *n, Order::Of(1)));
                let others = self.others(*n, c).into_iter();
                worn.push(others.map(|(far, _)| self.branch(*n, far, false)).collect::<Named<Vec<_>>>()?);
            }
            // «N1,N'1»: la prima es de la N y el número, del centro; sin prima, la que más lleva.
            let names = |all: &[Rc<Piece>]| all.iter().map(|one| one.text.clone()).collect::<Vec<_>>();
            worn.sort_by_key(|all| (std::cmp::Reverse(all.len()), names(all)));
            for (primes, all) in worn.into_iter().enumerate() {
                let label = Label::nitrogen(Some(&Label::new(at)), primes);
                amines.extend(all.into_iter().map(|one| (label.clone(), one)));
            }
            if let Some(letter) = self.letters.get(&Site::Atom(c)) {
                claims.sites.push(Site::Atom(c));
                letters.push((at, letter.clone()));
            }
        }
        // Lo que une a un centro con el siguiente.
        for (index, pair) in acid.centers.windows(2).enumerate() {
            let (a, b) = (pair[0].center, pair[1].center);
            match acid.bridges.get(index) {
                Some(bridge) => {
                    claims.atoms.push((*bridge, Told::new(self.z(*bridge))));
                    claims.bonds.extend([(a, *bridge, Order::Of(1)), (*bridge, b, Order::Of(1))]);
                }
                None => claims.bonds.push((a, b, Order::Of(1))),
            }
        }
        let nitrogens: usize = acid.centers.iter().map(|one| one.amines.len()).sum();
        let same = |all: &[(Label, Rc<Piece>)]| all.windows(2).all(|pair| pair[0].1.text == pair[1].1.text);
        // Todo ocupado por lo mismo: no hay otro sitio que decir (P-14.3.4.5).
        let filled = parts.len() == own * count && amines.len() == 2 * nitrogens;
        let single = parts.is_empty() || amines.is_empty();
        let full = filled && single && same(&parts) && same(&amines);
        let shown = !full && !(parts.is_empty() && amines.is_empty());
        parts.extend(amines);
        let mut prefixes = String::new();
        for group in replaced(turned).chunk_by(|one, two| one.0 == two.0) {
            let at: Vec<String> = group.iter().map(|one| one.1.to_string()).collect();
            let joint = if prefixes.is_empty() { "" } else { "-" };
            prefixes = format!("{prefixes}{joint}{}-{}{}", at.join(","), times(group.len()), group[0].0);
        }
        let salt = matches!(group.function, Function::OxoEster | Function::OxoAnion) || !alkyls.is_empty();
        let end = match (salt, high) {
            (true, true) => "ate",
            (true, false) => "ite",
            (false, true) => "ic",
            (false, false) => "ous",
        };
        // «Ditiónico» y «ditionoso», que no se llaman «hipodisulfúrico» ni «hipodisulfuroso» (P-67.2.1).
        let front = if hypo { format!("hypo{}", times(count)) } else { times(count) };
        let stem = match (z, own, hypo) {
            (16, _, true) => "dithion".to_owned(),
            (15, 0, _) if salt => format!("{front}phosph"),
            (16, 0, _) if salt => format!("{front}sulf"),
            _ => format!("{front}{}", stem(z, own).ok_or(LOST)?),
        };
        let name = format!("{prefixes}{stem}{end}");
        let word = match group.function {
            _ if salt => name,
            Function::OxoAcid => format!("{name} acid"),
            Function::OxoHalide => format!("{name} {}{}", times(halides.len()), halides[0]),
            _ => format!("{name} {}amide", times(nitrogens)),
        };
        let (_, mut piece) = self.located(parts, &word, claims, shown);
        if !letters.is_empty() {
            letters.sort();
            let all: Vec<String> = letters.iter().map(|(at, letter)| format!("{at}{letter}")).collect();
            piece.text = format!("({})-{}", all.join(","), piece.text);
            (piece.depth, piece.compound) = (piece.depth.max(1), true);
        }
        Ok(self.salt_of(piece, acid, acids, alkyls))
    }

    /// Los alcoholes y los hidrógenos ácidos, en palabras aparte. El número de su centro, sólo si al
    /// quitarlo habría otro isómero: «O1,O3-dimetil».
    fn salt_of(&self, piece: Piece, acid: &PolyAcid, acids: usize, alkyls: Vec<(usize, Rc<Piece>)>) -> Piece {
        let mut piece = piece;
        if alkyls.is_empty() {
            if acids > 0 && !piece.text.ends_with("acid") {
                piece.text = format!("{}hydrogen {}", times(acids), piece.text);
            }
            return piece;
        }
        if acids > 0 {
            piece.text = format!("{}hydrogen {}", times(acids), piece.text);
        }
        let places: usize = acid.centers.iter().map(|one| one.chalcogens.len()).sum();
        let same = alkyls.windows(2).all(|pair| pair[0].1.text == pair[1].1.text);
        // Dos centros iguales con un solo alcohol, o todo ocupado por el mismo.
        let plain = acid
            .centers
            .iter()
            .all(|one| one.bodies.is_empty() && one.doubles.iter().all(|double| double.0 == Doubled::Oxygen));
        let sulfur = acid.centers.iter().any(|one| one.doubles.iter().any(|d| d.0 == Doubled::Sulfur));
        let alone = places - alkyls.len() == 1 && acid.centers.len() == 2 || alkyls.len() == 1;
        let bare = same && (alkyls.len() == places || (alone && plain && acid.centers.len() == 2));
        let label = |at: usize| match (bare, sulfur) {
            (true, false) => Label::default(),
            (true, true) => Label::lettered("O"),
            _ => Label::lettered(&format!("O{at}")),
        };
        let alkyls = alkyls.into_iter().map(|(at, one)| (label(at), one)).collect();
        self.spelled(piece, alkyls)
    }

    /// Nitratos, nitritos, nitramidas y amidas nitrosas.
    fn nitric(&self, group: &Characteristic) -> Named<Piece> {
        let n = group.center;
        let (oxygens, y) = nitric(self.m, n).ok_or(LOST)?;
        let mut claims = Claims { atoms: vec![(n, Told::charged(7, self.charge(n)))], ..Claims::default() };
        if oxygens.iter().all(|o| self.charge(*o) == 0) && oxygens.len() == 2 {
            claims.atoms[0].1.valence = 5;
        }
        for (o, order) in self.links(n).into_iter().filter(|(o, _)| oxygens.contains(o)) {
            claims.atoms.push((o, Told::charged(8, self.charge(o))));
            claims.bonds.push((n, o, Order::Of(order)));
        }
        let full = oxygens.len() == 2;
        let others = self.others(y, n);
        let parts = others.iter().map(|(far, _)| self.branch(y, *far, false)).collect::<Named<Vec<_>>>()?;
        claims.bonds.push((n, y, Order::Of(1)));
        if group.function == Function::OxoAmide {
            claims.atoms.push((y, Told::new(7)));
            let word = if full { "nitramide" } else { "nitrous amide" };
            return Ok(self.before(parts, word, claims));
        }
        claims.atoms.push((y, Told::new(8)));
        let piece = self.plain(if full { "nitrate" } else { "nitrite" }, claims);
        Ok(self.spelled(piece, parts.into_iter().map(|one| (Label::default(), one)).collect()))
    }

    /// El grupo acilo de un oxoácido del fósforo, el arsénico o el antimonio(V) hacia `p`: «fosforilo»,
    /// «metilfosfonoílo», «fosforodicloridoílo» (P-67.1.4.1.1).
    pub(super) fn oxo_acyl(&self, p: usize, s: usize) -> Named<Option<Piece>> {
        let Some(oxo) = oxo_parts(self.m, s) else { return Ok(None) };
        let Some(before) = oxo.bodies.iter().position(|body| *body == p) else {
            return self.oxo_acyl_of(p, oxo);
        };
        let mut oxo = oxo;
        oxo.bodies.remove(before);
        self.oxo_acyl_of(p, oxo)
    }

    fn oxo_acyl_of(&self, p: usize, mut oxo: Oxo) -> Named<Option<Piece>> {
        let (s, z) = (oxo.center, self.z(oxo.center));
        if !matches!(z, 15 | 33 | 51) || oxo.doubles.len() != 1 {
            return Ok(None);
        }
        oxo.chalcogens.retain(|(atom, _, _)| *atom != p);
        oxo.amines.retain(|atom| *atom != p);
        let bodies = oxo.bodies.len() + oxo.hydrogens;
        let Some(stem) = stem(z, bodies) else { return Ok(None) };
        let mut claims = self.linked(p, s, self.oxo_center(&oxo));
        let bodily = oxo.bodies.iter().map(|body| self.branch(s, *body, false)).collect::<Named<Vec<_>>>()?;
        // Dos hidroxilos y un oxígeno: «fosfono».
        let plain = oxo.doubles[0].0 == Doubled::Oxygen && oxo.amines.is_empty() && oxo.halides.is_empty();
        let acid = |one: &(usize, Joined, Option<usize>)| {
            one.1 == Joined::Oxygen && one.2.is_none() && self.charge(one.0) == 0
        };
        let acids = bodies == 0 && oxo.chalcogens.len() == 2 && oxo.chalcogens.iter().all(acid);
        let mut parts = self.oxo_nitrogens(&oxo, &mut claims)?;
        if self.letters.contains_key(&Site::Atom(s)) {
            claims.sites.push(Site::Atom(s));
        }
        if plain && acids {
            for (o, _, _) in &oxo.chalcogens {
                claims.atoms.push((*o, Told::new(8)));
                claims.bonds.push((s, *o, Order::Of(1)));
            }
            let word = match z {
                15 => "phosphono",
                33 => "arsono",
                _ => "stibono",
            };
            return Ok(Some(self.plain(word, claims)));
        }
        let mut all: Vec<&'static str> = affixes::of(oxo.doubles[0].0, &[]).collect();
        for one in &oxo.halides {
            let (word, more) = self.halide(s, *one)?;
            claims.atoms.extend(more.atoms);
            claims.bonds.extend(more.bonds);
            all.push(infix(&word).ok_or(LOST)?);
        }
        all.extend(oxo.amines.iter().map(|_| "amido"));
        let body = affixes::infixes(all.into_iter());
        let word = match (bodies, body.is_empty()) {
            (0, true) => format!("{stem}yl"),
            (_, true) => format!("{stem}oyl"),
            _ => affixes::open(stem, &affixes::close(&body, "oyl")),
        };
        let shown = !parts.is_empty();
        let element = ["P", "As", "Sb"][match z {
            15 => 0,
            33 => 1,
            _ => 2,
        }];
        parts.extend(bodily.into_iter().map(|one| (Label::lettered(element), one)));
        let (_, piece) = self.located(parts, &word, claims, shown);
        // Lo que no es infijo se añade por delante: «hidroxi(metilfosfonoíl)».
        if oxo.chalcogens.is_empty() {
            return Ok(Some(self.with_letters(piece)));
        }
        let more = oxo.chalcogens.iter().map(|(atom, _, _)| self.branch(s, *atom, false));
        let more = more.collect::<Named<Vec<_>>>()?;
        if piece.parts.is_empty() {
            let claims = piece.claims.clone();
            return Ok(Some(self.with_letters(self.before(more, &word, claims))));
        }
        // La norma da también «hidroxi(metilfosfonoílo)»; «hidroxi(metil)fosforilo» no se puede leer de
        // otra manera.
        if oxo.hydrogens > 0 || !body.is_empty() && shown {
            return Err(LOST);
        }
        let word = match body.is_empty() {
            true => format!("{}yl", self::stem(z, 0).ok_or(LOST)?),
            false => affixes::open(self::stem(z, 0).ok_or(LOST)?, &affixes::close(&body, "oyl")),
        };
        let bodily = piece.parts.iter().map(|(_, one)| one.clone());
        let all = more.into_iter().chain(bodily).collect();
        Ok(Some(self.with_letters(self.before(all, &word, piece.claims.clone()))))
    }
}
