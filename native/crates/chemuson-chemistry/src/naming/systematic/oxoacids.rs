//! Los oxoácidos de un solo átomo que no es carbono —fósforo, arsénico, antimonio, boro, azufre y
//! silicio— y lo que sale de ellos: sales, ésteres, haluros, amidas e hidracidas (P-67.1).
//!
//! La palabra se compone de la raíz que dicen los carbonos del átomo («fosforo», «fosfono», «fosfino»),
//! los infijos de lo que ocupa el sitio de un oxígeno y la terminación de la clase.

use std::rc::Rc;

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
        (14, 0) => "silic",
        _ => return None,
    })
}

impl Builder<'_> {
    fn oxo_center(&self, oxo: &Oxo) -> Told {
        let z = self.z(oxo.center);
        let told = Told::new(z);
        match (z, oxo.doubles.len()) {
            (15 | 33 | 51, 1) => told.valence(5),
            (16 | 34, 2) => told.valence(6),
            (16 | 34, 1) => told.valence(4),
            _ => told,
        }
    }

    /// Los dobles y los grupos de un oxoácido apuntados, y sus nitrógenos con lo que llevan.
    fn oxo_nitrogens(&self, oxo: &Oxo, claims: &mut Claims) -> Named<Vec<(Label, Rc<Piece>)>> {
        let c = oxo.center;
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
        if self.z(group.center) == 7 {
            return self.nitric(group);
        }
        if group.function == Function::OxoAcylium {
            return self.oxo_acylium(group);
        }
        let oxo = oxo_parts(self.m, group.center).ok_or(LOST)?;
        let (c, z) = (oxo.center, self.z(oxo.center));
        let bodies = oxo.bodies.len() + oxo.hydrogens;
        let stem = stem(z, bodies).ok_or(LOST)?;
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
                16 | 34 => oxo.doubles.len() == 2,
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
                let mut letters: Vec<&str> = acids.iter().map(|one| affixes::letter(*one)).collect();
                letters.sort_unstable();
                format!("{word} {}-acid", letters.join(","))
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
