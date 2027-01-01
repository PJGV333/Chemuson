//! Lo que cuelga de un esqueleto cuando empieza por algo que no es una cadena ni un anillo: los
//! grupos que se dicen con un prefijo propio y los que hacen de puente —«oxi», «sulfanilo», «amino»—.

use std::rc::Rc;

use chemuson_cpe::characteristic::{closed_by, doubled_by, is_halide, Doubled, Family, Function, Joined};

use chemuson_cpe::ions::center;

use super::affixes::{self, Ending};
use super::build::{nuclides, Builder, Fail, Named, Nuclide, Piece};
use super::cover::{Claims, Order, Site, Told};
use super::oxoacids::infix;
use super::skeleton::Frame;
use super::words::Label;

const UNKNOWN: Fail = Fail::Unsupported("un sustituyente que este motor no sabe decir");

impl Builder<'_> {
    pub(super) fn substituent(&self, p: usize, s: usize, framed: bool) -> Named<Piece> {
        // Un catión al que le falta un hidruro sí se sabe decir dentro de otro: «oxidaniliumilo».
        let cation = center(self.m, s).is_some_and(|one| one.kind.is_cation());
        if self.m.atom(s).radical && !cation {
            return Err(Fail::Unsupported("un electrón desapareado"));
        }
        if self.ring(s) {
            return self.rooted(p, s, framed);
        }
        match self.z(s) {
            6 => self.carbon(p, s, framed),
            7 => self.nitrogen(p, s, framed),
            8 => self.oxygen(p, s),
            16 | 34 | 52 => self.sulfur(p, s),
            9 | 17 | 35 | 53 => self.halogen(p, s),
            5 => self.boron(p, s, framed),
            15 | 33 | 51 => self.phosphorus(p, s, framed),
            13 | 14 | 31 | 32 | 49 | 50 | 81 | 82 | 83 => self.rooted(p, s, framed),
            _ => Err(UNKNOWN),
        }
    }

    fn degree(&self, p: usize, s: usize) -> i32 {
        self.links(s).iter().find(|(other, _)| *other == p).map_or(0, |(_, order)| *order)
    }

    /// Lo que cuenta la palabra de un puente. El elemento lo dice **la palabra**, y no la molécula:
    /// copiarlo de ella haría que un selenio llamado «sulfanilo» cuadrara consigo mismo. El isótopo
    /// lo apunta quien lo escribe: [`Self::marked`] y [`Self::isotopic`].
    fn heavy(&self, s: usize) -> Option<i32> {
        self.m.atom(s).isotope.filter(|mass| *mass != 0)
    }

    fn mark(&self, s: usize, claims: &mut Claims) {
        for (atom, told) in &mut claims.atoms {
            if *atom == s {
                told.isotope = self.heavy(s);
                told.tagged = self.m.isotopic_hydrogens(s);
            }
        }
    }

    fn marked(&self, s: usize, mut piece: Piece) -> Piece {
        let word = self.isotopic(s, &piece.text, &mut piece.claims);
        if word != piece.text {
            piece.text = word;
            piece.depth = piece.depth.max(1);
        }
        piece
    }

    /// La palabra de un puente, con el isótopo de su átomo pegado: «(15N)amino».
    fn isotopic(&self, s: usize, word: &str, claims: &mut Claims) -> String {
        self.mark(s, claims);
        let seen = self.m.atom(s);
        let many = self.hydrogens(s) > 1;
        let tagged = self.m.isotopic_hydrogens(s);
        let mut all: Vec<Nuclide> = tagged.iter().map(|mass| Nuclide::bare(1, "H", *mass, many)).collect();
        let heavy = self.heavy(s);
        all.extend(heavy.map(|mass| Nuclide::bare(seen.z, &seen.element, mass, false)));
        if all.is_empty() {
            return word.to_owned();
        }
        format!("({}){word}", nuclides(all))
    }

    fn halogen(&self, p: usize, s: usize) -> Named<Piece> {
        let (word, z) = match self.z(s) {
            9 => ("fluoro", 9),
            17 => ("chloro", 17),
            35 => ("bromo", 35),
            _ => ("iodo", 53),
        };
        if let (Some(oxygens), 1) = (chemuson_cpe::hydrides::halosyl(self.m, s), self.degree(p, s)) {
            let word = match oxygens.len() {
                1 => format!("{}osyl", &word[..word.len() - 1]),
                2 => format!("{}yl", &word[..word.len() - 1]),
                _ => format!("per{}yl", &word[..word.len() - 1]),
            };
            let mut claims = self.linked(p, s, Told::new(z).valence(1 + 2 * oxygens.len() as i32));
            for x in oxygens {
                claims.atoms.push((x, Told::new(8)));
                claims.bonds.push((s, x, Order::Of(2)));
            }
            return Ok(self.marked(s, self.plain(word, claims)));
        }
        if self.charge(s) > 0 || (self.charge(s) == 0 && !self.end(s)) {
            // «Dicloro-λ³-yodanilo».
            return self.rooted(p, s, false);
        }
        if self.charge(s) != 0 || self.degree(p, s) != 1 {
            return Err(Fail::Unsupported("un halógeno con más de un enlace"));
        }
        Ok(self.marked(s, self.plain(word, self.linked(p, s, Told::new(z)))))
    }

    fn oxygen(&self, p: usize, s: usize) -> Named<Piece> {
        if self.charge(s) > 0 {
            return self.rooted(p, s, false);
        }
        let mut claims = self.linked(p, s, Told::charged(8, self.charge(s)));
        let others = self.others(s, p);
        let piece = match (self.degree(p, s), self.charge(s), &others[..]) {
            (2, 0, []) => self.plain("oxo", claims),
            (1, 0, []) => self.plain("hydroxy", claims),
            (1, -1, []) => self.plain("oxido", claims),
            (1, 0, [(r, 1)]) => {
                let r = *r;
                let run = self.run(p, s);
                if run.len() > 2 {
                    return self.same(&run, "oxidanyl", claims);
                }
                if self.z(r) == 8 && !self.ring(r) && self.charge(r) == 0 {
                    return self.peroxy(s, r, claims);
                }
                let inner = self.branch(s, r, false)?;
                if inner.text == "cyano" && self.heavy(s).is_none() {
                    claims.atoms.extend(inner.claims.atoms.iter().cloned());
                    claims.bonds.extend(inner.claims.bonds.iter().cloned());
                    return Ok(self.plain("cyanato", claims));
                }
                // «Metoxi», «etoxi», «propoxi», «butoxi» y «fenoxi», también sustituidos (P-63.2.2.2).
                let short = ["methyl", "ethyl", "propyl", "butyl"];
                let chain = !self.ring(r) && short.iter().any(|end| inner.text.ends_with(end));
                let phenyl = inner.atoms.len() == 6 && inner.text.ends_with("phenyl");
                if !((chain && self.z(r) == 6 && !inner.atoms.is_empty()) || phenyl) {
                    // «(acetamido)oxi»: pegado, «amidooxi» hay quien lo lee como «amido».
                    let apart = inner.text.ends_with("amido") && !inner.compound;
                    let inner =
                        if apart { Rc::new(Piece { compound: true, ..(*inner).clone() }) } else { inner };
                    let word = self.isotopic(s, "oxy", &mut claims);
                    return Ok(self.before(vec![inner], &word, claims));
                }
                let text = format!("{}oxy", &inner.text[..inner.text.len() - 2]);
                let whole = self.marked(s, self.plain(text, claims));
                let (depth, compound) = (inner.depth.max(whole.depth), inner.compound);
                return Ok(Piece { parts: vec![(Label::default(), inner)], depth, compound, ..whole });
            }
            _ => return Err(UNKNOWN),
        };
        Ok(self.marked(s, piece))
    }

    fn peroxy(&self, s: usize, r: usize, mut claims: Claims) -> Named<Piece> {
        let more = self.linked(s, r, Told::new(8));
        claims.atoms.extend(more.atoms);
        claims.bonds.extend(more.bonds);
        match self.others(r, s)[..] {
            [] => Ok(self.plain("hydroperoxy", claims)),
            [(far, 1)] => Ok(self.before(vec![self.branch(r, far, false)?], "peroxy", claims)),
            _ => Err(UNKNOWN),
        }
    }

    /// Los calcógenos iguales que van seguidos desde `s`, sin volver por `p`.
    fn run(&self, p: usize, s: usize) -> Vec<usize> {
        let (mut run, mut from) = (vec![s], p);
        loop {
            let last = run[run.len() - 1];
            let [(next, 1)] = self.others(last, from)[..] else { return run };
            let plain = self.z(next) == self.z(s) && !self.ring(next) && self.charge(next) == 0;
            let single = self.others(next, last).iter().all(|(_, order)| *order == 1);
            let more = self.others(next, last).len() > 1 || self.nonstandard(next).is_some();
            if !plain || !single || more || self.heavy(s).or(self.heavy(next)).is_some() {
                return run;
            }
            from = last;
            run.push(next);
        }
    }

    /// «Disulfanilo», «triselanilo», «trioxidanilo», con lo que lleven al final (P-68.4.1).
    fn same(&self, run: &[usize], word: &str, mut claims: Claims) -> Named<Piece> {
        for pair in run.windows(2) {
            let more = self.linked(pair[0], pair[1], Told::new(self.z(pair[1])));
            claims.atoms.extend(more.atoms);
            claims.bonds.extend(more.bonds);
        }
        let (last, before) = (run[run.len() - 1], run[run.len() - 2]);
        let far = self.others(last, before);
        let far = far.iter().map(|(far, _)| self.branch(last, *far, false)).collect::<Named<Vec<_>>>()?;
        Ok(self.before(far, &format!("{}{word}", super::words::times(run.len())), claims))
    }

    fn sulfur(&self, p: usize, s: usize) -> Named<Piece> {
        let (degree, charge, others) = (self.degree(p, s), self.charge(s), self.others(s, p));
        let z = self.z(s);
        // «λ⁶-Sulfanilo», con sus cinco hidrógenos, y «metil-λ⁴-sulfanilo» (P-14.1).
        if charge == 0 && self.hydrogens(s) > 0 && self.nonstandard(s).is_some() {
            return self.rooted(p, s, false);
        }
        let mut claims = self.linked(p, s, Told::charged(z, charge));
        // El elemento de la palabra, que es el que se ha apuntado: «sulfanilo», «selanilo», «telanilo».
        let word = |end: &str| match z {
            16 => format!("sulf{end}"),
            34 => format!("sel{end}"),
            _ => format!("tell{end}"),
        };
        if charge == 1 && degree == 1 && z == 16 && others.iter().all(|(_, order)| *order == 1) {
            let parts = others.iter().map(|(r, _)| self.branch(s, *r, false)).collect::<Named<Vec<_>>>()?;
            return Ok(self.before(parts, "sulfaniumyl", claims));
        }
        let rest: Vec<(usize, i32)> = others.iter().filter(|(_, order)| *order != 2).copied().collect();
        let piece = match (degree, charge, others.len() - rest.len(), &rest[..]) {
            (2, 0, 0, []) => self.plain(word("anylidene"), claims),
            (1, 0, 0, []) => self.plain(word("anyl"), claims),
            (1, -1, 0, []) => {
                let word = match z {
                    16 => "sulfido",
                    34 => "selenido",
                    _ => "tellurido",
                };
                self.plain(word, claims)
            }
            (1, 0, 0, [(r, 1)]) => {
                let run = self.run(p, s);
                if run.len() > 1 {
                    return self.same(&run, &word("anyl"), claims);
                }
                let inner = self.branch(s, *r, false)?;
                // «Tiocianato», que es el éster del ácido tiociánico (P-65.2.2).
                if inner.text == "cyano" && z != 52 && self.heavy(s).is_none() {
                    claims.atoms.extend(inner.claims.atoms.iter().cloned());
                    claims.bonds.extend(inner.claims.bonds.iter().cloned());
                    let word = if z == 16 { "thiocyanato" } else { "selenocyanato" };
                    return Ok(Piece { compound: true, ..self.plain(word, claims) });
                }
                let word = self.isotopic(s, &word("anyl"), &mut claims);
                return Ok(self.before(vec![inner], &word, claims));
            }
            (1, 0, 1 | 2, [(r, 1)]) => return self.beyond_sulfur(p, s, *r),
            // «Dimetil(oxo)-λ⁶-sulfanilideno».
            (_, 0, _, _) => return self.rooted(p, s, false),
            (1, 1, _, _) => return self.rooted(p, s, false),
            _ => return Err(UNKNOWN),
        };
        Ok(self.marked(s, piece))
    }

    /// Un sulfonilo, un sulfinilo o un análogo suyo, según lo que lleve detrás.
    fn beyond_sulfur(&self, p: usize, s: usize, r: usize) -> Named<Piece> {
        if self.z(r) == 6 || self.ring(r) {
            return self.acyl(p, s, Ending::Acyl, &[]);
        }
        // «Hidracinosulfonilo», y no «aminosulfamoílo»: los dos nitrógenos son el esqueleto (P-66.3.2.1).
        let twin = |(far, order): &(usize, i32)| {
            // «Azidosulfamoilo»: lo que cuelga es un azido, no una cadena de nitrógenos.
            let azido =
                self.others(*far, r).iter().any(|(next, _)| self.z(*next) == 7 && self.charge(*next) == 1);
            *order < 3 && self.z(*far) == 7 && !self.ring(*far) && self.charge(*far) == 0 && !azido
        };
        if self.z(r) == 7 && self.charge(r) == 0 && self.others(r, s).iter().any(twin) {
            return self.acyl(p, s, Ending::Acyl, &[]);
        }
        let doubles = self.doubles_of(s).ok_or(UNKNOWN)?;
        let swap = self.swap_of(s, &doubles, Joined::Oxygen).ok_or(UNKNOWN)?;
        let mut claims = self.linked(p, s, self.told_center(&swap));
        if !self.claim_doubles(s, &doubles, &mut claims).is_empty() {
            return Err(UNKNOWN);
        }
        if self.letters.contains_key(&Site::Atom(s)) {
            claims.sites.push(Site::Atom(s));
        }
        let plain = swap.doubles().all(|one| one == Doubled::Oxygen);
        if self.z(r) == 8 && self.end(r) && plain {
            let word = match (swap.family, self.charge(r)) {
                (Family::Sulfonic, 0) => "sulfo",
                (Family::Sulfonic, -1) => "sulfonato",
                (Family::Sulfinic, 0) => "sulfino",
                (Family::Sulfinic, -1) => "sulfinato",
                (Family::Selenonic, 0) => "selenono",
                (Family::Seleninic, 0) => "selenino",
                _ => return Err(UNKNOWN),
            };
            let more = self.linked(s, r, Told::charged(8, self.charge(r)));
            claims.atoms.extend(more.atoms);
            claims.bonds.extend(more.bonds);
            return Ok(self.with_letters(self.plain(word, claims)));
        }
        if swap.family == Family::Sulfonic && plain && self.is_amide_nitrogen(r) {
            let more = self.linked(s, r, Told::new(7));
            claims.atoms.extend(more.atoms);
            claims.bonds.extend(more.bonds);
            let parts =
                self.others(r, s).iter().map(|(far, _)| self.branch(r, *far, false)).collect::<Named<_>>()?;
            return Ok(self.before(parts, "sulfamoyl", claims));
        }
        let word = affixes::words(&swap, Ending::Acyl).outer;
        Ok(self.with_letters(self.before(vec![self.branch(s, r, false)?], &word, claims)))
    }

    /// Un `–C(=O)–N–N` que no es ya de una hidracida: «hidracinacarbohidrazido» (P-66.3.5.3).
    fn carbazic(&self, c: usize, from: usize) -> bool {
        let others = self.others(c, from);
        let oxo = others.iter().any(|(x, order)| *order == 2 && self.z(*x) == 8 && self.end(*x));
        let twin = |n: usize| {
            let far = self.others(n, c);
            let plain = |(one, _): &&(usize, i32)| self.is_plain_nitrogen(*one);
            self.is_plain_nitrogen(n) && far.iter().filter(plain).count() == 1
        };
        let nitrogens = others.iter().filter(|(n, order)| *order == 1 && twin(*n)).count();
        self.z(c) == 6 && !self.ring(c) && oxo && others.len() == 2 && nitrogens == 1
    }

    /// Con todo sencillo o con un ilideno: «(propan-2-ilideno)carbamoílo».
    fn is_amide_nitrogen(&self, n: usize) -> bool {
        let links = self.links(n);
        let ylidene = |(o, order): &(usize, i32)| *order == 2 && !matches!(self.z(*o), 7 | 8);
        let one = self.z(n) == 7 && !self.ring(n) && self.charge(n) == 0 && links.len() == 2;
        self.is_plain_nitrogen(n) || (one && links.iter().filter(|link| ylidene(link)).count() == 1)
    }

    fn is_plain_nitrogen(&self, n: usize) -> bool {
        self.z(n) == 7
            && !self.ring(n)
            && self.charge(n) == 0
            && self.links(n).iter().all(|(_, order)| *order == 1)
    }

    fn nitrogen(&self, p: usize, s: usize, framed: bool) -> Named<Piece> {
        let (degree, charge, others) = (self.degree(p, s), self.charge(s), self.others(s, p));
        let mut claims = self.linked(p, s, Told::charged(7, charge));
        let z = |atom: usize| self.z(atom);
        let mut also = |atom: usize, told: Told, order: i32| {
            claims.atoms.push((atom, told));
            claims.bonds.push((s, atom, Order::Of(order)));
        };
        // Nitro, dibujado con cargas o con dos dobles.
        if let ([(a, one), (b, two)], 1) = (&others[..], degree) {
            let oxygens = z(*a) == 8 && z(*b) == 8 && self.end(*a) && self.end(*b);
            let split = charge == 1 && one + two == 3 && self.charge(*a) + self.charge(*b) == -1;
            let crowded = charge == 0 && (*one, *two) == (2, 2);
            if oxygens && (split || crowded) {
                also(*a, Told::charged(8, self.charge(*a)), *one);
                also(*b, Told::charged(8, self.charge(*b)), *two);
                if crowded {
                    claims.atoms[0].1.valence = 5;
                }
                return Ok(self.plain("nitro", claims));
            }
        }
        if charge == 1 && degree == 1 && others.iter().all(|(_, order)| *order == 1) {
            let parts = others.iter().map(|(r, _)| self.branch(s, *r, false)).collect::<Named<Vec<_>>>()?;
            return Ok(self.before(parts, "azaniumyl", claims));
        }
        if let ([(r, 3)], 1, 1) = (&others[..], charge, degree) {
            if z(*r) == 6 && self.charge(*r) == -1 && self.end(*r) {
                let told = Told::charged(6, -1);
                also(*r, told, 3);
                return Ok(self.plain("isocyano", claims));
            }
        }
        // «Diazo», «diazonio» (P-61.4, P-73.2.2.3).
        if let (1, [(r, order)]) = (charge, &others[..]) {
            let word = match (degree, *order, self.charge(*r)) {
                (2, 2, -1) => Some("diazo"),
                (1, 3, 0) => Some("diazonio"),
                _ => None,
            };
            if let Some(word) = word.filter(|_| z(*r) == 7 && self.end(*r)) {
                also(*r, Told::charged(7, self.charge(*r)), *order);
                return Ok(self.plain(word, claims));
            }
        }
        let single = others.iter().all(|(_, order)| *order == 1);
        let word = match (degree, charge) {
            (1, -1) => Some("azanidyl"),
            (2, 1) => Some("azaniumylidene"),
            _ => None,
        };
        if let Some(word) = word.filter(|_| single) {
            let parts = others.iter().map(|(r, _)| self.branch(s, *r, false)).collect::<Named<Vec<_>>>()?;
            if degree == 2 && !framed {
                let cited = self.m.bond_between(p, s).map(Site::Bond);
                claims.sites.extend(cited.filter(|site| self.letters.contains_key(site)));
            }
            return Ok(self.with_letters(self.before(parts, word, claims)));
        }
        if charge != 0 {
            let whole = self.rooted(p, s, framed);
            return whole.map_err(|_| Fail::Unsupported("un nitrógeno cargado en un sustituyente"));
        }
        if let (1, [(r, 2)]) = (degree, &others[..]) {
            let r = *r;
            let far = self.others(r, s);
            if z(r) == 8 && far.is_empty() {
                also(r, Told::new(8), 2);
                return Ok(self.plain("nitroso", claims));
            }
            if let ([(x, 2)], true) = (&far[..], !self.ring(r)) {
                let word = match (z(r), z(*x), self.charge(r), self.charge(*x)) {
                    (6, 8, 0, 0) => Some("isocyanato"),
                    (6, 16, 0, 0) => Some("isothiocyanato"),
                    (7, 7, 1, -1) => Some("azido"),
                    _ => None,
                };
                if let Some(word) = word.filter(|_| self.end(*x)) {
                    also(r, Told::charged(z(r), self.charge(r)), 2);
                    claims.atoms.push((*x, Told::charged(z(*x), self.charge(*x))));
                    claims.bonds.push((r, *x, Order::Of(2)));
                    return Ok(self.plain(word, claims));
                }
            }
        }
        // Hidracinas y diacenos: los dos nitrógenos son el esqueleto (P-68.3.1.2).
        let mut twins: Vec<&(usize, i32)> = others
            .iter()
            .filter(|(r, order)| {
                z(*r) == 7 && !self.ring(*r) && self.charge(*r) == 0 && (*order == 1 || degree == 1)
            })
            .collect();
        // Una azida es un prefijo entero: si hay otro nitrógeno, el esqueleto va por él.
        let azide = |r: usize| self.others(r, s).iter().any(|(x, k)| *k == 2 && self.charge(*x) == 1);
        if twins.iter().any(|(r, _)| !azide(*r)) {
            twins.retain(|(r, _)| !azide(*r));
        }
        let twin = twins.first().copied();
        if let Some((r, 1)) = twin.filter(|_| degree == 1) {
            // «Acetohidrazido»: la N es la del carbonilo, y la N', ésta (P-66.3.2.3).
            let far = self.others(*r, s);
            let acids: Vec<usize> = far
                .iter()
                .filter(|(c, k)| *k == 1 && (self.gives_amide(*c, *r) || self.carbazic(*c, *r)))
                .map(|(c, _)| *c)
                .collect();
            if let ([c], true) = (&acids[..], far.iter().all(|(_, k)| *k == 1)) {
                return self.acyl(p, *c, Ending::Hydrazido, &[*r, s]);
            }
        }
        // Tres o más seguidos son un triazano: «(triazan-1-il)acético» (P-68.3.1.4.1).
        let nitrogens = |path: &Vec<usize>| path.len() > 2 && path.iter().all(|a| z(*a) == 7);
        if twin.is_some() && self.pool.hetero(self.m, p, s).iter().any(nitrogens) {
            return self.rooted(p, s, framed);
        }
        if let Some((_, order)) = twin {
            let name = if *order == 1 { "hydrazine" } else { "diazene" };
            // Con dos donde elegir, decide el nombre y no el orden en que están apuntados.
            let same = twins.iter().filter(|(_, k)| k == order);
            let frames = same.map(|(r, _)| Frame::whole(&[s, *r], name)).collect();
            return self.free_valence(p, s, frames, framed);
        }
        if degree == 2 {
            let cited = self.m.bond_between(p, s).map(Site::Bond);
            if !framed {
                claims.sites.extend(cited.filter(|site| self.letters.contains_key(site)));
            }
            let parts = others.iter().map(|(r, _)| self.branch(s, *r, false)).collect::<Named<Vec<_>>>()?;
            let piece = self.before(parts, "imino", claims);
            return Ok(self.with_letters(piece));
        }
        if degree != 1 {
            return Err(UNKNOWN);
        }
        // Un solo acilo, con un hidrógeno o con otra cosa: «acetamido», «N-metilacetamido» (P-66.1.1.4).
        let acids: Vec<usize> = others
            .iter()
            .filter(|(r, order)| *order == 1 && self.gives_amide(*r, s))
            .map(|(r, _)| *r)
            .collect();
        if let ([r], true) = (&acids[..], others.len() < 3) {
            return self.with_bridge(self.acyl(p, *r, Ending::Amido, &[s])?, s);
        }
        let parts = others.iter().map(|(r, _)| self.branch(s, *r, false)).collect::<Named<Vec<_>>>()?;
        // «Metil(fenil)aminóxido», «difenilaminoxilo»: ahí la amina es la que lleva lo demás (P-72.2.2.2.2).
        let open = self.charge(p) != 0 || self.m.atom(p).radical;
        let oxide = z(p) == 8 && open && self.links(p).len() == 1;
        if let ([one], None, false) = (&parts[..], self.m.atom(s).isotope, oxide) {
            if one.atoms.len() == 6 && one.text.ends_with("phenyl") {
                let front = one.text.trim_end_matches("phenyl");
                let whole = self.plain(format!("{front}anilino"), claims);
                let (depth, compound) = (one.depth, one.compound);
                return Ok(Piece { parts: vec![(Label::default(), one.clone())], depth, compound, ..whole });
            }
        }
        if let ([one, two], None, false) = (&parts[..], self.m.atom(s).isotope, oxide) {
            // «4-cloro-N-metilanilino»: con dos anillos manda el que lleva más (P-62.2.3, P-45.2.1).
            let ring = |one: &Piece| {
                let plain = one.atoms.iter().all(|(atom, _)| {
                    self.heavy(*atom).is_none() && self.m.isotopic_hydrogens(*atom).is_empty()
                });
                one.atoms.len() == 6 && one.text.ends_with("phenyl") && plain
            };
            let whole = |ring: &std::rc::Rc<Piece>, other: &std::rc::Rc<Piece>| {
                let mut all = ring.parts.clone();
                all.push((Label::nitrogen(None, 0), other.clone()));
                let mut whole = self.located(all, "anilino", claims.clone(), true).1;
                whole.claims.atoms.extend(ring.claims.atoms.iter().cloned());
                whole.claims.bonds.extend(ring.claims.bonds.iter().cloned());
                whole.claims.sites.extend(ring.claims.sites.iter().cloned());
                whole.atoms = ring.atoms.clone();
                whole
            };
            let ways = [(one, two), (two, one)].into_iter().filter(|(one, _)| ring(one));
            let rank = |one: &Piece| {
                let mut at: Vec<Label> = one.parts.iter().map(|(at, _)| at.clone()).collect();
                at.sort();
                (usize::MAX - at.len(), at)
            };
            let ways = ways.map(|(one, two)| (rank(one), whole(one, two)));
            let best = ways.min_by(|a, b| (&a.0, &a.1.text).cmp(&(&b.0, &b.1.text)));
            if let Some((_, best)) = best {
                return Ok(best);
            }
        }
        let word = self.isotopic(s, "amino", &mut claims);
        Ok(self.before(parts, &word, claims))
    }

    /// Escribe delante los descriptores que el trozo ha declarado suyos y no tienen localizador.
    pub(super) fn with_letters(&self, mut piece: Piece) -> Piece {
        let letters: Vec<&String> =
            piece.claims.sites.iter().filter_map(|site| self.letters.get(site)).collect();
        if !letters.is_empty() {
            let all = letters.iter().map(|one| one.as_str()).collect::<Vec<_>>().join(",");
            piece.text = format!("({all})-{}", piece.text);
            (piece.depth, piece.compound) = (piece.depth.max(1), true);
        }
        piece
    }

    /// El isótopo de un nitrógeno que cuentan las palabras de un grupo no tiene dónde decirse.
    fn with_bridge(&self, piece: Piece, s: usize) -> Named<Piece> {
        match self.heavy(s) {
            Some(_) => Err(Fail::Unsupported("un isótopo en el nitrógeno de un amido")),
            None => Ok(piece),
        }
    }

    /// Un `–C(=X)–R` con R de carbono, de anillo o hidrógeno: lo que da un «-oílo», «-tioílo» o «-imidoílo».
    fn is_acyl(&self, c: usize, from: usize) -> bool {
        if self.z(c) != 6 || self.ring(c) || self.charge(c) != 0 {
            return false;
        }
        let others = self.others(c, from);
        let (doubles, rest): (Vec<_>, Vec<_>) = others.iter().partition(|(_, order)| *order == 2);
        let [(x, _)] = doubles[..] else { return false };
        doubled_by(self.m, x, c).is_some()
            && rest.len() < 2
            && rest.iter().all(|(r, order)| *order == 1 && (self.z(*r) == 6 || self.ring(*r)))
    }

    /// Si el nitrógeno que lleva este grupo es el de una amida suya: acilos y sulfonilos.
    fn gives_amide(&self, c: usize, from: usize) -> bool {
        if matches!(self.z(c), 16 | 34 | 52) && !self.ring(c) && self.charge(c) == 0 {
            let others = self.others(c, from);
            let (doubles, rest): (Vec<_>, Vec<_>) = others.iter().partition(|(_, order)| *order == 2);
            return matches!(doubles.len(), 1 | 2)
                && doubles.iter().all(|(x, _)| doubled_by(self.m, *x, c).is_some())
                && matches!(rest[..], [(r, 1)] if self.z(r) == 6 || self.ring(r));
        }
        self.is_acyl(c, from)
    }

    fn carbon(&self, p: usize, s: usize, framed: bool) -> Named<Piece> {
        let others = self.others(s, p);
        let mut claims = self.linked(p, s, Told::new(6));
        // «Propan-2-ilio» dentro de otro: la carga la dice el esqueleto.
        if self.charge(s) != 0 || self.degree(p, s) != 1 {
            return self.rooted(p, s, framed);
        }
        if let [(n, 3)] = others[..] {
            if self.z(n) == 7 && self.end(n) && self.charge(n) == 0 {
                claims.atoms.push((n, Told::new(7)));
                claims.bonds.push((s, n, Order::Of(3)));
                return Ok(self.marked(s, self.plain("cyano", claims)));
            }
        }
        let doubles: Vec<usize> =
            others.iter().filter(|(x, o)| *o == 2 && self.z(*x) != 6).map(|(x, _)| *x).collect();
        let ([x], true) = (&doubles[..], others.len() <= 2) else { return self.rooted(p, s, framed) };
        let x = *x;
        let Some((double, far)) = doubled_by(self.m, x, s) else { return self.rooted(p, s, framed) };
        if self.is_acyl(s, p) {
            return self.acyl(p, s, Ending::Acyl, &[]);
        }
        let Some(r) = others.iter().find(|(other, _)| *other != x).map(|(other, _)| *other) else {
            return Err(UNKNOWN);
        };
        // «Hidracinacarbonilo»: la hidracina es un progenitor como otro cualquiera (P-68.3.1.2.2).
        if self.hydrazine(r, s).is_some() {
            return self.acyl(p, s, Ending::Acyl, &[]);
        }
        let doubles = [(double, x, far)];
        let imino = self.claim_doubles(s, &doubles, &mut claims);
        let bond = self.m.bond_between(s, x).map(Site::Bond);
        claims.sites.extend(bond.filter(|site| self.letters.contains_key(site)));
        let mut parts: Vec<(Label, Rc<Piece>)> = Vec::new();
        for n in &imino {
            let before = if far == Some(*n) { x } else { s };
            for (other, _) in self.others(*n, before) {
                parts.push((Label::nitrogen(None, 0), self.branch(*n, other, false)?));
            }
        }
        let oxygen = double == Doubled::Oxygen;
        let named = |rest: &[Joined], stem: &str, more: Option<&'static str>, end: &str| {
            let body = affixes::infixes(affixes::of(double, rest).chain(more));
            match body.is_empty() {
                true => format!("{stem}{}", if stem == "carbon" { "yl" } else { end }),
                false => affixes::open(stem, &affixes::close(&body, end)),
            }
        };
        if self.is_amide_nitrogen(r) && !is_halide(self.m, r, s) {
            claims.atoms.push((r, Told::new(7)));
            claims.bonds.push((s, r, Order::Of(1)));
            let own = self.others(r, s);
            // N la de la amida; la del imino, detrás.
            parts.iter_mut().for_each(|(at, _)| *at = Label::nitrogen(None, 1));
            for (other, _) in own {
                parts.push((Label::nitrogen(None, 0), self.branch(r, other, false)?));
            }
            let shown = !imino.is_empty();
            return Ok(
                self.with_letters(self.located(parts, &named(&[], "carbam", None, "oyl"), claims, shown).1)
            );
        }
        if is_halide(self.m, r, s) {
            let inner = self.branch(s, r, false)?;
            let (class, _) = self.halide(s, r)?;
            let infix = infix(&class).ok_or(UNKNOWN)?;
            claims.atoms.extend(inner.claims.atoms.iter().cloned());
            claims.bonds.extend(inner.claims.bonds.iter().cloned());
            let word = named(&[], "carbon", Some(infix), "oyl");
            return Ok(self.with_letters(self.located(parts, &word, claims, true).1));
        }
        match closed_by(self.m, r, s) {
            Some((Function::Acid | Function::Carboxylate, Joined::Oxygen, _)) if oxygen => {
                claims.atoms.push((r, Told::charged(8, self.charge(r))));
                claims.bonds.push((s, r, Order::Of(1)));
                let word = if self.charge(r) == 0 { "carboxy" } else { "carboxylato" };
                return Ok(self.plain(word, claims));
            }
            Some((Function::Acid, Joined::Sulfur, _)) if double == Doubled::Sulfur => {
                claims.atoms.push((r, Told::new(16)));
                claims.bonds.push((s, r, Order::Of(1)));
                return Ok(self.plain("dithiocarboxy", claims));
            }
            Some((Function::Acid, Joined::Peroxy, atoms)) => {
                for (before, atom) in [(s, atoms[0]), (atoms[0], atoms[1])] {
                    claims.atoms.push((atom, Told::new(8)));
                    claims.bonds.push((before, atom, Order::Of(1)));
                }
                let word = named(&[Joined::Peroxy], "carbon", None, "oyl");
                return Ok(self.with_letters(self.located(parts, &word, claims, true).1));
            }
            _ => {}
        }
        let word = named(&[], "carbon", None, "oyl");
        let inner = self.branch(s, r, false)?;
        if imino.is_empty() {
            return Ok(self.before(vec![inner], &word, claims));
        }
        // «C-hidroxicarbonimidoílo»: hay un nitrógeno con el que confundirse.
        parts.push((Label::lettered("C"), inner));
        Ok(self.with_letters(self.located(parts, &word, claims, true).1))
    }

    fn boron(&self, p: usize, s: usize, framed: bool) -> Named<Piece> {
        let others = self.others(s, p);
        let acid = |o: usize| self.z(o) == 8 && self.end(o) && self.charge(o) == 0;
        if let ([(a, 1), (b, 1)], 0) = (&others[..], self.charge(s)) {
            if acid(*a) && acid(*b) {
                let mut claims = self.linked(p, s, Told::new(5));
                for o in [*a, *b] {
                    claims.atoms.push((o, Told::new(8)));
                    claims.bonds.push((s, o, Order::Of(1)));
                }
                return Ok(self.plain("borono", claims));
            }
        }
        self.rooted(p, s, framed)
    }

    /// Un fósforo, un arsénico o un antimonio: el acilo de su oxoácido o, si no lo es, su hidruro.
    fn phosphorus(&self, p: usize, s: usize, framed: bool) -> Named<Piece> {
        if self.degree(p, s) == 1 && self.charge(s) == 0 {
            if let Some(piece) = self.oxo_acyl(p, s)? {
                return Ok(piece);
            }
        }
        self.rooted(p, s, framed)
    }
}
