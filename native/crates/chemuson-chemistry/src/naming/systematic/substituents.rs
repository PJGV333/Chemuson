//! Lo que cuelga de un esqueleto cuando empieza por algo que no es una cadena ni un anillo: los
//! grupos que se dicen con un prefijo propio y los que hacen de puente —«oxi», «sulfanilo», «amino»—.

use std::rc::Rc;

use super::build::{Builder, Fail, Named, Piece, AMIDO, OYL};
use super::cover::{Claims, Order, Site, Told};
use super::skeleton::Frame;
use super::words::Label;

const UNKNOWN: Fail = Fail::Unsupported("un sustituyente que este motor no sabe decir");

impl Builder<'_> {
    pub(super) fn substituent(&self, p: usize, s: usize, framed: bool) -> Named<Piece> {
        if self.m.atom(s).radical {
            return Err(Fail::Unsupported("un electrón desapareado"));
        }
        if self.ring(s) {
            return self.rooted(p, s, framed);
        }
        match self.z(s) {
            1 => self.hydrogen(p, s),
            6 => self.carbon(p, s, framed),
            7 => self.nitrogen(p, s, framed),
            8 => self.oxygen(p, s),
            16 | 34 => self.sulfur(p, s),
            9 | 17 | 35 | 53 => self.halogen(p, s),
            5 => self.boron(p, s, framed),
            15 => self.phosphorus(p, s, framed),
            14 | 32 | 50 => self.rooted(p, s, framed),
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
            }
        }
    }

    fn marked(&self, s: usize, mut piece: Piece) -> Piece {
        if let Some(mass) = self.heavy(s) {
            piece.text = format!("({mass}{}){}", self.m.atom(s).element, piece.text);
            piece.depth = piece.depth.max(1);
            self.mark(s, &mut piece.claims);
        }
        piece
    }

    /// La palabra de un puente, con el isótopo de su átomo pegado: «(15N)amino».
    fn isotopic(&self, s: usize, word: &str, claims: &mut Claims) -> String {
        self.mark(s, claims);
        match self.heavy(s) {
            Some(mass) => format!("({mass}{}){word}", self.m.atom(s).element),
            None => word.to_owned(),
        }
    }

    fn hydrogen(&self, p: usize, s: usize) -> Named<Piece> {
        let word = match self.m.atom(s).isotope {
            Some(2) => "deuterio",
            Some(3) => "tritio",
            _ => return Err(UNKNOWN),
        };
        let mut claims = self.linked(p, s, Told::new(1));
        self.mark(s, &mut claims);
        Ok(self.plain(word, claims))
    }

    fn halogen(&self, p: usize, s: usize) -> Named<Piece> {
        let (word, z) = match self.z(s) {
            9 => ("fluoro", 9),
            17 => ("chloro", 17),
            35 => ("bromo", 35),
            _ => ("iodo", 53),
        };
        if !self.end(s) || self.charge(s) != 0 || self.degree(p, s) != 1 {
            return Err(Fail::Unsupported("un halógeno con más de un enlace"));
        }
        Ok(self.marked(s, self.plain(word, self.linked(p, s, Told::new(z)))))
    }

    fn oxygen(&self, p: usize, s: usize) -> Named<Piece> {
        let mut claims = self.linked(p, s, Told::charged(8, self.charge(s)));
        let others = self.others(s, p);
        let piece = match (self.degree(p, s), self.charge(s), &others[..]) {
            (2, 0, []) => self.plain("oxo", claims),
            (1, 0, []) => self.plain("hydroxy", claims),
            (1, -1, []) => self.plain("oxido", claims),
            (1, 0, [(r, 1)]) => {
                let r = *r;
                if self.z(r) == 8 && !self.ring(r) && self.charge(r) == 0 {
                    return self.peroxy(s, r, claims);
                }
                let inner = self.branch(s, r, false)?;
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

    fn sulfur(&self, p: usize, s: usize) -> Named<Piece> {
        let (degree, charge, others) = (self.degree(p, s), self.charge(s), self.others(s, p));
        let selenium = self.z(s) == 34;
        let mut claims = self.linked(p, s, Told::charged(if selenium { 34 } else { 16 }, charge));
        let word = |thio: &'static str, seleno: &'static str| if selenium { seleno } else { thio };
        if charge == 1 && degree == 1 && !selenium && others.iter().all(|(_, order)| *order == 1) {
            let parts = others.iter().map(|(r, _)| self.branch(s, *r, false)).collect::<Named<Vec<_>>>()?;
            return Ok(self.before(parts, "sulfaniumyl", claims));
        }
        let (oxo, rest): (Vec<_>, Vec<_>) =
            others.iter().partition(|(o, order)| *order == 2 && self.z(*o) == 8 && self.end(*o));
        let piece = match (degree, charge, oxo.len(), &rest[..]) {
            (2, 0, 0, []) => self.plain(word("sulfanylidene", "selanylidene"), claims),
            (1, 0, 0, []) => self.plain(word("sulfanyl", "selanyl"), claims),
            (1, -1, 0, []) => self.plain(word("sulfido", "selenido"), claims),
            (1, 0, 0, [(r, 1)]) => {
                if !selenium
                    && self.z(*r) == 16
                    && !self.ring(*r)
                    && self.heavy(s).or(self.heavy(*r)).is_none()
                    && self.others(*r, s).iter().all(|(_, o)| *o == 1)
                {
                    let more = self.linked(s, *r, Told::new(16));
                    claims.atoms.extend(more.atoms);
                    claims.bonds.extend(more.bonds);
                    let far = self.others(*r, s);
                    let far = far.iter().map(|(far, _)| self.branch(*r, *far, false));
                    return Ok(self.before(far.collect::<Named<Vec<_>>>()?, "disulfanyl", claims));
                }
                let word = self.isotopic(s, word("sulfanyl", "selanyl"), &mut claims);
                return Ok(self.before(vec![self.branch(s, *r, false)?], &word, claims));
            }
            (1, 0, 1 | 2, [(r, 1)]) if !selenium => {
                let bound = if oxo.len() == 2 { 6 } else { 4 };
                claims.atoms[0].1 = claims.atoms[0].1.clone().valence(bound);
                for (o, _) in &oxo {
                    claims.atoms.push((*o, Told::new(8)));
                    claims.bonds.push((s, *o, Order::Of(2)));
                }
                let site = Site::Atom(s);
                if self.letters.contains_key(&site) {
                    claims.sites.push(site);
                }
                let word = if oxo.len() == 2 { "sulfonyl" } else { "sulfinyl" };
                return self.beyond_sulfur(s, *r, word, claims);
            }
            _ => return Err(UNKNOWN),
        };
        Ok(self.marked(s, piece))
    }

    fn beyond_sulfur(&self, s: usize, r: usize, word: &str, mut claims: Claims) -> Named<Piece> {
        let full = word == "sulfonyl";
        if self.z(r) == 6 || self.ring(r) {
            return self.sulfonyl(s, r, word, claims);
        }
        if self.z(r) == 8 && self.end(r) {
            let word = match (full, self.charge(r)) {
                (true, 0) => "sulfo",
                (true, -1) => "sulfonato",
                (false, 0) => "sulfino",
                (false, -1) => "sulfinato",
                _ => return Err(UNKNOWN),
            };
            let more = self.linked(s, r, Told::charged(8, self.charge(r)));
            claims.atoms.extend(more.atoms);
            claims.bonds.extend(more.bonds);
            return Ok(self.with_letters(self.plain(word, claims)));
        }
        if self.z(r) == 7 && full && self.is_plain_nitrogen(r) {
            let more = self.linked(s, r, Told::new(7));
            claims.atoms.extend(more.atoms);
            claims.bonds.extend(more.bonds);
            let parts =
                self.others(r, s).iter().map(|(far, _)| self.branch(r, *far, false)).collect::<Named<_>>()?;
            return Ok(self.before(parts, "sulfamoyl", claims));
        }
        Ok(self.with_letters(self.before(vec![self.branch(s, r, false)?], word, claims)))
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
        if charge != 0 {
            return Err(Fail::Unsupported("un nitrógeno cargado en un sustituyente"));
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
        let twin = others.iter().find(|(r, order)| {
            z(*r) == 7 && !self.ring(*r) && self.charge(*r) == 0 && (*order == 1 || degree == 1)
        });
        if let Some((r, order)) = twin {
            let name = if *order == 1 { "hydrazine" } else { "diazene" };
            return self.free_valence(p, s, vec![Frame::whole(&[s, *r], name)], framed);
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
        // Un solo acilo y un hidrógeno: «acetamido» (P-66.1.1.4).
        if let [(r, 1)] = others[..] {
            if self.is_acyl(r, s) {
                let mut piece = self.acyl(s, r, AMIDO)?;
                piece.claims.atoms.extend(claims.atoms);
                piece.claims.bonds.extend(claims.bonds);
                return Ok(piece);
            }
        }
        let parts = others.iter().map(|(r, _)| self.branch(s, *r, false)).collect::<Named<Vec<_>>>()?;
        if let ([one], None) = (&parts[..], self.m.atom(s).isotope) {
            if one.atoms.len() == 6 && one.text.ends_with("phenyl") {
                let front = one.text.trim_end_matches("phenyl");
                let whole = self.plain(format!("{front}anilino"), claims);
                let (depth, compound) = (one.depth, one.compound);
                return Ok(Piece { parts: vec![(Label::default(), one.clone())], depth, compound, ..whole });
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

    /// Un `–C(=O)–R` con R de carbono, de anillo o hidrógeno: lo que da un «-oílo».
    fn is_acyl(&self, c: usize, from: usize) -> bool {
        if self.z(c) != 6 || self.ring(c) || self.charge(c) != 0 {
            return false;
        }
        let others = self.others(c, from);
        let oxo = others.iter().any(|(o, order)| *order == 2 && self.z(*o) == 8 && self.end(*o));
        let mut rest = others.iter().filter(|(_, order)| *order != 2);
        oxo && others.len() <= 2 && rest.all(|(r, _)| self.z(*r) == 6 || self.ring(*r))
    }

    fn carbon(&self, p: usize, s: usize, framed: bool) -> Named<Piece> {
        let others = self.others(s, p);
        let mut claims = self.linked(p, s, Told::new(6));
        if self.charge(s) != 0 {
            return Err(Fail::Unsupported("un carbono cargado"));
        }
        if self.degree(p, s) != 1 {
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
        let rest = others.iter().find(|(other, _)| *other != x).map(|(other, _)| *other);
        let terminal = self.end(x) && self.charge(x) == 0;
        if self.z(x) == 8 && terminal {
            if self.is_acyl(s, p) {
                return self.acyl(p, s, OYL);
            }
            claims.atoms.push((x, Told::new(8)));
            claims.bonds.push((s, x, Order::Of(2)));
            let Some(r) = rest else { return Err(UNKNOWN) };
            if self.z(r) == 8 && self.end(r) {
                let more = self.linked(s, r, Told::charged(8, self.charge(r)));
                claims.atoms.extend(more.atoms);
                claims.bonds.extend(more.bonds);
                let word = if self.charge(r) == 0 { "carboxy" } else { "carboxylato" };
                return Ok(self.plain(word, claims));
            }
            if self.is_plain_nitrogen(r) {
                return self.carbamoyl(s, r, "carbamoyl", claims);
            }
            return Ok(self.before(vec![self.branch(s, r, false)?], "carbonyl", claims));
        }
        let Some(r) = rest.filter(|r| self.is_plain_nitrogen(*r)) else { return self.rooted(p, s, framed) };
        if self.z(x) == 16 && terminal {
            claims.atoms.push((x, Told::new(16)));
            claims.bonds.push((s, x, Order::Of(2)));
            return self.carbamoyl(s, r, "carbamothioyl", claims);
        }
        if self.z(x) == 7 && !self.ring(x) && self.charge(x) == 0 && self.others(x, s).len() < 2 {
            claims.atoms.extend([(x, Told::new(7)), (r, Told::new(7))]);
            claims.bonds.extend([(s, x, Order::Of(2)), (s, r, Order::Of(1))]);
            let bond = self.m.bond_between(s, x).map(Site::Bond);
            claims.sites.extend(bond.filter(|site| self.letters.contains_key(site)));
            let mut parts = Vec::new();
            for (n, primes) in [(r, 0), (x, 1)] {
                for (far, _) in self.others(n, s) {
                    parts.push((Label::nitrogen(None, primes), self.branch(n, far, false)?));
                }
            }
            return Ok(self.with_letters(self.located(parts, "carbamimidoyl", claims).1));
        }
        self.rooted(p, s, framed)
    }

    fn carbamoyl(&self, c: usize, n: usize, word: &str, mut claims: Claims) -> Named<Piece> {
        claims.atoms.push((n, Told::new(7)));
        claims.bonds.push((c, n, Order::Of(1)));
        let parts = self
            .others(n, c)
            .iter()
            .map(|(far, _)| self.branch(n, *far, false))
            .collect::<Named<Vec<Rc<_>>>>()?;
        Ok(self.before(parts, word, claims))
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

    fn phosphorus(&self, p: usize, s: usize, framed: bool) -> Named<Piece> {
        let others = self.others(s, p);
        let doubles: Vec<usize> = others.iter().filter(|(_, order)| *order == 2).map(|(x, _)| *x).collect();
        let oxo = |x: &usize| matches!(self.z(*x), 8 | 16) && self.end(*x) && self.charge(*x) == 0;
        let ([x], 1, 3, 0) = (&doubles[..], self.degree(p, s), others.len(), self.charge(s)) else {
            return self.rooted(p, s, framed);
        };
        if !oxo(x) {
            return self.rooted(p, s, framed);
        }
        let mut claims = self.linked(p, s, Told::new(15).valence(5));
        let oxygen = self.z(*x) == 8;
        claims.atoms.push((*x, Told::new(if oxygen { 8 } else { 16 })));
        claims.bonds.push((s, *x, Order::Of(2)));
        let site = Site::Atom(s);
        if self.letters.contains_key(&site) {
            claims.sites.push(site);
        }
        let rest: Vec<usize> = others.iter().map(|(r, _)| *r).filter(|r| r != x).collect();
        let acid = |o: &usize| self.z(*o) == 8 && self.end(*o) && self.charge(*o) == 0;
        if self.z(*x) == 8 && rest.iter().all(acid) {
            for o in rest {
                claims.atoms.push((o, Told::new(8)));
                claims.bonds.push((s, o, Order::Of(1)));
            }
            return Ok(self.plain("phosphono", claims));
        }
        let parts = rest.iter().map(|r| self.branch(s, *r, false)).collect::<Named<Vec<_>>>()?;
        let word = if oxygen { "phosphoryl" } else { "phosphorothioyl" };
        Ok(self.with_letters(self.before(parts, word, claims)))
    }
}
