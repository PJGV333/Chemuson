//! Los grupos característicos de la nomenclatura: los que pueden dar sufijo, dónde pueden colgar y
//! qué estructuras optan a llevarlos.
//!
//! No es [`crate::groups`], que contesta «qué funciones hay aquí» para quien mira la molécula. Un
//! hemiacetal es para él una función, y para un nombre es un hidroxilo con un alcoxi al lado; la
//! lactona es allí un éster y aquí una «ona» de un heterociclo (P-66.1.5 trata igual a la lactama).
//! Las clases y su orden son los de P-41, y son las mismas de [`crate::priorities`].
//!
//! Aquí no hay palabras: ni sufijos, ni localizadores. Lo que hay es **toda** la molécula, y no sólo
//! una cadena elegida antes: buscar el grupo principal dentro de la cadena más larga es lo que hacía
//! que un alcohol en una rama corta desapareciera del nombre.

use std::cmp::{Ordering, Reverse};

use crate::graph::Molecule;
use crate::hydrides;
use crate::ions;
use crate::priorities::{chains, choose, Candidate, Class, Status, Test, Where, SHOWN, STRUCTURE_ORDER};

pub mod polyacids;

/// Lo que puede dar sufijo, o dar nombre él solo.
///
/// Lo que distingue a un tioéster de un éster no es otra función: es qué átomo ocupa cada sitio, y lo
/// dice [`Swap`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Function {
    /// Un centro del propio esqueleto: le falta hidrógeno o tiene carga (P-71 a P-73). No es un sufijo
    /// que cuelgue, pero manda como si lo fuera.
    Radical,
    AcylRadical,
    Aminyl,
    Iminyl,
    Anion,
    Carboxylate,
    Olate,
    Aminide,
    Iminide,
    /// R3N–O, dibujado con cargas: «N-óxido» (P-62.5). Cuenta como ion dipolar.
    AmineOxide,
    /// El de una imina, que es una nitrona (P-74.2.2.1.9).
    ImineOxide,
    /// El de un nitrógeno del esqueleto: «piridina 1-óxido», «difenildiaceno óxido».
    SkeletalOxide,
    Cation,
    Acylium,
    /// –N₂⁺
    Diazonium,
    Aminium,
    Iminium,
    Aminylium,
    /// Un nitrógeno con dos electrones de menos: «metanaminilideno» (P-71.3.2).
    Aminylidene,
    /// Los de una amida, con el sufijo de la amida delante: «benzamidio», «acetamidilio», «formamidilo»
    /// (P-71.3.2, P-73.1.2.1, P-73.2.3.2).
    Amidium,
    Amidylium,
    Amidyl,
    Amidylidene,
    /// –C≡N⁺–: «benzonitrilio».
    Nitrilium,
    /// –C≡N⁺–O⁻: el nitrilo neutro, y «óxido» detrás (P-66.5.4.1, P-74.2.2.2.1.2).
    NitrileOxide,
    Acid,
    Anhydride,
    Ester,
    AcylHalide,
    Amide,
    Hydrazide,
    Nitrile,
    Aldehyde,
    Ketone,
    Alcohol,
    /// –OOH: «peroxol».
    /// «Dietilcianamida» (P-66.1.6.2).
    Cyanamide,
    /// «Tiocianato de propan-2-ilo»: el éster del ácido ciánico y de sus análogos (P-65.6.3.3.7).
    CyanicEster,
    Peroxol,
    /// «Metanoperoxolato», «etano(SO-tioperoxolato)» (P-72.2.2.2.2).
    Peroxolate,
    Amine,
    Imine,
    /// La familia del ácido carbónico: su carbono no lleva esqueleto y el progenitor es él mismo.
    CarbonicAcid,
    CarbonicEster,
    CarbonicHalide,
    Urea,
    Guanidine,
    Guanidinium,
    /// La urea o la isourea con un hidrón de más (P-73.1.2.2).
    Uronium,
    /// Un oxoácido de fósforo sin su hidroxilo: «dimetilfosfinoílio» (P-73.2.3.1).
    OxoAcylium,
    /// Los oxoácidos de un átomo que no es carbono (P-67.1), que también son su propio progenitor.
    OxoAnion,
    OxoAcid,
    OxoEster,
    OxoHalide,
    OxoAmide,
    OxoHydrazide,
}

impl Function {
    /// Su clase de P-41 y su sitio dentro de ella: menor es más antigua.
    pub fn class(self) -> Class {
        let (number, within) = match self {
            Function::Radical => (1, 0),
            Function::AcylRadical => (1, 1),
            Function::Amidyl => (1, 2),
            Function::Aminyl => (1, 3),
            Function::Iminyl => (1, 4),
            Function::Amidylidene => (1, 5),
            Function::Aminylidene => (1, 6),
            Function::Carboxylate => (4, 0),
            Function::Anion => (4, 1),
            Function::Olate => (4, 3),
            Function::Peroxolate => (4, 7),
            Function::Aminide => (4, 4),
            Function::Iminide => (4, 5),
            Function::AmineOxide => (5, 0),
            Function::ImineOxide => (5, 1),
            Function::NitrileOxide => (5, 2),
            Function::SkeletalOxide => (5, 3),
            // Los de «-ilio» antes que los de «-io» (P-73.7), y en cada uno el orden de sus sufijos.
            Function::Acylium => (6, 0),
            Function::OxoAcylium => (6, 1),
            Function::Diazonium => (6, 2),
            Function::Amidylium => (6, 3),
            Function::Aminylium => (6, 4),
            Function::Amidium => (6, 5),
            Function::Nitrilium => (6, 6),
            Function::Aminium => (6, 7),
            Function::Iminium => (6, 8),
            Function::Cation => (6, 9),
            Function::Guanidinium => (6, 10),
            Function::Uronium => (6, 11),
            Function::Acid => (7, 0),
            Function::CarbonicAcid => (7, 3),
            Function::OxoAnion => (4, 2),
            Function::OxoAcid => (7, 4),
            Function::Anhydride => (8, 0),
            Function::Ester => (9, 0),
            Function::CarbonicEster => (9, 3),
            Function::CyanicEster => (9, 5),
            Function::OxoEster => (9, 4),
            Function::OxoHalide => (10, 2),
            Function::OxoAmide => (11, 5),
            Function::OxoHydrazide => (12, 1),
            Function::AcylHalide => (10, 0),
            Function::CarbonicHalide => (10, 1),
            Function::Amide => (11, 0),
            Function::Urea => (11, 3),
            Function::Guanidine => (11, 4),
            Function::Cyanamide => (11, 6),
            Function::Hydrazide => (12, 0),
            Function::Nitrile => (14, 0),
            Function::Aldehyde => (15, 0),
            Function::Ketone => (16, 0),
            Function::Alcohol => (17, 0),
            Function::Peroxol => (18, 0),
            Function::Amine => (19, 0),
            Function::Imine => (20, 0),
        };
        Class { number, within }
    }

    /// Si es un átomo del esqueleto y no un grupo que cuelgue de él.
    pub fn is_center(self) -> bool {
        matches!(self, Function::Radical | Function::Anion | Function::Cation)
    }

    /// Un óxido de nitrógeno, que se dice detrás y una vez (P-62.5).
    pub fn is_oxide(self) -> bool {
        matches!(
            self,
            Function::AmineOxide | Function::ImineOxide | Function::NitrileOxide | Function::SkeletalOxide
        )
    }

    /// Si es una amida a la que se le ha quitado o puesto algo en el nitrógeno.
    pub fn is_amidic(self) -> bool {
        matches!(self, Function::Amidium | Function::Amidylium | Function::Amidyl | Function::Amidylidene)
    }

    /// Si el progenitor es el propio grupo, y no un hidruro que lo lleve.
    pub fn is_carbonic(self) -> bool {
        matches!(
            self,
            Function::CarbonicAcid
                | Function::CarbonicEster
                | Function::CarbonicHalide
                | Function::Urea
                | Function::Guanidine
                | Function::Guanidinium
                | Function::Uronium
                | Function::Cyanamide
                | Function::CyanicEster
        ) || self.is_oxoacid()
    }

    /// Si es de un oxoácido de P-67.1.
    pub fn is_oxoacid(self) -> bool {
        matches!(
            self,
            Function::OxoAnion
                | Function::OxoAcid
                | Function::OxoEster
                | Function::OxoHalide
                | Function::OxoAmide
                | Function::OxoHydrazide
                | Function::OxoAcylium
        )
    }
}

/// El ácido del que deriva un grupo, en el orden de P-41 (clase 7a).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
pub enum Family {
    #[default]
    Carboxylic,
    Sulfonic,
    Sulfinic,
    Selenonic,
    Seleninic,
    Telluronic,
    Tellurinic,
}

/// Lo que ocupa el sitio de un «=O».
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
pub enum Doubled {
    #[default]
    Oxygen,
    Sulfur,
    Selenium,
    Tellurium,
    /// =N–
    Imido,
    /// =N–N<
    Hydrazono,
}

/// Lo que ocupa el sitio del «–O–» de un ácido.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
pub enum Joined {
    #[default]
    Oxygen,
    /// –O–O–
    Peroxy,
    Sulfur,
    Selenium,
    Tellurium,
}

/// Qué átomos ocupan los sitios de los oxígenos de un grupo: el reemplazo funcional de P-35.2.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Swap {
    pub family: Family,
    pub double: Doubled,
    /// El segundo «=O» de un sulfónico.
    pub second: Option<Doubled>,
    /// El «–O–», en los ácidos, sus sales y sus ésteres; en un alcohol, el propio oxígeno.
    pub single: Joined,
}

impl Swap {
    pub fn doubles(&self) -> impl Iterator<Item = Doubled> {
        [Some(self.double), self.second].into_iter().flatten()
    }

    /// El orden de la tabla 4.4: por ácidos; en cada uno los de oxígeno, los peroxi y los de otro
    /// calcógeno, y luego lo mismo con «imido» y con «hidrazono».
    pub fn rank(&self) -> (Family, usize, usize, u8, Vec<u8>, u8) {
        let count = |what: Doubled| self.doubles().filter(|one| *one == what).count();
        let single = match self.single {
            Joined::Oxygen | Joined::Peroxy => 0,
            Joined::Sulfur => 1,
            Joined::Selenium => 2,
            Joined::Tellurium => 3,
        };
        let chalcogens = self.doubles().filter_map(|one| match one {
            Doubled::Oxygen => Some(0),
            Doubled::Sulfur => Some(1),
            Doubled::Selenium => Some(2),
            Doubled::Tellurium => Some(3),
            Doubled::Imido | Doubled::Hydrazono => None,
        });
        // Con más de los de antes, antes: O, luego S, Se y Te.
        let mut all: Vec<u8> = chalcogens.chain([single]).collect();
        all.sort_unstable();
        let changed = all.iter().any(|one| *one > 0);
        let group = match (self.single == Joined::Peroxy, changed) {
            (false, false) => 0,
            (true, _) => 1,
            (false, true) => 2,
        };
        (self.family, count(Doubled::Hydrazono), count(Doubled::Imido), group, all, single)
    }
}

/// Un grupo encontrado.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Characteristic {
    pub function: Function,
    pub swap: Swap,
    /// El átomo que lo define.
    pub center: usize,
    /// Si el centro es un carbono que puede ser del esqueleto, como en «-oico».
    pub inside: bool,
    /// Los átomos de los que puede colgar: el carbono del alcohol, el anillo de un «-carboxílico».
    pub hangs: Vec<usize>,
    /// Los átomos que cuenta el sufijo, con el centro y el que lo cierra, en este orden.
    pub atoms: Vec<usize>,
}

impl Characteristic {
    /// Si este esqueleto lleva el grupo como sufijo. Una cadena puede tener dentro el carbono del
    /// grupo —ácido butanodioico— o dejarlo fuera —ácido propano-1,2,3-tricarboxílico—, pero no
    /// las dos cosas en un mismo nombre: eso lo dice `outside`.
    ///
    /// De una cadena sin carbonos cuelga siempre: «disiloxanocarboxílico».
    pub fn on(&self, m: &Molecule, one: &Candidate, outside: bool) -> bool {
        if self.function.is_center() || self.function == Function::SkeletalOxide {
            return one.atoms.contains(&self.center);
        }
        let carbon = one.atoms.iter().any(|atom| m.atom(*atom).z == 6);
        if self.inside && !one.ring && !outside && carbon {
            one.atoms.contains(&self.center)
        } else if one.atoms.contains(&self.center) {
            // Una amina de dentro de la cadena es «aza», y no sufijo.
            false
        } else {
            self.hangs.iter().any(|atom| one.atoms.contains(atom))
        }
    }
}

struct Near<'a> {
    m: &'a Molecule,
    /// Los carbonilos en los que, a igualdad, el esqueleto es la segunda hidracina y no la primera.
    second: &'a [usize],
}

impl Near<'_> {
    fn z(&self, atom: usize) -> u8 {
        self.m.atom(atom).z
    }

    fn links(&self, atom: usize) -> Vec<(usize, i32)> {
        let drawn = |other: usize| self.m.is_drawn_hydrogen(other) || self.m.is_isotopic_hydrogen(other);
        let near = self.m.neighbors(atom).iter().filter(|n| !drawn(n.atom));
        near.map(|n| (n.atom, self.m.order(n.bond))).collect()
    }

    fn ring(&self, atom: usize) -> bool {
        self.m.rings().atom_in_ring[atom]
    }

    /// Si es neutro y le faltan enlaces.
    fn open(&self, atom: usize) -> bool {
        let seen = self.m.atom(atom);
        seen.radical || (seen.charge == 0 && ions::center(self.m, atom).is_some_and(|c| c.kind.is_radical()))
    }

    /// Sin carga ni radical, o con la carga que se pida.
    fn charged(&self, atom: usize, charge: i32) -> bool {
        self.m.atom(atom).charge == charge && !self.open(atom)
    }

    /// Un átomo en punta y neutro.
    fn end(&self, atom: usize) -> bool {
        self.links(atom).len() == 1 && self.charged(atom, 0)
    }

    fn hydrogens(&self, atom: usize) -> i32 {
        self.m.implicit_hydrogens(atom) + self.m.isotopic_hydrogens(atom).len() as i32
    }

    /// Un nitrógeno de un diaceno: con otro al lado la cadena es un triaceno (P-68.3.1.4).
    fn azo(&self, atom: usize) -> bool {
        self.z(atom) == 7
            && !self.ring(atom)
            && self.charged(atom, 0)
            && self
                .links(atom)
                .iter()
                .any(|(o, order)| *order == 2 && self.z(*o) == 7 && self.charged(*o, 0) && !self.ring(*o))
    }

    /// Un nitrógeno que no es de un anillo y sólo lleva enlaces sencillos.
    fn plain_nitrogen(&self, atom: usize) -> bool {
        self.z(atom) == 7
            && !self.ring(atom)
            && self.charged(atom, 0)
            && self.links(atom).iter().all(|(_, order)| *order == 1)
    }

    /// El O⁻ que hace de «=O» de un N⁺ de tres sustituyentes más, si no es un nitro ni un nitrato.
    fn nitrogen_oxide(&self, atom: usize) -> Option<usize> {
        if self.z(atom) != 7 || !self.charged(atom, 1) || self.ring(atom) {
            return None;
        }
        let links = self.links(atom);
        if links.iter().any(|(o, order)| *order > 1 && self.z(*o) != 6) {
            return None;
        }
        let oxido = |o: &usize| self.z(*o) == 8 && self.charged(*o, -1) && self.links(*o).len() == 1;
        links.iter().map(|one| one.0).find(oxido)
    }

    /// Un halógeno con tres enlaces o más, que es un hidruro: «fenil-λ³-yodanodiol» (P-68.5.1).
    fn halane(&self, atom: usize) -> bool {
        matches!(self.z(atom), 9 | 17 | 35 | 53)
            && self.charged(atom, 0)
            && !self.ring(atom)
            && self.links(atom).len() > 2
            && self.links(atom).iter().all(|(_, order)| *order == 1)
    }

    /// El nitrógeno de una amida: con todo sencillo, o con un ilideno —«N-(propan-2-ilideno)acetamida»,
    /// «N-(difenil-λ⁴-sulfanilideno)bencenosulfonamida»— (P-66.1.1.3.1.1).
    fn amide_nitrogen(&self, atom: usize, from: usize) -> bool {
        if self.plain_nitrogen(atom) {
            return true;
        }
        let links = self.links(atom);
        let other = links.iter().find(|(o, _)| *o != from);
        let ylidene = |(o, order): &(usize, i32)| {
            *order == 2 && self.charged(*o, 0) && matches!(self.z(*o), 6 | 14 | 15 | 16 | 32 | 33 | 34)
        };
        self.z(atom) == 7
            && !self.ring(atom)
            && self.charged(atom, 0)
            && links.len() == 2
            && links.iter().any(|(o, order)| *o == from && *order == 1)
            && other.is_some_and(ylidene)
            && !self.pseudohalogen(atom, from)
    }

    fn halogen(&self, atom: usize) -> bool {
        matches!(self.z(atom), 9 | 17 | 35 | 53) && self.end(atom)
    }

    /// Los otros vecinos de un átomo, si éste es un puente `C–O–C` o `C–S–C`.
    fn beyond(&self, atom: usize, from: usize) -> Option<usize> {
        match self.links(atom)[..] {
            [(a, 1), (b, 1)] if self.charged(atom, 0) => Some(if a == from { b } else { a }),
            _ => None,
        }
    }

    /// El oxígeno de un `C=O` acíclico.
    fn is_acyl(&self, carbon: usize) -> bool {
        self.z(carbon) == 6
            && !self.ring(carbon)
            && self.links(carbon).iter().any(|(o, order)| *order == 2 && self.z(*o) == 8 && self.end(*o))
    }

    fn joined(&self, atom: usize) -> Option<Joined> {
        Some(match self.z(atom) {
            8 => Joined::Oxygen,
            16 => Joined::Sulfur,
            34 => Joined::Selenium,
            52 => Joined::Tellurium,
            _ => return None,
        })
    }

    /// Un nitrógeno que puede ser el segundo de una hidracida o de una hidrazona: neutro, fuera de
    /// los anillos y, si tiene un doble, hacia un carbono.
    fn second_nitrogen(&self, atom: usize) -> bool {
        self.z(atom) == 7
            && !self.ring(atom)
            && self.charged(atom, 0)
            && self.links(atom).iter().all(|(o, order)| *order == 1 || (*order == 2 && self.z(*o) == 6))
    }

    /// El nitrógeno que cuelga de éste, visto desde `from`.
    fn hydrazine(&self, atom: usize, from: usize) -> Option<usize> {
        // Con un tercer nitrógeno ya es un triazano, que es un hidruro: «N-(triazan-1-il)benzamida».
        let longer = |n: usize| {
            let links = self.links(n);
            links.iter().any(|(o, order)| {
                *o != atom && *order == 1 && self.z(*o) == 7 && !self.ring(*o) && self.second_nitrogen(*o)
            })
        };
        let links = self.links(atom);
        let mut far = links
            .iter()
            .filter(|(o, order)| *o != from && *order == 1 && self.second_nitrogen(*o) && !longer(*o));
        match (far.next(), far.next()) {
            (Some((one, _)), None) => Some(*one),
            _ => None,
        }
    }

    /// Un átomo que no es de carbono y es de un hidruro que puede llevar un sufijo: el de una hidracina
    /// —también con carga—, el de un diazeno o el de un silano. Visto desde `from`.
    fn hydride(&self, atom: usize, from: usize) -> bool {
        let links = self.links(atom);
        if self.ring(atom) {
            return false;
        }
        if matches!(self.z(atom), 14 | 32 | 50) {
            return self.charged(atom, 0) && links.iter().all(|(_, order)| *order == 1);
        }
        let plain = |n: usize| {
            self.links(n).iter().all(|(o, order)| match order {
                1 => self.z(*o) != 8,
                2 => self.z(*o) == 6 || (self.z(*o) == 7 && self.charged(*o, 0)),
                _ => false,
            })
        };
        let far = |n: usize| {
            self.z(n) == 7
                && !self.ring(n)
                && self.m.atom(n).charge >= 0
                && !self.m.atom(n).radical
                && plain(n)
        };
        let here = self.charged(atom, 0) || (self.charged(atom, -1) && !self.m.atom(atom).radical);
        let twins = links.iter().filter(|(o, order)| *o != from && *order == 1 && far(*o)).count();
        self.azo(atom) || (self.z(atom) == 7 && here && plain(atom) && twins > 0)
    }

    /// El calcógeno al que está unido éste, si los dos son un «-peroxolato» de un carbono o de un anillo.
    fn peroxolate(&self, far: usize) -> Option<usize> {
        let [(inner, 1)] = self.links(far)[..] else { return None };
        let right = self.joined(far).is_some()
            && self.joined(inner).is_some()
            && self.charged(far, -1)
            && !self.ring(inner);
        let root = self.beyond(inner, far).filter(|_| right)?;
        (self.ring(root) || (self.z(root) == 6 && !self.is_acyl(root))).then_some(inner)
    }

    /// Lo que sale del ácido ciánico: una cianamida, o el éster de un carbono que no es de un acilo.
    fn cyanic(&self, c: usize, n: usize, one: usize) -> Option<Characteristic> {
        let (function, single) = if self.ring(one) {
            return None;
        } else if self.amide_nitrogen(one, c)
            && !self.links(one).iter().any(|(o, _)| self.bonded_nitrogen(*o))
        {
            (Function::Cyanamide, Joined::Oxygen)
        } else {
            let far = self.beyond(one, c)?;
            if !(self.z(far) == 6) || self.is_acyl(far) {
                return None;
            }
            (Function::CyanicEster, self.joined(one)?)
        };
        let swap = Swap { single, ..Swap::default() };
        let atoms = vec![c, n, one];
        Some(Characteristic { function, swap, center: c, inside: true, hangs: Vec::new(), atoms })
    }

    fn bonded_nitrogen(&self, atom: usize) -> bool {
        self.z(atom) == 7 && !self.ring(atom)
    }

    /// De dos hidracinas iguales de un carbonilo, la que lleva más cosas puestas.
    fn fuller(&self, one: usize, two: usize, c: usize) -> usize {
        match self.worn(two, c).cmp(&self.worn(one, c)) {
            Ordering::Greater => two,
            Ordering::Equal if self.second.contains(&c) => two,
            _ => one,
        }
    }

    fn worn(&self, n: usize, c: usize) -> (usize, usize, i32) {
        let far = self.hydrazine(n, c).unwrap_or(n);
        let of = |atom: usize| self.links(atom).len();
        (of(n) + of(far), of(n), self.hydrogens(far))
    }

    /// Un azufre seguido de otro, o de un oxígeno con otro detrás: es de un polisulfano o de un
    /// ditioxano.
    fn in_chalcogens(&self, s: usize) -> bool {
        let z = self.z(s);
        let twin = |atom: usize, from: usize| atom != from && self.z(atom) == z && !self.ring(atom);
        self.links(s).iter().any(|(next, order)| {
            *order == 1
                && !self.ring(*next)
                && (twin(*next, s)
                    || self.z(*next) < z
                        && matches!(self.z(*next), 8 | 16 | 34)
                        && self.links(*next).iter().any(|(far, k)| *k == 1 && twin(*far, s)))
        })
    }

    /// Un calcógeno de una cadena de iguales que puede llevar un sulfónico. Con sólo dos entre dos sulfónicos
    /// es un ácido de dos centros: «2-(ditioperoxi)disulfúrico» (P-67.2.2.2).
    fn chalcogens(&self, atom: usize, from: usize) -> bool {
        let z = self.z(atom);
        let plain = |a: usize| {
            self.z(a) == z
                && !self.ring(a)
                && self.charged(a, 0)
                && self.links(a).iter().all(|(_, order)| *order == 1)
        };
        if !matches!(z, 16 | 34 | 52) || !plain(atom) {
            return false;
        }
        let (mut run, mut before, mut last) = (1, from, atom);
        while let Some((next, _)) =
            self.links(last).into_iter().find(|(next, _)| *next != before && plain(*next))
        {
            (before, last, run) = (last, next, run + 1);
        }
        let acid = self.links(last).iter().any(|(o, _)| {
            *o != before && matches!(self.z(*o), 16 | 34 | 52) && self.links(*o).iter().any(|one| one.1 == 2)
        });
        run > 2 || run == 2 && !acid
    }

    /// Un calcógeno que lleva como sufijo a otro distinto: el de una cadena de dos o más iguales —«metildisulfanol»,
    /// «metildioxidanotiol»— o uno solo entre calcógenos en punta —«sulfanol», «telanodiselenol»— (P-68.4.2).
    fn sulfane(&self, atom: usize, from: usize) -> bool {
        let z = self.z(atom);
        let plain = |a: usize| {
            !self.ring(a) && self.charged(a, 0) && self.links(a).iter().all(|(_, order)| *order == 1)
        };
        if !matches!(z, 8 | 16 | 34 | 52) || z == self.z(from) || !plain(atom) {
            return false;
        }
        let links = self.links(atom);
        if links.iter().any(|(next, _)| *next != from && self.z(*next) == z && plain(*next)) {
            return true;
        }
        // «Hidroperoxi» también es un grupo en punta: «(hidroperoxi)sulfanol».
        let end = |o: usize| {
            let far = self.links(o);
            let tail = |(far, _): &(usize, i32)| *far == atom || self.z(*far) == 8 && self.end(*far);
            matches!(self.z(o), 8 | 16 | 34 | 52) && far.iter().all(tail) && far.len() < 3
        };
        z != 8 && links.iter().all(|(o, _)| end(*o))
    }

    /// El carbono de un cianuro.
    fn nitrile(&self, c: usize) -> bool {
        self.z(c) == 6 && self.links(c).iter().any(|(n, order)| *order == 3 && self.z(*n) == 7)
    }

    /// Un acilo de carbono o de azufre con su carbono detrás: lo que hace de un éster un anhídrido.
    fn acidic(&self, far: usize, from: usize) -> bool {
        if self.ring(far) || !self.charged(far, 0) {
            return false;
        }
        let links = self.links(far);
        let doubles: Vec<usize> = links.iter().filter(|(_, order)| *order == 2).map(|(x, _)| *x).collect();
        let rest: Vec<usize> =
            links.iter().filter(|(x, order)| *order == 1 && *x != from).map(|(x, _)| *x).collect();
        let known = doubles.iter().all(|x| matches!(self.z(*x), 8 | 16 | 34) && self.end(*x));
        let body = rest.iter().all(|r| self.z(*r) == 6 && !self.nitrile(*r) || self.ring(*r));
        known
            && body
            && match self.z(far) {
                6 => doubles.len() == 1 && rest.len() < 2 && links.len() == 2 + rest.len(),
                16 | 34 => matches!(doubles.len(), 1 | 2) && rest.len() == 1,
                _ => false,
            }
    }

    /// Lo que pone `x` en el sitio de un «=O».
    fn doubled(&self, x: usize) -> Option<Doubled> {
        match self.z(x) {
            8 if self.end(x) => Some(Doubled::Oxygen),
            16 if self.end(x) => Some(Doubled::Sulfur),
            34 if self.end(x) => Some(Doubled::Selenium),
            52 if self.end(x) => Some(Doubled::Tellurium),
            7 if !self.ring(x) && self.charged(x, 0) => {
                let links = self.links(x);
                let from = links.iter().find(|(_, order)| *order == 2)?.0;
                Some(match self.hydrazine(x, from) {
                    Some(_) => Doubled::Hydrazono,
                    None => Doubled::Imido,
                })
            }
            _ => None,
        }
    }

    /// El carbono, el azufre o el análogo del acilo de una amida suya, visto desde su nitrógeno.
    fn gives_amide(&self, c: usize, n: usize) -> bool {
        if self.ring(c) || !self.charged(c, 0) {
            return false;
        }
        let others: Vec<(usize, i32)> = self.links(c).into_iter().filter(|(o, _)| *o != n).collect();
        let doubles: Vec<usize> = others.iter().filter(|one| one.1 == 2).map(|one| one.0).collect();
        let rest: Vec<usize> = others.iter().filter(|one| one.1 == 1).map(|one| one.0).collect();
        let body = rest.iter().all(|r| self.ring(*r) || self.z(*r) == 6 && self.charged(*r, 0));
        doubles.len() + rest.len() == others.len()
            && doubles.iter().all(|x| self.z(*x) != 6 && self.doubled(*x).is_some())
            && body
            && match self.z(c) {
                6 => doubles.len() == 1 && rest.len() < 2,
                16 | 34 | 52 => matches!(doubles.len(), 1 | 2) && rest.len() == 1,
                _ => false,
            }
    }

    /// Un carbono acíclico con un doble o un triple hacia un heteroátomo.
    fn multiple(&self, c: usize) -> bool {
        !self.ring(c) && self.links(c).iter().any(|(x, order)| *order > 1 && self.z(*x) != 6)
    }

    /// El carbono de un imidato, de un tioimidato o de un haluro de imidoílo, visto desde su nitrógeno.
    fn imidate(&self, c: usize, n: usize) -> bool {
        let others: Vec<usize> = self.links(c).iter().map(|one| one.0).filter(|o| *o != n).collect();
        let closes = |o: usize| {
            self.halogen(o) || matches!(self.closing(o, c), Some((Function::Acid | Function::Ester, _, _)))
        };
        let (hets, rest): (Vec<usize>, Vec<usize>) = others.iter().partition(|o| closes(**o));
        self.z(c) == 6
            && !self.ring(c)
            && hets.len() == 1
            && rest.iter().all(|r| self.ring(*r) || self.z(*r) == 6)
    }

    /// Una amida con carga o con electrones de menos en el nitrógeno: sus átomos, los del grupo entero.
    /// Con dos acilos hay uno por cada lado, y cuál manda lo decide el nombre.
    fn amidic(&self, n: usize) -> Vec<Characteristic> {
        let Some(found) = ions::center(self.m, n).filter(|_| self.z(n) == 7 && !self.ring(n)) else {
            return Vec::new();
        };
        let function = match found.kind {
            _ if found.times > 1 => return Vec::new(),
            ions::Kind::Ium => Function::Amidium,
            ions::Kind::Ylium => Function::Amidylium,
            ions::Kind::Yl => Function::Amidyl,
            ions::Kind::Ylidene => Function::Amidylidene,
            _ => return Vec::new(),
        };
        let links = self.links(n);
        // Los demás, carbonos: con otro nitrógeno es una hidracida.
        if links.iter().any(|(o, order)| *order != 1 || self.z(*o) == 7 && !self.ring(*o)) {
            return Vec::new();
        }
        let acids = links.iter().map(|one| one.0).filter(|c| self.gives_amide(*c, n));
        acids.filter_map(|c| self.amide_of(c, n, function)).collect()
    }

    fn amide_of(&self, c: usize, n: usize, function: Function) -> Option<Characteristic> {
        let others = self.links(c).into_iter().filter(|(o, _)| *o != n);
        let (doubles, rest): (Vec<_>, Vec<_>) = others.partition(|one| one.1 == 2);
        let mut kinds: Vec<(Doubled, usize)> =
            doubles.iter().map(|(x, _)| self.doubled(*x).map(|kind| (kind, *x))).collect::<Option<_>>()?;
        kinds.sort();
        let family = match (self.z(c), kinds.len()) {
            (6, _) => Family::Carboxylic,
            (16, 2) => Family::Sulfonic,
            (16, _) => Family::Sulfinic,
            (34, 2) => Family::Selenonic,
            (34, _) => Family::Seleninic,
            (_, 2) => Family::Telluronic,
            _ => Family::Tellurinic,
        };
        let mut atoms = vec![c];
        for (kind, x) in &kinds {
            atoms.push(*x);
            atoms.extend(self.hydrazine(*x, c).filter(|_| *kind == Doubled::Hydrazono));
        }
        atoms.push(n);
        let second = kinds.get(1).map(|one| one.0);
        let swap = Swap { family, double: kinds[0].0, second, ..Swap::default() };
        let hangs = rest.iter().map(|one| one.0).collect();
        Some(Characteristic { function, swap, center: c, inside: self.z(c) == 6, hangs, atoms })
    }

    /// Los grupos que hacen de halógeno en un haluro de ácido (P-65.5.2): azida, cianuro, isocianuro,
    /// isocianato e isotiocianato.
    fn pseudohalogen(&self, one: usize, from: usize) -> bool {
        if self.ring(one) || self.links(one).iter().any(|(o, order)| *o == from && *order != 1) {
            return false;
        }
        let others: Vec<(usize, i32)> = self.links(one).into_iter().filter(|(o, _)| *o != from).collect();
        let [(far, order)] = others[..] else { return false };
        let last = |atom: usize| self.links(atom).len() == 1;
        match (self.z(one), self.m.atom(one).charge, self.z(far), order) {
            (6, 0, 7, 3) => self.end(far),
            (7, 1, 6, 3) => last(far) && self.charged(far, -1),
            (7, 0, 6, 2) if !self.ring(far) && self.links(far).len() == 2 => {
                let end = self.links(far).into_iter().find(|(o, _)| *o != one);
                end.is_some_and(|(x, k)| k == 2 && matches!(self.z(x), 8 | 16 | 34) && self.end(x))
            }
            (7, 0, 7, 2) => {
                let end = self.links(far).into_iter().find(|(o, _)| *o != one);
                self.charged(far, 1) && end.is_some_and(|(x, k)| k == 2 && self.z(x) == 7 && last(x))
            }
            _ => false,
        }
    }

    /// Qué hace de un grupo lo que ocupa el sitio de su «–OH»: un ácido, su sal, un éster, una amida o
    /// una hidracida; con los átomos que son del grupo.
    fn closing(&self, y: usize, from: usize) -> Option<(Function, Joined, Vec<usize>)> {
        if self.ring(y) {
            return None;
        }
        if self.amide_nitrogen(y, from) {
            return Some(match self.hydrazine(y, from) {
                Some(far) => (Function::Hydrazide, Joined::Oxygen, vec![y, far]),
                None => (Function::Amide, Joined::Oxygen, vec![y]),
            });
        }
        let joined = self.joined(y)?;
        if self.links(y).len() == 1 {
            return match self.m.atom(y).charge {
                0 if self.hydrogens(y) == 1 => Some((Function::Acid, joined, vec![y])),
                -1 => Some((Function::Carboxylate, joined, vec![y])),
                _ => None,
            };
        }
        let far = self.beyond(y, from)?;
        let holds = |far: usize| {
            matches!(self.z(far), 6 | 13 | 14 | 31 | 32 | 49 | 50 | 81 | 82)
                || (self.ring(far) && matches!(self.z(far), 5 | 15))
                || self.halane(far)
        };
        if joined == Joined::Oxygen && self.z(far) == 8 && !self.ring(far) {
            if self.links(far).len() == 1 {
                return match self.m.atom(far).charge {
                    0 if self.end(far) => Some((Function::Acid, Joined::Peroxy, vec![y, far])),
                    -1 => Some((Function::Carboxylate, Joined::Peroxy, vec![y, far])),
                    _ => None,
                };
            }
            self.beyond(far, y).filter(|last| holds(*last) && !self.is_acyl(*last))?;
            return Some((Function::Ester, Joined::Peroxy, vec![y, far]));
        }
        if self.acidic(far, y) {
            return Some((Function::Anhydride, joined, vec![y, far]));
        }
        // «Acético peroxianhídrido»: dos calcógenos iguales entre los acilos (P-65.7.4).
        if self.z(far) == self.z(y) && !self.ring(far) {
            if let Some(last) = self.beyond(far, y).filter(|last| self.acidic(*last, far)) {
                return Some((Function::Anhydride, joined, vec![y, far, last]));
            }
        }
        (holds(far) && !self.is_acyl(far)).then(|| (Function::Ester, joined, vec![y]))
    }
}

/// Todos los grupos de la molécula que pueden dar sufijo, por el orden de sus centros.
pub fn find(m: &Molecule) -> Vec<Characteristic> {
    find_with(m, &[])
}

/// Los carbonilos entre dos hidracinas que llevan lo mismo de puesto: cuál es el esqueleto y cuál el sufijo lo
/// dicen los nombres que salgan (P-14.4 g), y no cómo se dibujó. Se pide con [`find_with`].
pub fn undecided_hydrazides(m: &Molecule) -> Vec<usize> {
    let near = Near { m, second: &[] };
    let tied = |c: &usize| {
        let links = near.links(*c);
        let arms: Vec<usize> = links
            .iter()
            .filter(|(n, order)| *order == 1 && near.plain_nitrogen(*n) && near.hydrazine(*n, *c).is_some())
            .map(|one| one.0)
            .collect();
        matches!(arms[..], [one, two] if links.len() == 3 && near.worn(one, *c) == near.worn(two, *c))
    };
    (0..m.atom_count()).filter(|atom| near.z(*atom) == 6 && near.charged(*atom, 0)).filter(tied).collect()
}

/// Como [`find`], con la segunda hidracina de esqueleto en los carbonilos de `second`.
pub fn find_with(m: &Molecule, second: &[usize]) -> Vec<Characteristic> {
    let near = Near { m, second };
    let mut found = Vec::new();
    for atom in (0..m.atom_count()).filter(|atom| near.z(*atom) == 6 && near.charged(*atom, 0)) {
        found.extend(carbon(&near, atom));
    }
    for atom in (0..m.atom_count()).filter(|atom| matches!(near.z(*atom), 16 | 34 | 52)) {
        if near.ring(atom) {
            // Los óxidos de un azufre de anillo son pseudocetonas: P-64.4.
            let doubles = near.links(atom).into_iter();
            found.extend(doubles.filter_map(|(x, order)| doubled(&near, atom, x, order)));
        } else {
            let whole = sulfur(&near, atom).or_else(|| own_parent(&near, atom));
            // «Propiliden-λ4-sulfanona» (P-74.2.2.1.8).
            let imino = |(x, order): &(usize, i32)| *order == 2 && matches!(near.z(*x), 6 | 7);
            if whole.is_none() && (near.in_chalcogens(atom) || near.links(atom).iter().any(imino)) {
                // «1λ4,2λ4-disulfano-1,2-diona», «λ6-sulfanona» con un imino (P-64.4, P-62.3.1.3).
                let doubles = near.links(atom).into_iter();
                found.extend(doubles.filter_map(|(x, order)| doubled(&near, atom, x, order)));
            }
            found.extend(whole);
            found.extend(sulfinylium(&near, atom));
        }
    }
    // «1,3,2λ5-dioxafosfepan-2-ona».
    for atom in (0..m.atom_count()).filter(|atom| matches!(near.z(*atom), 14 | 15 | 33 | 51 | 83)) {
        if near.ring(atom) && near.charged(atom, 0) {
            let doubles = near.links(atom).into_iter();
            found.extend(doubles.filter_map(|(x, order)| doubled(&near, atom, x, order)));
        }
    }
    for atom in (0..m.atom_count())
        .filter(|atom| matches!(near.z(*atom), 5 | 7 | 14 | 15 | 33 | 51 | 83) && !near.ring(*atom))
    {
        let whole = own_parent(&near, atom);
        if whole.is_none() && !matches!(near.z(atom), 5 | 7) && near.charged(atom, 0) {
            // «λ5-fosfanona», «λ5-fosfanimina» (P-64.4, P-62.3.1.3).
            let doubles = near.links(atom).into_iter();
            found.extend(doubles.filter_map(|(x, order)| doubled(&near, atom, x, order)));
        }
        found.extend(whole);
        found.extend(phosphorylium(&near, atom));
    }
    let acyls: Vec<usize> = found
        .iter()
        .filter(|one| matches!(one.function, Function::Acylium | Function::OxoAcylium))
        .map(|one| one.center)
        .collect();
    for atom in (0..m.atom_count()).filter(|atom| !acyls.contains(atom)) {
        let amides = near.amidic(atom);
        match amides.is_empty() {
            true => found.extend(ionic(&near, atom)),
            false => found.extend(amides),
        }
    }
    // Con dos acilios, cada uno es un «-ilio» de su esqueleto: «1,4-dioxobutano-1,4-bis(ilio)»
    // (P-73.5.1.2).
    let acylium = |one: &Characteristic| one.function == Function::Acylium;
    if found.iter().filter(|one| acylium(one)).count() > 1 {
        found
            .iter_mut()
            .filter(|one| acylium(one))
            .for_each(|one| *one = skeletal(Function::Cation, one.center));
    }
    // Las cargas de un ácido azónico o azínico son su manera de dibujar el «=O».
    let azonic: Vec<usize> = found
        .iter()
        .filter(|one| one.function.is_oxoacid() && near.nitrogen_oxide(one.center).is_some())
        .flat_map(|one| one.atoms.iter().copied())
        .collect();
    found.retain(|one| one.function.is_oxoacid() || !azonic.contains(&one.center));
    found.extend((0..m.atom_count()).filter_map(|atom| oxide(&near, atom)));
    // Lo que ya es de otro grupo no vuelve a serlo: el N de una amida no es una amina.
    let mut taken = vec![false; m.atom_count()];
    found.iter().flat_map(|group| &group.atoms).for_each(|atom| taken[*atom] = true);
    for atom in (0..m.atom_count()).filter(|atom| !taken[*atom] && !near.ring(*atom)) {
        found.extend(lone(&near, atom));
    }
    // Un O⁻ que no es de ninguno: «terc-butiltrioxidanuro».
    for atom in (0..m.atom_count()).filter(|atom| near.charged(*atom, -1) && near.joined(*atom).is_some()) {
        let links = near.links(atom);
        let free = !found.iter().any(|one| one.atoms.contains(&atom) || one.center == atom);
        let whole = |o: usize| near.charged(o, 0) || near.charged(o, 1) && near.z(o) == 8;
        let chained = |(o, order): &(usize, i32)| {
            *order == 1 && near.z(*o) == near.z(atom) && whole(*o) && !near.ring(*o)
        };
        if free && links.iter().all(chained) {
            found.push(skeletal(Function::Anion, atom));
        }
    }
    found.sort_by_key(|group| (group.center, group.function));
    found
}

fn skeletal(function: Function, atom: usize) -> Characteristic {
    let swap = Swap::default();
    Characteristic { function, swap, center: atom, inside: false, hangs: vec![atom], atoms: Vec::new() }
}

/// Un átomo con carga o con electrones desapareados: del esqueleto, o con sufijo propio si es el de un
/// grupo que lo tiene (P-71.3, P-72.2.2.2.3, P-73.1.2, P-73.2.3).
fn ionic(near: &Near, atom: usize) -> Option<Characteristic> {
    let found = ions::center(near.m, atom)?;
    let kind = found.kind;
    let of = match kind {
        _ if kind.is_radical() => Function::Radical,
        _ if kind.is_anion() => Function::Anion,
        _ => Function::Cation,
    };
    let links = near.links(atom);
    let charge = |one: usize| near.m.atom(one).charge;
    // Las cargas que se escriben por la valencia —nitro, óxidos, azidas, diazo— son de su grupo.
    let borrowed = |one: usize, two: usize, order: i32| {
        charge(one) * charge(two) < 0
            && (order > 1
                || [one, two].iter().any(|a| charge(*a) < 0 && near.links(*a).len() == 1 && near.z(*a) != 6))
            // Una cadena de nitrógenos o de oxígenos no se rompe (P-74.2.1.3, P-74.2.2.1.6).
            && !(near.z(one) == near.z(two)
                && matches!(near.z(one), 7 | 8)
                && order == 1
                && !near.ring(one)
                && !near.ring(two))
    };
    if links.iter().any(|(other, order)| borrowed(atom, *other, *order)) {
        return None;
    }
    if near.peroxolate(atom).is_some() {
        return None;
    }
    let group = |function, hangs: Vec<usize>| {
        let swap = Swap::default();
        let atoms = vec![atom];
        Some(Characteristic { function, swap, center: atom, inside: false, hangs, atoms })
    };
    match near.z(atom) {
        6 if !near.ring(atom) && of != Function::Anion && links.len() <= 2 => {
            let acyl = links
                .iter()
                .find(|(o, order)| *order == 2 && matches!(near.z(*o), 8 | 16 | 34 | 52) && near.end(*o));
            let rest: Vec<usize> =
                links.iter().filter(|(o, _)| Some(*o) != acyl.map(|a| a.0)).map(|one| one.0).collect();
            let plain = links.iter().filter(|(_, order)| *order > 1).count() == 1
                && rest.iter().all(|o| near.z(*o) == 6);
            match acyl.filter(|_| plain && matches!(kind, ions::Kind::Yl | ions::Kind::Ylium)) {
                Some((x, _)) => Some(Characteristic {
                    function: if kind == ions::Kind::Yl { Function::AcylRadical } else { Function::Acylium },
                    swap: Swap { double: near.doubled(*x)?, ..Swap::default() },
                    center: atom,
                    inside: true,
                    hangs: rest,
                    atoms: vec![atom, *x],
                }),
                None => Some(skeletal(of, atom)),
            }
        }
        7 if !near.ring(atom) => {
            // «N-metilmetanaminuro», «silanaminuro»: cuelga de un carbono sin otro grupo o del grupo 14,
            // como su amina. Con un acilo es «acetilazanuro» (P-72.2.2.2.4), y con otro nitrógeno, una
            // hidracina.
            let holds = |c: usize| match near.z(c) {
                6 if near.ring(c) => true,
                6 => !near.links(c).iter().any(|(x, order)| *x != atom && *order > 1 && near.z(*x) != 6),
                5 | 13 | 14 | 31 | 32 | 49 | 50 | 81 | 82 => true,
                z => z == 15 && found.times == 1,
            };
            let beside = |o: usize| {
                let plain = near.links(o).iter().all(|(_, order)| *order == 1) || near.charged(o, 1);
                holds(o) || near.halogen(o) || matches!(near.z(o), 8 | 16 | 34 | 52) && plain
            };
            let amine = found.times == 1
                && links.iter().any(|(c, _)| holds(*c))
                && links.iter().all(|(c, _)| beside(*c));
            let order = links.iter().map(|one| one.1).max().unwrap_or(0);
            let group = |function| {
                let top = links.iter().filter(|one| one.1 == order && holds(one.0));
                let hangs: Vec<usize> = top.map(|one| one.0).collect();
                group(function, hangs)
            };
            let fits = |order: i32| order == 2 || links.iter().all(|(c, _)| near.z(*c) != 15);
            match (kind, order) {
                (ions::Kind::Ide, 1) if amine && fits(1) => group(Function::Aminide),
                (ions::Kind::Ide, 2) if amine => group(Function::Iminide),
                (ions::Kind::Yl, 1) if amine && fits(1) => group(Function::Aminyl),
                (ions::Kind::Yl, 2) if amine => group(Function::Iminyl),
                (ions::Kind::Ylium, 1) if amine && fits(1) => group(Function::Aminylium),
                (ions::Kind::Ylidene, 1) if links.len() == 1 && amine && fits(1) => {
                    group(Function::Aminylidene)
                }
                (ions::Kind::Ium, _) => {
                    let end = links.iter().find(|(n, order)| *order == 3 && near.z(*n) == 7 && near.end(*n));
                    if let (Some((n, _)), [_, _]) = (end, &links[..]) {
                        let (c, _) = *links.iter().find(|(c, _)| c != n)?;
                        return (near.z(c) == 6).then(|| Characteristic {
                            function: Function::Diazonium,
                            swap: Swap::default(),
                            center: atom,
                            inside: false,
                            hangs: vec![c],
                            atoms: vec![atom, *n],
                        });
                    }
                    // «-aminio» e «-iminio» si cuelga de un carbono o de un hidruro, como su amina; si no,
                    // el azano o la hidracina.
                    let several = links.iter().filter(|(_, order)| *order > 1).count() > 1;
                    let triple = links.iter().any(|(o, order)| *order > 2 && near.z(*o) != 6);
                    let other = links.iter().any(|(o, _)| !matches!(near.z(*o), 1 | 6));
                    let chained = links.iter().any(|(o, _)| near.z(*o) == 7 && !near.ring(*o));
                    let held = links.iter().any(|(o, order)| *order < 3 && holds(*o))
                        && links.iter().all(|(o, _)| beside(*o));
                    // Lo que sería un imidato o un haluro de imidoílo con un hidrón de más no tiene sufijo:
                    // «(1-hidroxietilideno)di(metil)azanio» (P-73.1.2.1).
                    let acid = links.iter().any(|(c, order)| *order == 2 && near.imidate(*c, atom));
                    let skeleton = acid || other && !several && !triple && (chained || !held);
                    skeleton.then(|| skeletal(of, atom))
                }
                // «Metilazanodiuro» y los demás van sobre el azano.
                _ => Some(skeletal(of, atom)),
            }
        }
        // «Dimetilaminóxido»: el O⁻ de una amina no es de ningún sufijo (P-72.2.2.2.2).
        8 if of == Function::Anion && !near.ring(atom) && kind == ions::Kind::Ide => {
            let [(n, 1)] = links[..] else { return None };
            let amine = near.plain_nitrogen(n)
                && near.links(n).iter().all(|(o, _)| *o == atom || near.z(*o) == 6)
                && !near.links(n).iter().any(|(o, _)| near.gives_amide(*o, n) || near.multiple(*o));
            amine.then(|| skeletal(of, atom))
        }
        // El O⁻ y el S⁻ son de su ácido o de su alcohol.
        16 | 34 | 52 if of == Function::Anion && !near.ring(atom) && kind == ions::Kind::Ide => None,
        _ => Some(skeletal(of, atom)),
    }
}

fn carbon(near: &Near, c: usize) -> Vec<Characteristic> {
    let links = near.links(c);
    if near.ring(c) {
        return links.iter().filter_map(|(x, order)| doubled(near, c, *x, *order)).collect();
    }
    if let Some((n, _)) = links.iter().find(|(n, order)| *order == 3 && near.z(*n) == 7 && near.end(*n)) {
        let hangs: Vec<usize> = links.iter().map(|(other, _)| *other).filter(|other| other != n).collect();
        if let Some(group) = hangs.first().and_then(|one| near.cyanic(c, *n, *one)) {
            return vec![group];
        }
        // «Hidracinacarbonitrilo», «silanocarbonitrilo»: también de otro hidruro.
        let good = hangs.iter().all(|other| {
            near.z(*other) == 6
                || near.ring(*other)
                || near.z(*other) == 1
                || near.hydride(*other, c)
                || near.chalcogens(*other, c)
        });
        let atoms = vec![c, *n];
        return Vec::from_iter(good.then_some(Characteristic {
            function: Function::Nitrile,
            swap: Swap::default(),
            center: c,
            inside: true,
            hangs,
            atoms,
        }));
    }
    if let Some((n, _)) = links.iter().find(|(n, order)| *order == 3 && near.z(*n) == 7) {
        let hangs: Vec<usize> = links.iter().map(|one| one.0).filter(|other| other != n).collect();
        let good = hangs.iter().all(|other| near.z(*other) == 6 || near.ring(*other));
        let far: Vec<usize> = near.links(*n).iter().map(|one| one.0).filter(|other| *other != c).collect();
        let cation = near.charged(*n, 1)
            && ions::center(near.m, *n).is_some_and(|one| one.kind == ions::Kind::Ium)
            && near.links(*n).iter().all(|(_, order)| matches!(order, 1 | 3));
        let (function, more) = match far[..] {
            _ if !good || !cation => return Vec::new(),
            [x] if matches!(near.z(x), 8 | 16 | 34) && near.charged(x, -1) && near.links(x).len() == 1 => {
                (Function::NitrileOxide, Some(x))
            }
            [] => (Function::Nitrilium, None),
            [x] if near.z(x) == 6 => (Function::Nitrilium, None),
            _ => return Vec::new(),
        };
        let atoms = [c, *n].into_iter().chain(more).collect();
        let swap = Swap::default();
        return vec![Characteristic { function, swap, center: c, inside: true, hangs, atoms }];
    }
    let doubles: Vec<usize> =
        links.iter().filter(|(x, order)| *order == 2 && near.z(*x) != 6).map(|(x, _)| *x).collect();
    // «Diciclohexilmetanodiimina»: las dos iminas del mismo carbono (P-62.3.1.3).
    if let ([one, two], 2) = (&doubles[..], links.len()) {
        let imine = |n: usize| {
            let far = near.links(n).into_iter().find(|(o, _)| *o != c);
            near.z(n) == 7
                && !near.ring(n)
                && near.charged(n, 0)
                && !near.m.atom(n).radical
                && far.is_none_or(|(o, order)| {
                    order == 1 && (near.z(o) == 6 || near.ring(o)) && !near.is_acyl(o)
                })
        };
        if imine(*one) && imine(*two) {
            let swap = Swap::default();
            let of = |n: usize| Characteristic {
                function: Function::Imine,
                swap,
                center: n,
                inside: false,
                hangs: vec![c],
                atoms: vec![n],
            };
            return vec![of(*one), of(*two)];
        }
    }
    let [x] = doubles[..] else { return Vec::new() };
    // Lo que cuelga: los heteroátomos que no son de un anillo hacen la función; lo demás, esqueleto.
    // Un nitrógeno con otro al lado y un calcógeno son del grupo; un silicio es de quien lo lleva.
    let hetero =
        |atom: usize| matches!(near.z(atom), 7 | 8 | 16 | 34 | 52 | 9 | 17 | 35 | 53) && !near.ring(atom);
    let (mut hets, mut rest): (Vec<usize>, Vec<usize>) =
        links.iter().map(|(other, _)| *other).filter(|other| *other != x).partition(|other| hetero(*other));
    // El de una amida cargada se ve desde su nitrógeno.
    if hets.iter().any(|n| !near.amidic(*n).is_empty()) {
        return Vec::new();
    }
    // Un iminio: su nitrógeno cargado no es de ningún ácido.
    let amines = hets.len() == 2 && rest.is_empty() && hets.iter().all(|n| near.plain_nitrogen(*n));
    let hydrazine = hets.iter().any(|n| near.hydrazine(*n, c).is_some());
    let onium = near.z(x) == 7
        && !near.ring(x)
        && ions::center(near.m, x).is_some_and(|one| one.kind == ions::Kind::Ium)
        && near.links(x).iter().all(|(o, order)| *o == c || (near.z(*o) == 6 && *order == 1));
    if amines && onium && !hydrazine {
        let atoms = vec![c, x, hets[0], hets[1]];
        let (function, swap) = (Function::Guanidinium, Swap { double: Doubled::Imido, ..Swap::default() });
        return vec![Characteristic { function, swap, center: c, inside: true, hangs: rest, atoms }];
    }
    if onium && !hydrazine && rest.is_empty() && hets.len() == 2 {
        // «O-Feniluronio», «S-metiltiouronio»: de un nitrógeno y un calcógeno.
        let closes = |one: usize| match near.closing(one, c) {
            Some((Function::Acid | Function::Ester, joined, _)) => Some(joined),
            _ => None,
        };
        let joined = match (near.plain_nitrogen(hets[0]), near.plain_nitrogen(hets[1])) {
            (true, false) => closes(hets[1]),
            (false, true) => closes(hets[0]),
            _ => None,
        };
        if let Some(single) = joined.filter(|one| *one != Joined::Peroxy) {
            let atoms = vec![c, x, hets[0], hets[1]];
            let swap = Swap { double: Doubled::Imido, single, ..Swap::default() };
            let function = Function::Uronium;
            return vec![Characteristic { function, swap, center: c, inside: true, hangs: rest, atoms }];
        }
    }
    if onium && near.imidate(c, x) {
        return Vec::new();
    }
    let Some(double) = near.doubled(x) else { return doubled(near, c, x, 2).into_iter().collect() };
    // Un cianuro de acilo: su carbono hace de halógeno (P-65.5.2).
    if hets.is_empty() && matches!(double, Doubled::Oxygen | Doubled::Sulfur | Doubled::Selenium) {
        if let Some(at) = rest.iter().position(|one| near.pseudohalogen(*one, c)) {
            hets.push(rest.remove(at));
        }
    }
    // «Hidracinacarboxamida»: con otro grupo al lado, la hidracina es el esqueleto (P-68.3.1.2.4).
    let body = if let ([one, two], true) = (&hets[..], rest.is_empty()) {
        let plain = |n: &usize| near.plain_nitrogen(*n) && near.hydrazine(*n, c).is_some();
        let twin = |n: &usize| plain(n) || (near.z(*n) == 7 && !near.azo(*n) && near.hydride(*n, c));
        let body = match (twin(one), twin(two)) {
            (true, true) => Some(near.fuller(*one, *two, c)),
            (true, false) => Some(*one),
            (false, true) => Some(*two),
            _ => None,
        };
        let other = body.map(|body| if body == *one { *two } else { *one });
        let closes = |one: usize| match near.closing(one, c) {
            Some((function, single, _)) => function != Function::Anhydride && single != Joined::Peroxy,
            None => near.halogen(one) || near.pseudohalogen(one, c),
        };
        body.filter(|_| other.is_some_and(closes))
    } else {
        None
    };
    if let Some(body) = body {
        hets.retain(|one| *one != body);
        rest.push(body);
    }
    let make = |function, single: Joined, others: &[usize]| {
        let mut atoms = vec![c, x];
        atoms.extend(near.hydrazine(x, c).filter(|_| double == Doubled::Hydrazono));
        atoms.extend(others);
        let swap = Swap { double, single, ..Swap::default() };
        Vec::from([Characteristic { function, swap, center: c, inside: true, hangs: rest.clone(), atoms }])
    };
    if hets.is_empty() {
        let single = links.iter().all(|(other, order)| *other == x || *order == 1);
        let chalcogen = !matches!(double, Doubled::Imido | Doubled::Hydrazono);
        if chalcogen && rest.len() < 2 && single {
            return make(Function::Aldehyde, Joined::Oxygen, &[]);
        }
        return doubled(near, c, x, 2).into_iter().collect();
    }
    if let ([one], true) = (&hets[..], rest.len() < 2) {
        let one = *one;
        if near.pseudohalogen(one, c) || near.halogen(one) {
            return make(Function::AcylHalide, Joined::Oxygen, &[one]);
        }
        let chalcogen = !matches!(double, Doubled::Imido | Doubled::Hydrazono);
        // Lo que no es ninguna clase de ácido es una «cetona»: P-64.3.
        let Some((function, single, more)) = near.closing(one, c) else {
            return doubled(near, c, x, 2).filter(|_| chalcogen).into_iter().collect();
        };
        if function == Function::Anhydride && !chalcogen {
            return Vec::new();
        }
        // Los dos lados y lo que los une: el grupo es el mismo visto desde el otro.
        let atoms = if function == Function::Anhydride { &more[..more.len() - 1] } else { &more[..] };
        return make(function, single, atoms);
    }
    let ([one, two], true) = (&hets[..], rest.is_empty()) else { return Vec::new() };
    let nitrogens = hets.iter().filter(|n| near.amide_nitrogen(**n, c)).count();
    let halogens = hets.iter().filter(|one| near.halogen(**one) || near.pseudohalogen(**one, c)).count();
    let closings: Vec<(Function, Joined, Vec<usize>)> = [*one, *two]
        .iter()
        .filter(|o| matches!(near.z(**o), 8 | 16 | 34 | 52))
        .filter_map(|o| near.closing(*o, c))
        .collect();
    if nitrogens + halogens + closings.len() != 2
        || closings.iter().any(|(f, _, _)| *f == Function::Anhydride)
    {
        return Vec::new();
    }
    let peroxy = closings.iter().any(|(_, single, _)| *single == Joined::Peroxy);
    let has = |function| closings.iter().any(|(f, _, _)| *f == function);
    if peroxy || double == Doubled::Hydrazono || has(Function::Carboxylate) {
        return Vec::new();
    }
    let imido = double == Doubled::Imido;
    let function = match (nitrogens, halogens) {
        _ if has(Function::Acid) => Function::CarbonicAcid,
        _ if has(Function::Ester) => Function::CarbonicEster,
        (_, 1 | 2) => Function::CarbonicHalide,
        (2, 0) if imido => Function::Guanidine,
        (2, 0) => Function::Urea,
        _ => return Vec::new(),
    };
    make(function, Joined::Oxygen, &hets)
}

/// Un doble enlace del esqueleto hacia un heteroátomo: «ona», «tiona», «imina».
fn doubled(near: &Near, c: usize, x: usize, order: i32) -> Option<Characteristic> {
    if order != 2 || near.ring(x) {
        return None;
    }
    let only_sigma = near.links(x).iter().filter(|(_, order)| *order > 1).count() == 1;
    let (function, double) = match near.z(x) {
        8 | 16 | 34 | 52 if near.end(x) => (Function::Ketone, near.doubled(x)?),
        // Una hidrazona es una hidracina con un ilideno (P-68.3.1.2.2).
        7 if near.charged(x, 0) && only_sigma && near.hydrazine(x, c).is_none() => {
            (Function::Imine, Doubled::Oxygen)
        }
        7 if near.charged(x, 1) && only_sigma && near.links(x).iter().all(|(o, _)| near.z(*o) == 6) => {
            (Function::Iminium, Doubled::Oxygen)
        }
        _ => return None,
    };
    let swap = Swap { double, ..Swap::default() };
    Some(Characteristic { function, swap, center: x, inside: false, hangs: vec![c], atoms: vec![x] })
}

/// Los sulfónicos y los sulfínicos, sus análogos de selenio y telurio, y lo que deriva de ellos.
fn sulfur(near: &Near, s: usize) -> Option<Characteristic> {
    let links = near.links(s);
    let doubles: Vec<usize> = links.iter().filter(|(_, order)| *order == 2).map(|(o, _)| *o).collect();
    let single: Vec<usize> = links.iter().filter(|(_, order)| *order == 1).map(|(o, _)| *o).collect();
    let ([a, b], 1 | 2, true) = (&single[..], doubles.len(), near.charged(s, 0)) else { return None };
    if links.len() != 2 + doubles.len() {
        return None;
    }
    let holds = |atom: usize| near.z(atom) == 6 || near.ring(atom);
    let (root, one) = match (holds(*a), holds(*b)) {
        (true, false) => (*a, *b),
        (false, true) => (*b, *a),
        (true, true) => return None,
        // «Ácido hidracinosulfónico», «ácido silanosulfónico»: el esqueleto es otro hidruro (P-66.3.2.1).
        // «Ácido trisulfanodisulfónico», «ácido metildisulfanosulfónico» (P-68.4.1.1).
        _ => match (
            near.hydride(*a, s) || near.chalcogens(*a, s),
            near.hydride(*b, s) || near.chalcogens(*b, s),
        ) {
            (true, false) => (*a, *b),
            (false, true) => (*b, *a),
            // «Hidracinosulfonohidracida», como la hidracinacarbohidracida.
            (true, true) if near.hydrazine(*a, s).is_some() && near.hydrazine(*b, s).is_some() => {
                let root = near.fuller(*a, *b, s);
                (root, if root == *a { *b } else { *a })
            }
            _ => return None,
        },
    };
    let mut kinds: Vec<(Doubled, usize)> =
        doubles.iter().map(|x| near.doubled(*x).map(|kind| (kind, *x))).collect::<Option<_>>()?;
    kinds.sort();
    let (function, single, more) = if near.pseudohalogen(one, s) || near.halogen(one) {
        (Function::AcylHalide, Joined::Oxygen, vec![one])
    } else {
        near.closing(one, s)?
    };
    // Con un carboxílico al otro lado, el grupo ya se ha visto desde él.
    if function == Function::Anhydride && near.z(more[more.len() - 1]) == 6 {
        return None;
    }
    let more = if function == Function::Anhydride { more[..more.len() - 1].to_vec() } else { more };
    let family = match (near.z(s), kinds.len()) {
        (16, 2) => Family::Sulfonic,
        (16, _) => Family::Sulfinic,
        (34, 2) => Family::Selenonic,
        (34, _) => Family::Seleninic,
        (_, 2) => Family::Telluronic,
        _ => Family::Tellurinic,
    };
    let mut atoms = vec![s];
    for (kind, x) in &kinds {
        atoms.push(*x);
        atoms.extend(near.hydrazine(*x, s).filter(|_| *kind == Doubled::Hydrazono));
    }
    atoms.extend(more);
    let swap = Swap { family, double: kinds[0].0, second: kinds.get(1).map(|one| one.0), single };
    Some(Characteristic { function, swap, center: s, inside: false, hangs: vec![root], atoms })
}

/// «Etenosulfinilio», «metanosulfonilio»: el acilo de un sulfínico o de un sulfónico (P-73.2.3.1).
fn sulfinylium(near: &Near, s: usize) -> Option<Characteristic> {
    let (doubles, rest): (Vec<_>, Vec<_>) = near.links(s).into_iter().partition(|one| one.1 == 2);
    let [(root, 1)] = rest[..] else { return None };
    if !near.charged(s, 1)
        || !matches!(doubles.len(), 1 | 2)
        || !(near.z(root) == 6 || near.ring(root))
        || near.hydrogens(s) > 0
    {
        return None;
    }
    let mut kinds: Vec<(Doubled, usize)> =
        doubles.iter().map(|(x, _)| near.doubled(*x).map(|kind| (kind, *x))).collect::<Option<_>>()?;
    kinds.sort();
    if kinds.iter().any(|one| matches!(one.0, Doubled::Imido | Doubled::Hydrazono)) {
        return None;
    }
    let family = match (near.z(s), kinds.len()) {
        (16, 2) => Family::Sulfonic,
        (16, _) => Family::Sulfinic,
        (34, 2) => Family::Selenonic,
        (34, _) => Family::Seleninic,
        (_, 2) => Family::Telluronic,
        _ => Family::Tellurinic,
    };
    let swap = Swap { family, double: kinds[0].0, second: kinds.get(1).map(|one| one.0), ..Swap::default() };
    let atoms = std::iter::once(s).chain(kinds.iter().map(|one| one.1)).collect();
    Some(Characteristic {
        function: Function::Acylium,
        swap,
        center: s,
        inside: false,
        hangs: vec![root],
        atoms,
    })
}

/// «Dimetilfosfinoílio»: un fósforo, un arsénico o un antimonio con su =O, su carga y dos carbonos.
fn phosphorylium(near: &Near, p: usize) -> Option<Characteristic> {
    let (doubles, rest): (Vec<_>, Vec<_>) = near.links(p).into_iter().partition(|one| one.1 == 2);
    let [(x, _)] = doubles[..] else { return None };
    let good = matches!(near.z(p), 15 | 33 | 51)
        && near.charged(p, 1)
        && matches!(near.doubled(x), Some(Doubled::Oxygen | Doubled::Sulfur | Doubled::Selenium))
        && rest.iter().all(|(r, order)| *order == 1 && (near.z(*r) == 6 || near.ring(*r)))
        && rest.len() as i32 + near.hydrogens(p) == 2;
    let swap = Swap { double: near.doubled(x).unwrap_or_default(), ..Swap::default() };
    let atoms = vec![p, x];
    let function = Function::OxoAcylium;
    good.then_some(Characteristic { function, swap, center: p, inside: false, hangs: Vec::new(), atoms })
}

/// Un oxoácido de un solo átomo que no es carbono, por lo que lo rodea.
#[derive(Clone, Debug, Default)]
pub struct Oxo {
    pub center: usize,
    /// Los dobles, en el orden de sus infijos.
    pub doubles: Vec<(Doubled, usize, Option<usize>)>,
    /// Los `–O–` y los suyos, con lo que llevan detrás si es un éster.
    pub chalcogens: Vec<(usize, Joined, Option<usize>)>,
    pub halides: Vec<usize>,
    pub amines: Vec<usize>,
    pub hydrazines: Vec<usize>,
    /// Los carbonos y los átomos de hidruro: sustituyentes, no parte del grupo.
    pub bodies: Vec<usize>,
    /// El que va con un doble, que ocupa dos sitios: «ácido metilidenazínico» (P-67.1.6).
    pub ylidene: bool,
    pub hydrogens: usize,
}

impl Oxo {
    /// Cuántos de los sitios del centro son de un sustituyente o de un hidrógeno suyo.
    pub fn own(&self) -> usize {
        self.bodies.len() + usize::from(self.ylidene) + self.hydrogens
    }
}

/// Lo que rodea al átomo central de un oxoácido, sin mirar los vecinos de `inside`. Nada, si lleva algo
/// que no es de un oxoácido.
fn around(near: &Near, center: usize, inside: &[usize]) -> Option<Oxo> {
    // El N(V) se dibuja con cargas: «[NH+](O)(O)[O-]».
    let oxide = near.nitrogen_oxide(center);
    if near.ring(center) || !(near.charged(center, 0) || oxide.is_some()) {
        return None;
    }
    let mut cyanates = false;
    let mut oxo = Oxo { center, hydrogens: near.hydrogens(center) as usize, ..Oxo::default() };
    for (atom, order) in near.links(center).into_iter().filter(|one| !inside.contains(&one.0)) {
        if oxide == Some(atom) {
            oxo.doubles.push((Doubled::Oxygen, atom, None));
            continue;
        }
        match order {
            2 if near.z(center) == 7 && near.z(atom) == 6 && !oxo.ylidene => {
                oxo.ylidene = true;
                oxo.bodies.push(atom);
                continue;
            }
            2 => {
                let double = near.doubled(atom)?;
                oxo.doubles.push((double, atom, near.hydrazine(atom, center)));
                continue;
            }
            1 => {}
            _ => return None,
        }
        if near.ring(atom) || matches!(near.z(atom), 6 | 14 | 32 | 50) && !near.pseudohalogen(atom, center) {
            oxo.bodies.push(atom);
        } else if near.halogen(atom) || near.pseudohalogen(atom, center) {
            oxo.halides.push(atom);
        } else {
            match near.closing(atom, center)? {
                (Function::Amide, _, _) => oxo.amines.push(atom),
                (Function::Hydrazide, _, _) => oxo.hydrazines.push(atom),
                (Function::Acid | Function::Carboxylate, joined, _) if joined != Joined::Peroxy => {
                    oxo.chalcogens.push((atom, joined, None));
                }
                // Un cianato es un anhídrido, salvo si hay un ácido, que manda (P-67.1.2.4.1.3).
                (Function::Ester, _, _) if near.beyond(atom, center).is_some_and(|far| near.nitrile(far)) => {
                    oxo.halides.push(atom);
                    cyanates = true;
                }
                (Function::Ester, joined, _) if joined != Joined::Peroxy => {
                    oxo.chalcogens.push((atom, joined, near.beyond(atom, center)));
                }
                _ => return None,
            }
        }
    }
    if cyanates && !oxo.chalcogens.iter().any(|one| one.2.is_none()) {
        return None;
    }
    oxo.doubles.sort();
    Some(oxo)
}

/// Lo que rodea al átomo central de un oxoácido de P-67.1.1, o nada si no lo es.
pub fn oxo_parts(m: &Molecule, center: usize) -> Option<Oxo> {
    let oxo = around(&Near { m, second: &[] }, center, &[])?;
    let singles = oxo.chalcogens.len() + oxo.halides.len() + oxo.amines.len() + oxo.hydrazines.len();
    let bodies = oxo.own();
    // De un solo «–OH» y sin «=O» es una hidroxilamina (P-68.3.1.1.1); con más de un oxígeno suelto y nada
    // más, un nitro.
    let nitrogen = || {
        let sulfurs = oxo.doubles.iter().all(|one| one.0 == Doubled::Oxygen);
        let only = singles == oxo.chalcogens.len() && singles + bodies == 3;
        sulfurs && only && singles > usize::from(oxo.doubles.is_empty()) && oxo.doubles.len() < 2
    };
    let good = match m.atom(center).z {
        7 => nitrogen(),
        15 | 33 | 51 => oxo.doubles.len() < 2 && singles + bodies == 3 && bodies < 3,
        // Un azufre con carbono es un sulfónico, que es un sufijo.
        16 | 34 | 52 => matches!(oxo.doubles.len(), 1 | 2) && singles == 2 && bodies == 0,
        // Los haluros y las amidas del boro y del silicio son sustitutivos (P-67.1.2.5.2).
        5 => oxo.doubles.is_empty() && singles + bodies == 3 && !oxo.chalcogens.is_empty(),
        14 => oxo.doubles.is_empty() && oxo.chalcogens.len() == 4,
        _ => false,
    };
    good.then_some(oxo)
}

/// Un nitro o un nitroso que es de un éster o de una amida: nitratos, nitritos, nitramidas y amidas
/// nitrosas (P-67.1.2.6.3). Devuelve sus oxígenos y el átomo que lo une al resto.
pub fn nitric(m: &Molecule, n: usize) -> Option<(Vec<usize>, usize)> {
    let near = Near { m, second: &[] };
    if near.z(n) != 7 || near.ring(n) {
        return None;
    }
    let links = near.links(n);
    let oxygens: Vec<usize> = links
        .iter()
        .map(|(o, _)| *o)
        .filter(|o| near.z(*o) == 8 && near.links(*o).len() == 1 && near.hydrogens(*o) == 0)
        .collect();
    let rest: Vec<(usize, i32)> = links.iter().filter(|(o, _)| !oxygens.contains(o)).copied().collect();
    let [(y, 1)] = rest[..] else { return None };
    let charge: i32 = oxygens.iter().map(|o| near.m.atom(*o).charge).sum::<i32>() + near.m.atom(n).charge;
    let good = match oxygens.len() {
        1 => near.charged(n, 0) && near.charged(oxygens[0], 0),
        2 => charge == 0,
        _ => false,
    };
    (good && !near.ring(y)).then_some((oxygens, y))
}

fn nitrogen_acid(near: &Near, n: usize) -> Option<Characteristic> {
    let (oxygens, y) = nitric(near.m, n)?;
    let function = match near.closing(y, n)? {
        (Function::Ester, Joined::Oxygen, _) => Function::OxoEster,
        (Function::Amide, _, _) => Function::OxoAmide,
        _ => return None,
    };
    let atoms = [&[n, y][..], &oxygens].concat();
    let swap = Swap::default();
    Some(Characteristic { function, swap, center: n, inside: false, hangs: Vec::new(), atoms })
}

fn own_parent(near: &Near, center: usize) -> Option<Characteristic> {
    if near.z(center) == 7 {
        if let Some(acid) = nitrogen_acid(near, center) {
            return Some(acid);
        }
    }
    if let Some(acid) = polyacids::polyacid(near.m, center) {
        return polyacids::own_parent(near, center, &acid);
    }
    let oxo = oxo_parts(near.m, center)?;
    let has = |charge: i32| {
        oxo.chalcogens.iter().any(|(atom, _, far)| far.is_none() && near.m.atom(*atom).charge == charge)
    };
    let function = if has(-1) {
        Function::OxoAnion
    } else if has(0) {
        Function::OxoAcid
    } else if !oxo.chalcogens.is_empty() {
        Function::OxoEster
    } else if !oxo.halides.is_empty() {
        Function::OxoHalide
    } else if !oxo.amines.is_empty() && oxo.hydrazines.is_empty() {
        Function::OxoAmide
    } else {
        return None;
    };
    // Las hidracidas mezcladas con lo demás no tienen aquí palabra.
    if !oxo.hydrazines.is_empty() {
        return None;
    }
    let mut atoms = vec![center];
    atoms.extend(oxo.doubles.iter().map(|one| one.1));
    atoms.extend(oxo.chalcogens.iter().map(|one| one.0));
    atoms.extend(oxo.halides.iter().chain(&oxo.amines));
    let swap = Swap::default();
    Some(Characteristic { function, swap, center, inside: false, hangs: Vec::new(), atoms })
}

/// El oxígeno de un óxido de amina, si es lo único que no es carbono, hidrógeno o halógeno.
fn amine_oxygen(near: &Near, links: &[(usize, i32)]) -> Option<usize> {
    let oxido = |atom: usize| near.z(atom) == 8 && near.charged(atom, -1) && near.links(atom).len() == 1;
    let (oxygens, rest): (Vec<usize>, Vec<usize>) = links.iter().map(|one| one.0).partition(|a| oxido(*a));
    let plain = rest.iter().all(|other| matches!(near.z(*other), 1 | 6 | 9 | 17 | 35 | 53));
    match oxygens[..] {
        [oxygen] if plain => Some(oxygen),
        _ => None,
    }
}

/// El óxido de una imina, o el de un nitrógeno de un anillo o de un diaceno.
fn oxide(near: &Near, n: usize) -> Option<Characteristic> {
    if near.z(n) != 7 || !near.charged(n, 1) {
        return None;
    }
    let links = near.links(n);
    let oxido = |atom: usize| near.z(atom) == 8 && near.charged(atom, -1) && near.links(atom).len() == 1;
    let oxygen = links.iter().find(|(o, order)| *order == 1 && oxido(*o))?.0;
    let rest: Vec<(usize, i32)> = links.iter().copied().filter(|one| one.0 != oxygen).collect();
    if rest.iter().any(|(o, _)| !near.charged(*o, 0) || near.z(*o) == 8 && !near.ring(n)) {
        return None;
    }
    let make = |function, hangs, atoms| {
        let swap = Swap::default();
        Some(Characteristic { function, swap, center: n, inside: false, hangs, atoms })
    };
    if near.ring(n) {
        return make(Function::SkeletalOxide, vec![n], vec![oxygen]);
    }
    let double = rest.iter().find(|one| one.1 == 2)?.0;
    let [other] = rest.iter().filter(|one| one.0 != double).collect::<Vec<_>>()[..] else { return None };
    if near.z(other.0) != 6 {
        return None;
    }
    match near.z(double) {
        6 => make(Function::ImineOxide, vec![double], vec![n, oxygen]),
        7 if !near.ring(double) => make(Function::SkeletalOxide, vec![n], vec![oxygen]),
        _ => None,
    }
}

/// Los que son un solo heteroátomo colgando del esqueleto.
fn lone(near: &Near, atom: usize) -> Option<Characteristic> {
    let links = near.links(atom);
    let single = links.iter().all(|(_, order)| *order == 1);
    let charge = near.m.atom(atom).charge;
    if !single || near.open(atom) {
        return None;
    }
    // De un carbono, o de cualquier átomo neutro de un anillo: «piperidin-1-ol», «-1-amina».
    // O de un hidruro de los grupos 13 y 14: «trimetilsilanol», «silanamina» (P-68.2.5).
    let holds = |other: usize| {
        matches!(near.z(other), 5 | 6 | 13 | 14 | 31 | 32 | 49 | 50 | 81 | 82)
            || (near.ring(other) && near.charged(other, 0))
            || near.halane(other)
            || (matches!(near.z(atom), 8 | 16 | 34 | 52) && near.sulfane(other, atom))
    };
    let mut atoms = vec![atom];
    let joined = near.joined(atom);
    let mut double = Doubled::Oxygen;
    let (function, single) = match (near.z(atom), charge, &links[..]) {
        (8 | 16 | 34 | 52, 0, [_]) if near.hydrogens(atom) == 1 => (Function::Alcohol, joined?),
        (8 | 16 | 34 | 52, -1, [_]) => (Function::Olate, joined?),
        // «Peroxol» y sus análogos, «ditioperoxol», «SO-tioperoxol» (P-63.4.2). Lo que hay en cada sitio
        // se guarda como si fuera un doble, el de dentro, y un sencillo, el de fuera.
        (8 | 16 | 34 | 52, 0, [(a, _), (b, _)]) => {
            let end = |far: &usize| {
                if near.peroxolate(*far) == Some(atom) {
                    return true;
                }
                near.joined(*far).is_some()
                    && near.charged(*far, 0)
                    && near.links(*far).len() == 1
                    && near.hydrogens(*far) == 1
            };
            let far = [*a, *b].into_iter().find(end)?;
            atoms.push(far);
            double = match joined? {
                Joined::Sulfur => Doubled::Sulfur,
                Joined::Selenium => Doubled::Selenium,
                Joined::Tellurium => Doubled::Tellurium,
                _ => Doubled::Oxygen,
            };
            let charged = near.peroxolate(far).is_some();
            (if charged { Function::Peroxolate } else { Function::Peroxol }, near.joined(far)?)
        }
        // Con otro nitrógeno al lado es una hidracina, que es un hidruro por sí misma (P-68.3).
        (7, 0, _) if !links.iter().any(|(o, _)| near.second_nitrogen(*o) || near.azo(*o)) => {
            (Function::Amine, Joined::Oxygen)
        }
        (7, 1, _) if amine_oxygen(near, &links).is_some() => {
            atoms.extend(amine_oxygen(near, &links));
            (Function::AmineOxide, Joined::Oxygen)
        }
        (7, 1, _) if !links.iter().any(|(o, _)| near.z(*o) == 7 && !near.ring(*o)) => {
            (Function::Aminium, Joined::Oxygen)
        }
        _ => return None,
    };
    // Una cianamida o un cianato no son una amina ni un alcohol de su carbono.
    let hangs: Vec<usize> = links
        .iter()
        .map(|(other, _)| *other)
        .filter(|other| holds(*other))
        .filter(|c| !near.links(*c).iter().any(|(n, order)| *order == 3 && near.z(*n) == 7))
        .collect();
    let swap = Swap { single, double, ..Swap::default() };
    (!hangs.is_empty()).then_some(Characteristic {
        function,
        swap,
        center: atom,
        inside: false,
        hangs,
        atoms,
    })
}

/// Lo que pone `x` en el sitio de un «=O», y el nitrógeno que trae detrás si es una hidrazona.
pub fn doubled_by(m: &Molecule, x: usize, from: usize) -> Option<(Doubled, Option<usize>)> {
    let near = Near { m, second: &[] };
    let double = near.doubled(x)?;
    Some((double, near.hydrazine(x, from).filter(|_| double == Doubled::Hydrazono)))
}

/// Qué hace de un ácido lo que ocupa el sitio de su «–OH», con sus átomos.
pub fn closed_by(m: &Molecule, y: usize, from: usize) -> Option<(Function, Joined, Vec<usize>)> {
    Near { m, second: &[] }.closing(y, from)
}

/// Si este grupo hace de halógeno en un haluro de ácido.
pub fn is_halide(m: &Molecule, one: usize, from: usize) -> bool {
    let near = Near { m, second: &[] };
    near.halogen(one) || near.pseudohalogen(one, from)
}

/// Los sistemas de anillos con los que comparten un átomo espiránico: para un nombre son uno solo.
pub fn ring_systems(m: &Molecule) -> Vec<Candidate> {
    let mut out: Vec<Candidate> = Vec::new();
    for system in &m.rings().systems {
        let mut one = Candidate { atoms: system.atoms.clone(), ring: true, rings: system.rings.len() };
        let (joined, apart): (Vec<_>, Vec<_>) =
            out.into_iter().partition(|other| other.atoms.iter().any(|atom| one.atoms.contains(atom)));
        for other in joined {
            one.rings += other.rings;
            one.atoms.extend(other.atoms);
        }
        one.atoms.sort_unstable();
        one.atoms.dedup();
        out = apart;
        out.push(one);
    }
    out
}

/// La función principal: la de clase más antigua que alguna estructura puede llevar, y sus grupos.
pub fn principal(found: &[Characteristic]) -> Vec<Characteristic> {
    let order = |group: &Characteristic| (group.function.class(), group.swap.rank());
    let Some(first) = found.iter().min_by_key(|group| order(group)) else { return Vec::new() };
    let number = first.function.class().number;
    if matches!(number, 1 | 4 | 6) {
        // Los centros del esqueleto y los sufijos de la misma clase cuentan juntos (P-72.7, P-73.7).
        let peers = || found.iter().filter(|one| one.function.class().number == number);
        let centers: Vec<Characteristic> = peers().filter(|one| one.function.is_center()).cloned().collect();
        if !centers.is_empty() {
            let suffix = peers().filter(|one| !one.function.is_center()).min_by_key(|one| order(one));
            let Some(suffix) = suffix else { return centers };
            let like = |one: &&Characteristic| one.function == suffix.function && one.swap == suffix.swap;
            let suffixes = peers().filter(like).cloned();
            return if suffix.function.is_carbonic() {
                suffixes.collect()
            } else {
                centers.into_iter().chain(suffixes).collect()
            };
        }
    }
    let same = |group: &&Characteristic| group.function == first.function && group.swap == first.swap;
    found.iter().filter(same).cloned().collect()
}

/// Los carbonos que pueden ser de una cadena: fuera de los anillos, y sin el de un ácido o un nitrilo
/// que no mande, porque su prefijo —«carboxi», «ciano»— se lo lleva entero.
pub fn chain_carbons(m: &Molecule, found: &[Characteristic], principal: &[Characteristic]) -> Vec<bool> {
    let mut free: Vec<bool> =
        (0..m.atom_count()).map(|a| m.atom(a).z == 6 && !m.rings().atom_in_ring[a]).collect();
    for group in found.iter().filter(|group| !principal.contains(group)) {
        // Los de otro átomo no tienen prefijo propio al final de una cadena: «4-oxo-4-sulfanil…».
        let plain = group.swap == Swap::default();
        if plain && matches!(group.function, Function::Acid | Function::Carboxylate | Function::Nitrile) {
            free[group.center] = false;
        }
    }
    // Tampoco el de un isocianato, que también se dice entero.
    for atom in (0..m.atom_count()).filter(|atom| m.neighbors(*atom).len() == 2) {
        let near = m.neighbors(atom);
        let nitrogen = near.iter().any(|n| m.atom(n.atom).z == 7);
        let own = |n: &usize| principal.iter().any(|group| group.hangs == [*n]);
        if nitrogen && !own(&atom) && near.iter().all(|n| m.order(n.bond) == 2 && m.atom(n.atom).z != 6) {
            free[atom] = false;
        }
    }
    free
}

/// Las estructuras que optan a progenitor.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Parents {
    /// **Todas** las que quedan empatadas: separarlas pide los localizadores y las palabras
    /// (P-44.4, P-45), y eso es del que nombra.
    pub candidates: Vec<Candidate>,
    /// Si los grupos que tienen carbono propio quedan fuera de la cadena.
    pub outside: bool,
    /// Cuántas veces lleva cada una el grupo principal.
    pub carried: usize,
    /// `false` si no se miraron todas.
    pub complete: bool,
    /// Qué regla descartó qué, en orden.
    pub stages: Vec<Stage>,
}

/// Una etapa de la elección del progenitor, con la regla que la hizo.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Stage {
    pub reference: &'static str,
    pub told: &'static str,
    pub before: usize,
    pub after: usize,
    /// Algunos de los descartados, los primeros [`SHOWN`].
    pub out: Vec<Vec<usize>>,
}

/// Aplica una criba y la apunta, si descartó algo.
fn sift(
    stages: &mut Vec<Stage>,
    all: &mut Vec<Candidate>,
    (reference, told): (&'static str, &'static str),
    how: impl FnOnce(&mut Vec<Candidate>),
) {
    let was = all.clone();
    how(all);
    if all.len() < was.len() {
        let out = was.iter().filter(|one| !all.contains(one)).take(SHOWN).map(|one| one.atoms.clone());
        stages.push(Stage { reference, told, before: was.len(), after: all.len(), out: out.collect() });
    }
}

/// Cuántas cadenas se comparan como mucho.
const MANY: usize = 20_000;

/// Los criterios de P-44 aplicados por etapas. `extra` son candidatos que quien pregunta sabe nombrar
/// como uno solo, como el bifenilo: sólo entran si llevan más grupos principales que ningún otro.
pub fn senior_parents(
    m: &Molecule,
    found: &[Characteristic],
    principal: &[Characteristic],
    extra: Vec<Candidate>,
) -> Parents {
    let inside = gather(m, found, principal, &extra, false);
    if principal.iter().filter(|group| group.inside).count() > 2 {
        // P-65.1.2.2.1: más de dos carboxilos en una cadena van todos fuera.
        let outside = gather(m, found, principal, &extra, true);
        if outside.carried > inside.carried.max(2) {
            return outside;
        }
    }
    inside
}

/// P-44.1.2 y P-44.3: el progenitor tiene el átomo más antiguo. Si lo tiene un anillo, se elige entre
/// los anillos; si lo tiene una cadena de reemplazo, entre todas las cadenas; y si no, entre las que lo
/// tienen.
fn by_class(m: &Molecule, all: &mut Vec<Candidate>) {
    let senior = |one: &Candidate| hydrides::senior_atom(m, &one.atoms);
    let Some(best) = all.iter().map(senior).min() else { return };
    let top: Vec<&Candidate> = all.iter().filter(|one| senior(one) == best).collect();
    if top.iter().any(|one| one.ring) {
        all.retain(|one| one.ring);
        return;
    }
    let replaced = top.iter().any(|one| hydrides::kind(m, &one.atoms) == hydrides::Kind::Replaced);
    all.retain(|one| !one.ring && (replaced || senior(one) == best));
    let most = all.iter().map(|one| hydrides::length_order(m, &one.atoms)).max();
    all.retain(|one| Some(hydrides::length_order(m, &one.atoms)) == most);
}

/// Entre los que llevan los mismos centros: los de «-uro» antes que los sufijos, los de «-ilio» antes que
/// los de «-io», y luego el elemento más antiguo (P-71.7, P-72.7, P-73.7). Menor es mejor.
fn ionic_rank(
    m: &Molecule,
    principal: &[Characteristic],
    one: &Candidate,
    outside: bool,
) -> (Reverse<usize>, Reverse<usize>, Vec<usize>) {
    use ions::Kind;
    let on: Vec<&Characteristic> = principal.iter().filter(|group| group.on(m, one, outside)).collect();
    let centers = || {
        let skeletal = on.iter().filter(|group| group.function.is_center());
        skeletal.filter_map(|group| ions::center(m, group.center))
    };
    let first = centers().filter(|c| match c.kind {
        Kind::Ylium => c.lambda.is_none(),
        Kind::Ium | Kind::Ylidene | Kind::Ylidyne => false,
        _ => true,
    });
    let second = centers().filter(|c| c.kind == Kind::Uide).count();
    let mut elements: Vec<usize> = on.iter().map(|group| hydrides::senior_atom(m, &[group.center])).collect();
    elements.sort_unstable();
    (Reverse(first.count()), Reverse(second), elements)
}

fn gather(
    m: &Molecule,
    found: &[Characteristic],
    principal: &[Characteristic],
    extra: &[Candidate],
    outside: bool,
) -> Parents {
    let mut free = chain_carbons(m, found, principal);
    if outside {
        principal.iter().filter(|group| group.inside).for_each(|group| free[group.center] = false);
    }
    let count = |one: &Candidate| principal.iter().filter(|group| group.on(m, one, outside)).count();
    let mut all = ring_systems(m);
    let paths = chains(m, &|atom| free[atom]);
    let (others, whole) = hydrides::acyclic(m, found, principal);
    let complete = paths.len() < MANY && whole;
    all.extend(paths.into_iter().chain(others).map(Candidate::chain));
    // P-44.1.1: el que lleve más veces el grupo principal.
    let mut carried = all.iter().map(count).max().unwrap_or(0);
    let assembled = extra.iter().map(count).max().unwrap_or(0);
    if assembled > carried {
        carried = assembled;
        all = extra.to_vec();
    }
    let mut stages = Vec::new();
    let most = (Test::MostPrincipalGroups.reference(), Test::MostPrincipalGroups.told());
    sift(&mut stages, &mut all, most, |all| all.retain(|one| count(one) == carried));
    if principal.iter().any(|group| group.function.is_center()) {
        let rank = |one: &Candidate| ionic_rank(m, principal, one, outside);
        if let Some(best) = all.iter().map(rank).min() {
            let why = ("P-71.7, P-72.7, P-73.7", "lleva los centros iónicos o radicales que van antes");
            sift(&mut stages, &mut all, why, |all| all.retain(|one| rank(one) == best));
        }
    }
    if carried > 0 || principal.is_empty() {
        let why = ("P-44.1.2", "tiene el átomo de la clase más antigua, y antes si es un anillo");
        sift(&mut stages, &mut all, why, |all| by_class(m, all));
    }
    // Los localizadores se comparan después, con los nombres delante.
    let order: Vec<Test> = STRUCTURE_ORDER
        .into_iter()
        .filter(|test| !matches!(test, Test::MostPrincipalGroups | Test::LowestPrincipalLocants))
        .collect();
    let choice = choose(&Where { m, principal: &[] }, &all, &order);
    let candidates = match choice.status {
        Status::Decided => choice.winner.into_iter().collect(),
        _ => choice.tied,
    };
    stages.extend(choice.steps.into_iter().map(|step| Stage {
        reference: step.test.reference(),
        told: step.test.told(),
        before: step.before,
        after: step.after,
        out: step.out,
    }));
    Parents { candidates, outside, carried, complete, stages }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::examples::drawn;

    /// N–C–C–C–C₆H₄–C(C)–N–C–O: la molécula MAN-01, con el alcohol en una rama de un solo carbono.
    fn man_01() -> Molecule {
        let mut atoms = vec![("N", 2, 0), ("C", 2, 0), ("C", 2, 0), ("C", 2, 0)];
        atoms.extend([("C", 0, 0), ("C", 1, 0), ("C", 1, 0), ("C", 0, 0), ("C", 1, 0), ("C", 1, 0)]);
        atoms.extend([("C", 1, 0), ("C", 3, 0), ("N", 1, 0), ("C", 2, 0), ("O", 1, 0)]);
        let bonds = [
            (1, 2, 1),
            (2, 3, 1),
            (3, 4, 1),
            (4, 5, 1),
            (5, 6, 2),
            (6, 7, 1),
            (7, 8, 2),
            (8, 9, 1),
            (9, 10, 2),
            (10, 5, 1),
            (8, 11, 1),
            (11, 12, 1),
            (11, 13, 1),
            (13, 14, 1),
            (14, 15, 1),
        ];
        drawn(&atoms, &bonds)
    }

    #[test]
    fn the_alcohol_on_the_short_arm_is_the_senior_one() {
        let m = man_01();
        let found = find(&m);
        let functions: Vec<Function> = found.iter().map(|group| group.function).collect();
        assert_eq!(functions, [Function::Amine, Function::Amine, Function::Alcohol]);
        let senior = principal(&found);
        assert_eq!(senior.iter().map(|group| group.center).collect::<Vec<_>>(), [14]);
        // Y sólo un esqueleto puede llevarlo: el carbono del que cuelga, no la cadena de tres.
        let parents = senior_parents(&m, &found, &senior, Vec::new());
        assert!(parents.complete);
        assert_eq!(parents.candidates.iter().map(|one| one.atoms.clone()).collect::<Vec<_>>(), [vec![13]]);
    }

    #[test]
    fn a_lactam_is_a_ketone_of_its_ring_and_a_urea_is_its_own_parent() {
        // Pirrolidin-2-ona.
        let lactam = drawn(
            &[("N", 1, 0), ("C", 0, 0), ("C", 2, 0), ("C", 2, 0), ("C", 2, 0), ("O", 0, 0)],
            &[(1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 5, 1), (5, 1, 1), (2, 6, 2)],
        );
        let found = find(&lactam);
        assert_eq!(found.iter().map(|group| group.function).collect::<Vec<_>>(), [Function::Ketone]);
        let urea = drawn(
            &[("N", 2, 0), ("C", 0, 0), ("O", 0, 0), ("N", 1, 0), ("C", 3, 0)],
            &[(1, 2, 1), (2, 3, 2), (2, 4, 1), (4, 5, 1)],
        );
        let found = find(&urea);
        assert_eq!(found.iter().map(|group| group.function).collect::<Vec<_>>(), [Function::Urea]);
        assert!(found[0].function.is_carbonic());
    }

    #[test]
    fn a_hemiacetal_is_an_alcohol_for_a_name() {
        // Metoximetanol.
        let m =
            drawn(&[("C", 3, 0), ("O", 0, 0), ("C", 2, 0), ("O", 1, 0)], &[(1, 2, 1), (2, 3, 1), (3, 4, 1)]);
        let found = find(&m);
        assert_eq!(
            found.iter().map(|group| (group.function, group.center)).collect::<Vec<_>>(),
            [(Function::Alcohol, 3)]
        );
    }
}
