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

use crate::graph::Molecule;
use crate::priorities::{chains, choose, Candidate, Class, Status, Test, Where, STRUCTURE_ORDER};

/// Lo que puede dar sufijo, o dar nombre él solo.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Function {
    Carboxylate,
    Sulfonate,
    Olate,
    Thiolate,
    Aminium,
    Iminium,
    Acid,
    SulfonicAcid,
    Anhydride,
    Ester,
    Thioester,
    SulfonicEster,
    AcylHalide,
    SulfonylHalide,
    Amide,
    Thioamide,
    Sulfonamide,
    Amidine,
    Nitrile,
    Aldehyde,
    Ketone,
    Thioketone,
    Alcohol,
    Thiol,
    Amine,
    Imine,
    /// La familia del ácido carbónico: su carbono no lleva esqueleto y el progenitor es él mismo.
    CarbonicAcid,
    CarbonicEster,
    Urea,
    Guanidine,
    /// Los del fósforo(V) y del boro, que también son su propio progenitor.
    PhosphorusAcid,
    PhosphorusEster,
    BoronicAcid,
}

impl Function {
    /// Su clase de P-41 y su sitio dentro de ella: menor es más antigua.
    pub fn class(self) -> Class {
        let (number, within) = match self {
            Function::Carboxylate => (4, 0),
            Function::Sulfonate => (4, 2),
            Function::Olate => (4, 3),
            Function::Thiolate => (4, 4),
            Function::Aminium => (6, 0),
            Function::Iminium => (6, 1),
            Function::Acid => (7, 0),
            Function::SulfonicAcid => (7, 2),
            Function::CarbonicAcid => (7, 3),
            Function::PhosphorusAcid => (7, 4),
            Function::BoronicAcid => (7, 5),
            Function::Anhydride => (8, 0),
            Function::Ester => (9, 0),
            Function::Thioester => (9, 1),
            Function::SulfonicEster => (9, 2),
            Function::CarbonicEster => (9, 3),
            Function::PhosphorusEster => (9, 4),
            Function::AcylHalide => (10, 0),
            Function::SulfonylHalide => (10, 1),
            Function::Amide => (11, 0),
            Function::Thioamide => (11, 1),
            Function::Sulfonamide => (11, 2),
            Function::Urea => (11, 3),
            Function::Amidine => (12, 0),
            Function::Guanidine => (12, 1),
            Function::Nitrile => (14, 0),
            Function::Aldehyde => (15, 0),
            Function::Ketone => (16, 0),
            Function::Thioketone => (16, 1),
            Function::Alcohol => (17, 0),
            Function::Thiol => (17, 1),
            Function::Amine => (19, 0),
            Function::Imine => (20, 0),
        };
        Class { number, within }
    }

    /// Si el progenitor es el propio grupo, y no un hidruro que lo lleve.
    pub fn is_carbonic(self) -> bool {
        matches!(
            self,
            Function::CarbonicAcid
                | Function::CarbonicEster
                | Function::Urea
                | Function::Guanidine
                | Function::PhosphorusAcid
                | Function::PhosphorusEster
                | Function::BoronicAcid
        )
    }

    pub fn is_phosphorus(self) -> bool {
        matches!(self, Function::PhosphorusAcid | Function::PhosphorusEster)
    }
}

/// Un grupo encontrado.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Characteristic {
    pub function: Function,
    /// El átomo que lo define.
    pub center: usize,
    /// Si el centro es un carbono que puede ser del esqueleto, como en «-oico».
    pub inside: bool,
    /// Los átomos de los que puede colgar: el carbono del alcohol, el anillo de un «-carboxílico».
    pub hangs: Vec<usize>,
    /// Los átomos que cuenta el sufijo, con el centro.
    pub atoms: Vec<usize>,
}

impl Characteristic {
    /// Si este esqueleto lleva el grupo como sufijo. Una cadena puede tener dentro el carbono del
    /// grupo —ácido butanodioico— o dejarlo fuera —ácido propano-1,2,3-tricarboxílico—, pero no
    /// las dos cosas en un mismo nombre: eso lo dice `outside`.
    pub fn on(&self, one: &Candidate, outside: bool) -> bool {
        if self.inside && !one.ring && !outside {
            one.atoms.contains(&self.center)
        } else {
            self.hangs.iter().any(|atom| one.atoms.contains(atom))
        }
    }
}

struct Near<'a> {
    m: &'a Molecule,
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

    /// Sin carga ni radical, o con la carga que se pida.
    fn charged(&self, atom: usize, charge: i32) -> bool {
        self.m.atom(atom).charge == charge && !self.m.atom(atom).radical
    }

    /// Un átomo en punta y neutro.
    fn end(&self, atom: usize) -> bool {
        self.links(atom).len() == 1 && self.charged(atom, 0)
    }

    fn hydrogens(&self, atom: usize) -> i32 {
        self.m.implicit_hydrogens(atom) + self.m.isotopic_hydrogens(atom).len() as i32
    }

    /// Un nitrógeno que no es de un anillo y sólo lleva enlaces sencillos.
    fn plain_nitrogen(&self, atom: usize) -> bool {
        self.z(atom) == 7
            && !self.ring(atom)
            && self.charged(atom, 0)
            && self.links(atom).iter().all(|(_, order)| *order == 1)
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
}

/// Todos los grupos de la molécula que pueden dar sufijo, por el orden de sus centros.
pub fn find(m: &Molecule) -> Vec<Characteristic> {
    let near = Near { m };
    let mut found = Vec::new();
    for atom in (0..m.atom_count()).filter(|atom| near.z(*atom) == 6 && near.charged(*atom, 0)) {
        found.extend(carbon(&near, atom));
    }
    for atom in (0..m.atom_count()).filter(|atom| near.z(*atom) == 16) {
        if near.ring(atom) {
            // Los óxidos de un azufre de anillo son pseudocetonas: P-64.4.
            let oxygens = near.links(atom).into_iter().filter(|(x, _)| near.z(*x) == 8);
            found.extend(oxygens.filter_map(|(x, order)| doubled(&near, atom, x, order)));
        } else {
            found.extend(sulfur(&near, atom));
        }
    }
    for atom in (0..m.atom_count()).filter(|atom| matches!(near.z(*atom), 5 | 15) && !near.ring(*atom)) {
        found.extend(own_parent(&near, atom));
    }
    // Lo que ya es de otro grupo no vuelve a serlo: el N de una amida no es una amina.
    let mut taken = vec![false; m.atom_count()];
    found.iter().flat_map(|group| &group.atoms).for_each(|atom| taken[*atom] = true);
    for atom in (0..m.atom_count()).filter(|atom| !taken[*atom] && !near.ring(*atom)) {
        found.extend(lone(&near, atom));
    }
    found.sort_by_key(|group| (group.center, group.function));
    found
}

fn carbon(near: &Near, c: usize) -> Vec<Characteristic> {
    let links = near.links(c);
    if near.ring(c) {
        return links.iter().filter_map(|(x, order)| doubled(near, c, *x, *order)).collect();
    }
    if let Some((n, _)) = links.iter().find(|(n, order)| *order == 3 && near.z(*n) == 7 && near.end(*n)) {
        let hangs: Vec<usize> = links.iter().map(|(other, _)| *other).filter(|other| other != n).collect();
        let good = hangs.iter().all(|other| near.z(*other) == 6 || near.ring(*other) || near.z(*other) == 1);
        let atoms = vec![c, *n];
        return Vec::from_iter(good.then_some(Characteristic {
            function: Function::Nitrile,
            center: c,
            inside: true,
            hangs,
            atoms,
        }));
    }
    let doubles: Vec<usize> =
        links.iter().filter(|(x, order)| *order == 2 && near.z(*x) != 6).map(|(x, _)| *x).collect();
    let [x] = doubles[..] else { return Vec::new() };
    // Lo que cuelga: los heteroátomos que no son de un anillo hacen la función; lo demás, esqueleto.
    let hetero = |atom: usize| !matches!(near.z(atom), 1 | 6) && !near.ring(atom);
    let (hets, rest): (Vec<usize>, Vec<usize>) =
        links.iter().map(|(other, _)| *other).filter(|other| *other != x).partition(|other| hetero(*other));
    let make = |function, others: &[usize]| {
        let atoms = [&[c, x], others].concat();
        Vec::from([Characteristic { function, center: c, inside: true, hangs: rest.clone(), atoms }])
    };
    if hets.is_empty() {
        // Una cetena no lleva hidrógeno: es una cetona, «etenona».
        let single = links.iter().all(|(other, order)| *other == x || *order == 1);
        if near.z(x) == 8 && near.end(x) && rest.len() < 2 && single {
            return make(Function::Aldehyde, &[]);
        }
        return doubled(near, c, x, 2).into_iter().collect();
    }
    let (oxo, thio) = (near.z(x) == 8 && near.end(x), near.z(x) == 16 && near.end(x));
    let imino = near.z(x) == 7 && !near.ring(x) && near.charged(x, 0);
    if let ([one], true) = (&hets[..], rest.len() < 2) {
        let one = *one;
        let bridge = near.beyond(one, c);
        return match near.z(one) {
            8 if oxo && near.links(one).len() == 1 && near.charged(one, -1) => {
                make(Function::Carboxylate, &[one])
            }
            8 if oxo && near.end(one) => make(Function::Acid, &[one]),
            8 if oxo && bridge.is_some_and(|other| near.is_acyl(other)) => make(Function::Anhydride, &[one]),
            8 if oxo && bridge.is_some_and(|other| near.z(other) == 6) => make(Function::Ester, &[one]),
            16 if oxo && bridge.is_some_and(|other| near.z(other) == 6) => make(Function::Thioester, &[one]),
            7 if near.plain_nitrogen(one) && oxo => make(Function::Amide, &[one]),
            7 if near.plain_nitrogen(one) && thio => make(Function::Thioamide, &[one]),
            7 if near.plain_nitrogen(one) && imino => make(Function::Amidine, &[one]),
            _ if oxo && near.halogen(one) => make(Function::AcylHalide, &[one]),
            // Un N que no es de una amida —cargado, o con dobles— cuelga de una cetona o un aldehído.
            _ => Vec::new(),
        };
    }
    let ([one, two], true) = (&hets[..], rest.is_empty()) else { return Vec::new() };
    let nitrogens = hets.iter().filter(|n| near.plain_nitrogen(**n)).count();
    let ester = |o: usize, z: u8| {
        near.z(o) == z && near.beyond(o, c).is_some_and(|far| near.z(far) == 6 && !near.is_acyl(far))
    };
    let acid = |o: usize| near.z(o) == 8 && near.end(o);
    let rest: Vec<usize> = [*one, *two].into_iter().filter(|atom| !near.plain_nitrogen(*atom)).collect();
    match (nitrogens, &rest[..]) {
        (2, []) if oxo || thio => make(Function::Urea, &hets),
        (2, []) if imino => make(Function::Guanidine, &hets),
        (1, [o]) if oxo && acid(*o) => make(Function::CarbonicAcid, &hets),
        (1, [o]) if oxo && (ester(*o, 8) || ester(*o, 16)) || thio && (ester(*o, 8) || ester(*o, 16)) => {
            make(Function::CarbonicEster, &hets)
        }
        (0, [a, b]) if oxo && ester(*a, 8) && ester(*b, 8) => make(Function::CarbonicEster, &hets),
        (0, [a, b]) if oxo && [a, b].iter().all(|o| acid(**o) || ester(**o, 8)) => {
            make(Function::CarbonicAcid, &hets)
        }
        _ => Vec::new(),
    }
}

/// Un doble enlace del esqueleto hacia un heteroátomo: «ona», «tiona», «imina».
fn doubled(near: &Near, c: usize, x: usize, order: i32) -> Option<Characteristic> {
    if order != 2 || near.ring(x) {
        return None;
    }
    let only_sigma = near.links(x).iter().filter(|(_, order)| *order > 1).count() == 1;
    let function = match near.z(x) {
        8 if near.end(x) => Function::Ketone,
        16 if near.end(x) => Function::Thioketone,
        7 if near.charged(x, 0) && only_sigma => Function::Imine,
        7 if near.charged(x, 1) && only_sigma && near.links(x).iter().all(|(o, _)| near.z(*o) == 6) => {
            Function::Iminium
        }
        _ => return None,
    };
    Some(Characteristic { function, center: x, inside: false, hangs: vec![c], atoms: vec![x] })
}

fn sulfur(near: &Near, s: usize) -> Option<Characteristic> {
    let links = near.links(s);
    let oxygens: Vec<usize> = links
        .iter()
        .filter(|(o, order)| *order == 2 && near.z(*o) == 8 && near.end(*o))
        .map(|(o, _)| *o)
        .collect();
    let single: Vec<usize> =
        links.iter().filter(|(o, order)| *order == 1 && !oxygens.contains(o)).map(|(o, _)| *o).collect();
    if oxygens.len() != 2 || single.len() != 2 || links.len() != 4 || !near.charged(s, 0) {
        return None;
    }
    let (root, one) = match (near.z(single[0]), near.z(single[1])) {
        (6, z) if z != 6 => (single[0], single[1]),
        (z, 6) if z != 6 => (single[1], single[0]),
        _ => return None,
    };
    let function = match near.z(one) {
        8 if near.end(one) => Function::SulfonicAcid,
        8 if near.links(one).len() == 1 && near.charged(one, -1) => Function::Sulfonate,
        8 if near.beyond(one, s).is_some_and(|far| near.z(far) == 6 && !near.is_acyl(far)) => {
            Function::SulfonicEster
        }
        // Si además lleva un acilo, la amida del ácido carboxílico es más antigua, y es la suya.
        7 if near.plain_nitrogen(one)
            && !near.links(one).iter().any(|(far, _)| near.z(*far) == 6 && takes(near, *far)) =>
        {
            Function::Sulfonamide
        }
        _ if near.halogen(one) => Function::SulfonylHalide,
        _ => return None,
    };
    let atoms = [&[s, one][..], &oxygens].concat();
    Some(Characteristic { function, center: s, inside: false, hangs: vec![root], atoms })
}

/// Los oxoácidos del fósforo(V) y los ácidos borónicos, con sus ésteres.
fn own_parent(near: &Near, center: usize) -> Option<Characteristic> {
    if !near.charged(center, 0) {
        return None;
    }
    let links = near.links(center);
    let (mut acid, mut ester, mut carbons, mut oxo) = (0, 0, 0, 0);
    let mut atoms = vec![center];
    for (atom, order) in &links {
        match (near.z(*atom), order) {
            (8, 2) if near.end(*atom) => oxo += 1,
            (8, 1) if near.end(*atom) => acid += 1,
            (8, 1) => {
                let far = near.beyond(*atom, center)?;
                if near.z(far) != 6 || near.is_acyl(far) {
                    return None;
                }
                ester += 1;
            }
            (6, 1) => {
                carbons += 1;
                continue;
            }
            _ => return None,
        }
        atoms.push(*atom);
    }
    let function = match (near.z(center), oxo, carbons, acid, ester) {
        (5, 0, 1, 2, 0) => Function::BoronicAcid,
        (15, 1, c, a, e) if c + a + e == 3 && c < 3 && a > 0 => Function::PhosphorusAcid,
        (15, 1, c, 0, e) if c + e == 3 && c < 3 => Function::PhosphorusEster,
        _ => return None,
    };
    Some(Characteristic { function, center, inside: false, hangs: Vec::new(), atoms })
}

/// Si este carbono hace del nitrógeno que lleva el de una amida, una urea o una amidina.
fn takes(near: &Near, carbon: usize) -> bool {
    !near.ring(carbon)
        && near.links(carbon).iter().any(|(x, order)| *order == 2 && matches!(near.z(*x), 7 | 8 | 16))
}

/// Los que son un solo heteroátomo colgando del esqueleto.
fn lone(near: &Near, atom: usize) -> Option<Characteristic> {
    let links = near.links(atom);
    let carbons: Vec<usize> = links.iter().map(|(other, _)| *other).filter(|o| near.z(*o) == 6).collect();
    let single = links.iter().all(|(_, order)| *order == 1);
    let charge = near.m.atom(atom).charge;
    if !single || near.m.atom(atom).radical || carbons.is_empty() {
        return None;
    }
    let function = match (near.z(atom), charge, links.len()) {
        (8, 0, 1) if near.hydrogens(atom) == 1 => Function::Alcohol,
        (8, -1, 1) => Function::Olate,
        (16, 0, 1) if near.hydrogens(atom) == 1 => Function::Thiol,
        (16, -1, 1) => Function::Thiolate,
        // Una hidrazina no es una amina: P-68.3.1.2.
        (7, 0, _) if !links.iter().any(|(o, _)| near.plain_nitrogen(*o)) => Function::Amine,
        (7, 1, _) if links.iter().all(|(o, _)| matches!(near.z(*o), 1 | 6)) => Function::Aminium,
        _ => return None,
    };
    // Un carbono que sólo es ciano no puede ser el progenitor de una amina.
    let hangs: Vec<usize> = carbons
        .into_iter()
        .filter(|c| !near.links(*c).iter().any(|(n, order)| *order == 3 && near.z(*n) == 7))
        .collect();
    (!hangs.is_empty()).then_some(Characteristic {
        function,
        center: atom,
        inside: false,
        hangs,
        atoms: vec![atom],
    })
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
    let Some(function) = found.iter().map(|group| group.function).min_by_key(|f| f.class()) else {
        return Vec::new();
    };
    found.iter().filter(|group| group.function == function).cloned().collect()
}

/// Los carbonos que pueden ser de una cadena: fuera de los anillos, y sin el de un ácido o un nitrilo
/// que no mande, porque su prefijo —«carboxi», «ciano»— se lo lleva entero.
pub fn chain_carbons(m: &Molecule, found: &[Characteristic], principal: &[Characteristic]) -> Vec<bool> {
    let mut free: Vec<bool> =
        (0..m.atom_count()).map(|a| m.atom(a).z == 6 && !m.rings().atom_in_ring[a]).collect();
    for group in found.iter().filter(|group| !principal.contains(group)) {
        if matches!(group.function, Function::Acid | Function::Carboxylate | Function::Nitrile) {
            free[group.center] = false;
        }
    }
    // Tampoco el de un isocianato, que también se dice entero.
    for atom in (0..m.atom_count()).filter(|atom| m.neighbors(*atom).len() == 2) {
        let near = m.neighbors(atom);
        let nitrogen = near.iter().any(|n| m.atom(n.atom).z == 7);
        if nitrogen && near.iter().all(|n| m.order(n.bond) == 2 && m.atom(n.atom).z != 6) {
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
    let count = |one: &Candidate| principal.iter().filter(|group| group.on(one, outside)).count();
    let mut all = ring_systems(m);
    let paths = chains(m, &|atom| free[atom]);
    let complete = paths.len() < MANY;
    all.extend(paths.into_iter().map(Candidate::chain));
    // P-44.1.1: el que lleve más veces el grupo principal.
    let mut carried = all.iter().map(count).max().unwrap_or(0);
    let assembled = extra.iter().map(count).max().unwrap_or(0);
    if assembled > carried {
        carried = assembled;
        all = extra.to_vec();
    }
    all.retain(|one| count(one) == carried);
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
    Parents { candidates, outside, carried, complete }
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
