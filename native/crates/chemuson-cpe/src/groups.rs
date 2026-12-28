//! Grupos funcionales.
//!
//! Un catálogo escrito, no un motor de patrones: cada grupo tiene aquí su
//! definición en código y su nombre, y lo que no está en el catálogo no se
//! reconoce. Es deliberado. Un motor de SMARTS daría respuestas para todo,
//! incluidas las que nadie ha comprobado; esto sólo contesta de lo que se ha
//! escrito y probado.
//!
//! Las definiciones son locales —el átomo y lo que tiene alrededor— y se
//! apoyan en la percepción de anillos para distinguir una lactona de un
//! éster o un epóxido de un éter.

use crate::cycles::Perception;
use crate::graph::Molecule;

/// Los grupos que este catálogo reconoce.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Kind {
    Alcohol1,
    Alcohol2,
    Alcohol3,
    Phenol,
    Ether,
    Epoxide,
    Hemiacetal,
    Acetal,
    Aldehyde,
    Ketone,
    CarboxylicAcid,
    Carboxylate,
    Ester,
    Lactone,
    Anhydride,
    AcylHalide,
    Amide,
    Lactam,
    Amine1,
    Amine2,
    Amine3,
    Ammonium,
    Aniline,
    Imine,
    Nitrile,
    Nitro,
    Azo,
    Thiol,
    Thioether,
    Disulfide,
    Sulfoxide,
    Sulfone,
    SulfonicAcid,
    Alkene,
    Alkyne,
    Haloalkane,
    Haloarene,
}

impl Kind {
    /// Nombre en castellano, que es la lengua de la aplicación.
    pub fn name(self) -> &'static str {
        match self {
            Kind::Alcohol1 => "alcohol primario",
            Kind::Alcohol2 => "alcohol secundario",
            Kind::Alcohol3 => "alcohol terciario",
            Kind::Phenol => "fenol",
            Kind::Ether => "éter",
            Kind::Epoxide => "epóxido",
            Kind::Hemiacetal => "hemiacetal",
            Kind::Acetal => "acetal",
            Kind::Aldehyde => "aldehído",
            Kind::Ketone => "cetona",
            Kind::CarboxylicAcid => "ácido carboxílico",
            Kind::Carboxylate => "carboxilato",
            Kind::Ester => "éster",
            Kind::Lactone => "lactona",
            Kind::Anhydride => "anhídrido",
            Kind::AcylHalide => "haluro de acilo",
            Kind::Amide => "amida",
            Kind::Lactam => "lactama",
            Kind::Amine1 => "amina primaria",
            Kind::Amine2 => "amina secundaria",
            Kind::Amine3 => "amina terciaria",
            Kind::Ammonium => "amonio",
            Kind::Aniline => "amina aromática",
            Kind::Imine => "imina",
            Kind::Nitrile => "nitrilo",
            Kind::Nitro => "nitro",
            Kind::Azo => "azo",
            Kind::Thiol => "tiol",
            Kind::Thioether => "tioéter",
            Kind::Disulfide => "disulfuro",
            Kind::Sulfoxide => "sulfóxido",
            Kind::Sulfone => "sulfona",
            Kind::SulfonicAcid => "ácido sulfónico",
            Kind::Alkene => "alqueno",
            Kind::Alkyne => "alquino",
            Kind::Haloalkane => "halogenuro de alquilo",
            Kind::Haloarene => "halogenuro de arilo",
        }
    }

    /// Clave estable, para la CLI y para los ficheros.
    pub fn key(self) -> &'static str {
        match self {
            Kind::Alcohol1 => "alcohol-primary",
            Kind::Alcohol2 => "alcohol-secondary",
            Kind::Alcohol3 => "alcohol-tertiary",
            Kind::Phenol => "phenol",
            Kind::Ether => "ether",
            Kind::Epoxide => "epoxide",
            Kind::Hemiacetal => "hemiacetal",
            Kind::Acetal => "acetal",
            Kind::Aldehyde => "aldehyde",
            Kind::Ketone => "ketone",
            Kind::CarboxylicAcid => "carboxylic-acid",
            Kind::Carboxylate => "carboxylate",
            Kind::Ester => "ester",
            Kind::Lactone => "lactone",
            Kind::Anhydride => "anhydride",
            Kind::AcylHalide => "acyl-halide",
            Kind::Amide => "amide",
            Kind::Lactam => "lactam",
            Kind::Amine1 => "amine-primary",
            Kind::Amine2 => "amine-secondary",
            Kind::Amine3 => "amine-tertiary",
            Kind::Ammonium => "ammonium",
            Kind::Aniline => "aromatic-amine",
            Kind::Imine => "imine",
            Kind::Nitrile => "nitrile",
            Kind::Nitro => "nitro",
            Kind::Azo => "azo",
            Kind::Thiol => "thiol",
            Kind::Thioether => "thioether",
            Kind::Disulfide => "disulfide",
            Kind::Sulfoxide => "sulfoxide",
            Kind::Sulfone => "sulfone",
            Kind::SulfonicAcid => "sulfonic-acid",
            Kind::Alkene => "alkene",
            Kind::Alkyne => "alkyne",
            Kind::Haloalkane => "haloalkane",
            Kind::Haloarene => "haloarene",
        }
    }
}

/// Un grupo encontrado: qué es y qué átomos lo forman.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Group {
    pub kind: Kind,
    /// El átomo que lo define: el carbono del carbonilo, el oxígeno del
    /// alcohol, el nitrógeno de la amina.
    pub center: usize,
    /// Todos los átomos del grupo, incluido el centro, en orden.
    pub atoms: Vec<usize>,
}

/// Lo que hace falta saber de los átomos de alrededor.
struct Around<'a> {
    m: &'a Molecule,
    rings: &'a Perception,
    /// Aromaticidad de cada anillo, decidida una vez.
    aromatic: Vec<crate::chemistry::Aromatic>,
}

const HALOGENS: [u8; 5] = [9, 17, 35, 53, 85];

impl Around<'_> {
    fn z(&self, atom: usize) -> u8 {
        self.m.atoms()[atom].z
    }

    fn hydrogens(&self, atom: usize) -> i32 {
        self.m.atoms()[atom].hydrogens
    }

    /// Vecinos con el orden del enlace que lleva a ellos.
    fn links(&self, atom: usize) -> Vec<(usize, i32, usize)> {
        self.m.neighbors(atom).iter().map(|n| (n.atom, self.m.bonds()[n.bond].order, n.bond)).collect()
    }

    /// Un oxígeno terminal unido por doble enlace: el del carbonilo.
    fn carbonyl_oxygen(&self, carbon: usize) -> Option<usize> {
        self.links(carbon).into_iter().find_map(|(other, order, _)| {
            (order == 2 && self.z(other) == 8 && self.m.degree(other) == 1).then_some(other)
        })
    }

    /// Si este carbono es el de un carbonilo.
    fn is_carbonyl(&self, atom: usize) -> bool {
        self.z(atom) == 6 && self.carbonyl_oxygen(atom).is_some()
    }

    /// Aromático según el documento, o anillo con dobles alternados que
    /// cumple Hückel. Lo segundo es lo que salva a quien dibuja la forma de
    /// Kekulé sin marcar nada.
    fn aromatic(&self, atom: usize) -> bool {
        if self.m.atoms()[atom].aromatic {
            return true;
        }
        self.rings
            .rings_of_atom(atom)
            .iter()
            .any(|ring| self.aromatic[*ring] == crate::chemistry::Aromatic::Yes)
    }

    /// Si dos átomos comparten anillo, que es lo que separa una lactona de
    /// un éster.
    fn same_ring(&self, a: usize, b: usize) -> bool {
        self.rings.rings_of_atom(a).iter().any(|ring| self.rings.rings[*ring].atoms.contains(&b))
    }

    fn ring_size_of(&self, atom: usize) -> Option<usize> {
        self.rings.smallest_ring_of_atom(atom)
    }

    /// Carbonos pesados unidos a este átomo.
    fn carbons(&self, atom: usize) -> usize {
        self.links(atom).into_iter().filter(|(other, _, _)| self.z(*other) == 6).count()
    }
}

/// Los grupos funcionales de la molécula, por el orden de sus centros.
pub fn find(m: &Molecule) -> Vec<Group> {
    let rings = crate::cycles::perceive(m);
    let aromatic = crate::chemistry::aromaticity(m, &rings).into_iter().map(|(answer, _)| answer).collect();
    let around = Around { m, rings: &rings, aromatic };
    let mut found: Vec<Group> = Vec::new();
    let mut add = |kind: Kind, center: usize, atoms: Vec<usize>| {
        found.push(Group { kind, center, atoms });
    };
    for atom in 0..m.atom_count() {
        match around.z(atom) {
            6 => carbon(&around, atom, &mut add),
            7 => nitrogen(&around, atom, &mut add),
            8 => oxygen(&around, atom, &mut add),
            16 => sulfur(&around, atom, &mut add),
            z if HALOGENS.contains(&z) => {
                let links = around.links(atom);
                // Un halógeno sobre un carbonilo es el haluro de acilo que
                // ya ha dicho el carbono, no un halogenuro de alquilo.
                if let Some((carbon, _, _)) = links.first().filter(|(c, _, _)| !around.is_carbonyl(*c)) {
                    let kind = if around.aromatic(*carbon) { Kind::Haloarene } else { Kind::Haloalkane };
                    add(kind, atom, vec![atom, *carbon]);
                }
            }
            _ => {}
        }
    }
    found.sort_by_key(|group| (group.center, group.kind));
    found
}

fn carbon(around: &Around, atom: usize, add: &mut impl FnMut(Kind, usize, Vec<usize>)) {
    let links = around.links(atom);
    // Insaturaciones carbono–carbono, sin contar los aromáticos, que ya se
    // dicen aromáticos.
    for (other, order, _) in &links {
        if around.z(*other) == 6 && *other > atom && !(around.aromatic(atom) && around.aromatic(*other)) {
            match order {
                2 => add(Kind::Alkene, atom, vec![atom, *other]),
                3 => add(Kind::Alkyne, atom, vec![atom, *other]),
                _ => {}
            }
        }
        // Nitrilo e imina: el carbono manda, el nitrógeno acompaña.
        if around.z(*other) == 7 {
            match order {
                3 => add(Kind::Nitrile, atom, vec![atom, *other]),
                2 if !around.aromatic(atom) => add(Kind::Imine, atom, vec![atom, *other]),
                _ => {}
            }
        }
    }
    // Acetales y hemiacetales: un carbono tetraédrico con dos oxígenos.
    if !around.is_carbonyl(atom) {
        let oxygens: Vec<usize> = links
            .iter()
            .filter(|(other, order, _)| *order == 1 && around.z(*other) == 8)
            .map(|(other, _, _)| *other)
            .collect();
        if oxygens.len() == 2 {
            let hydroxyls = oxygens.iter().filter(|o| around.hydrogens(**o) > 0).count();
            let kind = match hydroxyls {
                0 => Some(Kind::Acetal),
                1 => Some(Kind::Hemiacetal),
                _ => None, // Dos OH en el mismo carbono: un hidrato, no un acetal.
            };
            if let Some(kind) = kind {
                add(kind, atom, vec![atom, oxygens[0], oxygens[1]]);
            }
        }
    }
    let Some(oxygen) = around.carbonyl_oxygen(atom) else { return };
    // Lo que acompaña al carbonilo decide qué grupo es.
    let others: Vec<(usize, i32, usize)> =
        links.iter().copied().filter(|(other, _, _)| *other != oxygen).collect();
    let heteros: Vec<usize> = others
        .iter()
        .filter(|(other, order, _)| *order == 1 && around.z(*other) != 6)
        .map(|(other, _, _)| *other)
        .collect();
    let in_ring = |other: usize| around.same_ring(atom, other);
    match heteros.first().map(|other| (around.z(*other), *other)) {
        Some((8, o)) => {
            let charged = around.m.atoms()[o].charge < 0;
            let hydrogen = around.hydrogens(o) > 0;
            let attached: Vec<usize> = around
                .links(o)
                .into_iter()
                .map(|(other, _, _)| other)
                .filter(|other| *other != atom)
                .collect();
            let kind = if hydrogen {
                Kind::CarboxylicAcid
            } else if charged || attached.is_empty() {
                Kind::Carboxylate
            } else if attached.iter().any(|other| around.is_carbonyl(*other)) {
                Kind::Anhydride
            } else if in_ring(o) {
                Kind::Lactone
            } else {
                Kind::Ester
            };
            let mut atoms = vec![atom, oxygen, o];
            atoms.extend(attached);
            add(kind, atom, atoms);
        }
        Some((7, n)) => {
            let kind = if in_ring(n) { Kind::Lactam } else { Kind::Amide };
            add(kind, atom, vec![atom, oxygen, n]);
        }
        Some((z, x)) if HALOGENS.contains(&z) => add(Kind::AcylHalide, atom, vec![atom, oxygen, x]),
        _ => {
            // Sin heteroátomo: aldehído si al carbono le queda un
            // hidrógeno o sólo tiene un vecino pesado; cetona si tiene dos.
            let carbons = around.carbons(atom);
            let kind = if carbons >= 2 { Kind::Ketone } else { Kind::Aldehyde };
            let mut atoms = vec![atom, oxygen];
            atoms.extend(others.iter().map(|(other, _, _)| *other));
            add(kind, atom, atoms);
        }
    }
}

fn nitrogen(around: &Around, atom: usize, add: &mut impl FnMut(Kind, usize, Vec<usize>)) {
    let links = around.links(atom);
    let charge = around.m.atoms()[atom].charge;
    // Nitro: dos oxígenos, uno de ellos doble o con carga.
    let oxygens: Vec<usize> = links
        .iter()
        .filter(|(other, _, _)| around.z(*other) == 8 && around.m.degree(*other) == 1)
        .map(|(other, _, _)| *other)
        .collect();
    if oxygens.len() == 2 && links.len() == 3 {
        let mut atoms = vec![atom];
        atoms.extend(oxygens);
        return add(Kind::Nitro, atom, atoms);
    }
    // Azo: dos nitrógenos unidos por doble enlace, ninguno en un aromático.
    for (other, order, _) in &links {
        if *order == 2 && around.z(*other) == 7 && *other > atom && !around.aromatic(atom) {
            add(Kind::Azo, atom, vec![atom, *other]);
        }
    }
    // Lo demás sólo tiene sentido con enlaces sencillos: una imina la dice
    // el carbono, y un nitrilo también.
    if links.iter().any(|(_, order, _)| *order > 1) {
        return;
    }
    // Amida y lactama las dice el carbono del carbonilo.
    if links.iter().any(|(other, _, _)| around.is_carbonyl(*other)) {
        return;
    }
    if around.aromatic(atom) {
        return; // El nitrógeno de una piridina no es una amina.
    }
    let heavy = links.len();
    let kind = match (heavy, charge) {
        (4, c) if c > 0 => Kind::Ammonium,
        _ if links.iter().any(|(other, _, _)| around.aromatic(*other)) => Kind::Aniline,
        (1, _) => Kind::Amine1,
        (2, _) => Kind::Amine2,
        (3, _) => Kind::Amine3,
        _ => return,
    };
    let mut atoms = vec![atom];
    atoms.extend(links.iter().map(|(other, _, _)| *other));
    add(kind, atom, atoms);
}

fn oxygen(around: &Around, atom: usize, add: &mut impl FnMut(Kind, usize, Vec<usize>)) {
    let links = around.links(atom);
    if links.iter().any(|(_, order, _)| *order > 1) {
        return; // Un carbonilo lo dice su carbono.
    }
    if around.aromatic(atom) {
        return; // El oxígeno del furano no es un éter.
    }
    // Un oxígeno pegado a un carbonilo es parte de un éster, un ácido o un
    // anhídrido, y eso ya lo ha dicho el carbono.
    if links.iter().any(|(other, _, _)| around.is_carbonyl(*other)) {
        return;
    }
    let carbons: Vec<usize> =
        links.iter().filter(|(other, _, _)| around.z(*other) == 6).map(|(o, _, _)| *o).collect();
    match (carbons.len(), around.hydrogens(atom)) {
        (1, h) if h > 0 => {
            let carbon = carbons[0];
            // Un carbono con dos oxígenos es un hemiacetal, y lo dice él.
            let oxygens = around
                .links(carbon)
                .into_iter()
                .filter(|(other, order, _)| *order == 1 && around.z(*other) == 8)
                .count();
            if oxygens > 1 {
                return;
            }
            let kind = if around.aromatic(carbon) {
                Kind::Phenol
            } else {
                match around.carbons(carbon) {
                    0 | 1 => Kind::Alcohol1,
                    2 => Kind::Alcohol2,
                    _ => Kind::Alcohol3,
                }
            };
            add(kind, atom, vec![atom, carbon]);
        }
        (2, _) => {
            // Acetales aparte: los dice el carbono.
            let acetal = carbons.iter().any(|carbon| {
                around
                    .links(*carbon)
                    .into_iter()
                    .filter(|(other, order, _)| *order == 1 && around.z(*other) == 8)
                    .count()
                    > 1
            });
            if acetal {
                return;
            }
            let kind = if around.ring_size_of(atom) == Some(3) { Kind::Epoxide } else { Kind::Ether };
            add(kind, atom, vec![atom, carbons[0], carbons[1]]);
        }
        _ => {}
    }
}

fn sulfur(around: &Around, atom: usize, add: &mut impl FnMut(Kind, usize, Vec<usize>)) {
    let links = around.links(atom);
    let oxygens: Vec<usize> = links
        .iter()
        .filter(|(other, order, _)| *order == 2 && around.z(*other) == 8)
        .map(|(other, _, _)| *other)
        .collect();
    let hydroxyls: Vec<usize> = links
        .iter()
        .filter(|(other, order, _)| *order == 1 && around.z(*other) == 8 && around.hydrogens(*other) > 0)
        .map(|(other, _, _)| *other)
        .collect();
    let mut atoms = vec![atom];
    atoms.extend(oxygens.iter().copied());
    atoms.extend(hydroxyls.iter().copied());
    match (oxygens.len(), hydroxyls.len()) {
        (2, 1) => return add(Kind::SulfonicAcid, atom, atoms),
        (2, 0) => return add(Kind::Sulfone, atom, atoms),
        (1, 0) => return add(Kind::Sulfoxide, atom, atoms),
        _ => {}
    }
    if around.aromatic(atom) {
        return; // El azufre del tiofeno no es un tioéter.
    }
    let carbons = around.carbons(atom);
    if links.iter().any(|(other, order, _)| *order == 1 && around.z(*other) == 16 && *other > atom) {
        let other = links.iter().find(|(other, _, _)| around.z(*other) == 16).map(|(o, _, _)| *o).unwrap();
        return add(Kind::Disulfide, atom, vec![atom, other]);
    }
    if around.hydrogens(atom) > 0 && carbons == 1 {
        add(Kind::Thiol, atom, vec![atom, links[0].0]);
    } else if carbons == 2 {
        add(Kind::Thioether, atom, vec![atom, links[0].0, links[1].0]);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::examples::drawn;

    /// Los grupos de una molécula, por su nombre, ordenados.
    fn names(m: &Molecule) -> Vec<&'static str> {
        let mut names: Vec<&'static str> = find(m).iter().map(|group| group.kind.name()).collect();
        names.sort_unstable();
        names
    }

    #[test]
    fn the_alcohols_tell_their_class_apart() {
        // Etanol, isopropanol y terc-butanol.
        let ethanol = drawn(&[("C", 3, 0), ("C", 2, 0), ("O", 1, 0)], &[(1, 2, 1), (2, 3, 1)]);
        assert_eq!(names(&ethanol), ["alcohol primario"]);
        let propanol =
            drawn(&[("C", 3, 0), ("C", 1, 0), ("C", 3, 0), ("O", 1, 0)], &[(1, 2, 1), (2, 3, 1), (2, 4, 1)]);
        assert_eq!(names(&propanol), ["alcohol secundario"]);
        let butanol = drawn(
            &[("C", 3, 0), ("C", 0, 0), ("C", 3, 0), ("C", 3, 0), ("O", 1, 0)],
            &[(1, 2, 1), (2, 3, 1), (2, 4, 1), (2, 5, 1)],
        );
        assert_eq!(names(&butanol), ["alcohol terciario"]);
    }

    #[test]
    fn the_carbonyls_are_told_apart_by_what_is_next_to_them() {
        // Acetaldehído, acetona, ácido acético, acetato de metilo,
        // acetamida y cloruro de acetilo: el mismo C=O, seis grupos.
        let aldehyde = drawn(&[("C", 3, 0), ("C", 1, 0), ("O", 0, 0)], &[(1, 2, 1), (2, 3, 2)]);
        assert_eq!(names(&aldehyde), ["aldehído"]);
        let ketone =
            drawn(&[("C", 3, 0), ("C", 0, 0), ("O", 0, 0), ("C", 3, 0)], &[(1, 2, 1), (2, 3, 2), (2, 4, 1)]);
        assert_eq!(names(&ketone), ["cetona"]);
        let acid =
            drawn(&[("C", 3, 0), ("C", 0, 0), ("O", 0, 0), ("O", 1, 0)], &[(1, 2, 1), (2, 3, 2), (2, 4, 1)]);
        assert_eq!(names(&acid), ["ácido carboxílico"]);
        let ester = drawn(
            &[("C", 3, 0), ("C", 0, 0), ("O", 0, 0), ("O", 0, 0), ("C", 3, 0)],
            &[(1, 2, 1), (2, 3, 2), (2, 4, 1), (4, 5, 1)],
        );
        assert_eq!(names(&ester), ["éster"]);
        let amide =
            drawn(&[("C", 3, 0), ("C", 0, 0), ("O", 0, 0), ("N", 2, 0)], &[(1, 2, 1), (2, 3, 2), (2, 4, 1)]);
        assert_eq!(names(&amide), ["amida"]);
        let chloride =
            drawn(&[("C", 3, 0), ("C", 0, 0), ("O", 0, 0), ("Cl", 0, 0)], &[(1, 2, 1), (2, 3, 2), (2, 4, 1)]);
        assert_eq!(names(&chloride), ["haluro de acilo"]);
        // Y el acetato, que no es un ácido.
        let salt =
            drawn(&[("C", 3, 0), ("C", 0, 0), ("O", 0, 0), ("O", 0, -1)], &[(1, 2, 1), (2, 3, 2), (2, 4, 1)]);
        assert_eq!(names(&salt), ["carboxilato"]);
    }

    #[test]
    fn a_ring_turns_an_ester_into_a_lactone_and_an_amide_into_a_lactam() {
        // γ-butirolactona: anillo de cinco con O y C=O dentro.
        let lactone = drawn(
            &[("C", 0, 0), ("O", 0, 0), ("C", 2, 0), ("C", 2, 0), ("C", 2, 0), ("O", 0, 0)],
            &[(1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 5, 1), (5, 1, 1), (1, 6, 2)],
        );
        assert_eq!(names(&lactone), ["lactona"]);
        // 2-pirrolidona: lo mismo con nitrógeno.
        let lactam = drawn(
            &[("C", 0, 0), ("N", 1, 0), ("C", 2, 0), ("C", 2, 0), ("C", 2, 0), ("O", 0, 0)],
            &[(1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 5, 1), (5, 1, 1), (1, 6, 2)],
        );
        assert_eq!(names(&lactam), ["lactama"]);
    }

    #[test]
    fn the_amines_and_the_aromatic_nitrogen_are_not_the_same_thing() {
        let methylamine = drawn(&[("C", 3, 0), ("N", 2, 0)], &[(1, 2, 1)]);
        assert_eq!(names(&methylamine), ["amina primaria"]);
        let dimethylamine = drawn(&[("C", 3, 0), ("N", 1, 0), ("C", 3, 0)], &[(1, 2, 1), (2, 3, 1)]);
        assert_eq!(names(&dimethylamine), ["amina secundaria"]);
        let trimethylamine =
            drawn(&[("C", 3, 0), ("N", 0, 0), ("C", 3, 0), ("C", 3, 0)], &[(1, 2, 1), (2, 3, 1), (2, 4, 1)]);
        assert_eq!(names(&trimethylamine), ["amina terciaria"]);
        let ammonium = drawn(
            &[("C", 3, 0), ("N", 0, 1), ("C", 3, 0), ("C", 3, 0), ("C", 3, 0)],
            &[(1, 2, 1), (2, 3, 1), (2, 4, 1), (2, 5, 1)],
        );
        assert_eq!(names(&ammonium), ["amonio"]);
        // Piridina: el nitrógeno del anillo no es una amina y no hay grupo.
        let pyridine = drawn(
            &[("N", 0, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0)],
            &[(1, 2, 2), (2, 3, 1), (3, 4, 2), (4, 5, 1), (5, 6, 2), (6, 1, 1)],
        );
        assert_eq!(names(&pyridine), Vec::<&str>::new(), "una piridina no tiene grupo funcional");
    }

    #[test]
    fn phenol_is_not_an_alcohol_and_aniline_is_not_an_amine() {
        let ring = |substituent: &str, hydrogens: i32| {
            drawn(
                &[
                    ("C", 0, 0),
                    ("C", 1, 0),
                    ("C", 1, 0),
                    ("C", 1, 0),
                    ("C", 1, 0),
                    ("C", 1, 0),
                    (substituent, hydrogens, 0),
                ],
                &[(1, 2, 2), (2, 3, 1), (3, 4, 2), (4, 5, 1), (5, 6, 2), (6, 1, 1), (1, 7, 1)],
            )
        };
        assert_eq!(names(&ring("O", 1)), ["fenol"]);
        assert_eq!(names(&ring("N", 2)), ["amina aromática"]);
        assert_eq!(names(&ring("Cl", 0)), ["halogenuro de arilo"]);
    }

    #[test]
    fn an_ether_in_a_three_ring_is_an_epoxide() {
        let ether = drawn(&[("C", 3, 0), ("O", 0, 0), ("C", 3, 0)], &[(1, 2, 1), (2, 3, 1)]);
        assert_eq!(names(&ether), ["éter"]);
        let epoxide = drawn(&[("C", 2, 0), ("O", 0, 0), ("C", 2, 0)], &[(1, 2, 1), (2, 3, 1), (1, 3, 1)]);
        assert_eq!(names(&epoxide), ["epóxido"]);
        // 18-corona-6: seis éteres y ni un alcohol.
        let crown = crate::examples::crown_ether();
        let mut atoms: Vec<(&str, i32, i32)> = Vec::new();
        for index in 0..crown.atom_count() {
            atoms.push((if index % 3 == 0 { "O" } else { "C" }, 0, 0));
        }
        let bonds: Vec<(i64, i64, i32)> = (0..crown.bond_count())
            .map(|bond| {
                let (a, b) = crown.ends(bond);
                (a as i64 + 1, b as i64 + 1, 1)
            })
            .collect();
        let crown = drawn(&atoms, &bonds);
        let found = find(&crown);
        assert_eq!(found.len(), 6, "seis oxígenos");
        assert!(found.iter().all(|group| group.kind == Kind::Ether));
    }

    #[test]
    fn the_sugar_carbon_with_two_oxygens_is_a_hemiacetal() {
        // El carbono anomérico de una piranosa: OH y el oxígeno del anillo.
        let anomeric =
            drawn(&[("C", 1, 0), ("O", 1, 0), ("O", 0, 0), ("C", 2, 0)], &[(1, 2, 1), (1, 3, 1), (3, 4, 1)]);
        assert_eq!(names(&anomeric), ["hemiacetal"]);
        // Y con los dos oxígenos sustituidos, un acetal.
        let acetal = drawn(
            &[("C", 1, 0), ("O", 0, 0), ("O", 0, 0), ("C", 3, 0), ("C", 3, 0)],
            &[(1, 2, 1), (1, 3, 1), (2, 4, 1), (3, 5, 1)],
        );
        assert_eq!(names(&acetal), ["acetal"]);
    }

    #[test]
    fn the_sulfur_groups_are_told_apart_by_their_oxygens() {
        let thiol = drawn(&[("C", 3, 0), ("S", 1, 0)], &[(1, 2, 1)]);
        assert_eq!(names(&thiol), ["tiol"]);
        let thioether = drawn(&[("C", 3, 0), ("S", 0, 0), ("C", 3, 0)], &[(1, 2, 1), (2, 3, 1)]);
        assert_eq!(names(&thioether), ["tioéter"]);
        let sulfoxide =
            drawn(&[("C", 3, 0), ("S", 0, 0), ("C", 3, 0), ("O", 0, 0)], &[(1, 2, 1), (2, 3, 1), (2, 4, 2)]);
        assert_eq!(names(&sulfoxide), ["sulfóxido"]);
        let sulfone = drawn(
            &[("C", 3, 0), ("S", 0, 0), ("C", 3, 0), ("O", 0, 0), ("O", 0, 0)],
            &[(1, 2, 1), (2, 3, 1), (2, 4, 2), (2, 5, 2)],
        );
        assert_eq!(names(&sulfone), ["sulfona"]);
        let acid = drawn(
            &[("C", 3, 0), ("S", 0, 0), ("O", 0, 0), ("O", 0, 0), ("O", 1, 0)],
            &[(1, 2, 1), (2, 3, 2), (2, 4, 2), (2, 5, 1)],
        );
        assert_eq!(names(&acid), ["ácido sulfónico"]);
        let disulfide =
            drawn(&[("C", 3, 0), ("S", 0, 0), ("S", 0, 0), ("C", 3, 0)], &[(1, 2, 1), (2, 3, 1), (3, 4, 1)]);
        assert_eq!(names(&disulfide), ["disulfuro"]);
    }

    #[test]
    fn the_unsaturations_and_the_nitrogen_groups() {
        let alkene = drawn(&[("C", 2, 0), ("C", 2, 0)], &[(1, 2, 2)]);
        assert_eq!(names(&alkene), ["alqueno"]);
        let alkyne = drawn(&[("C", 1, 0), ("C", 1, 0)], &[(1, 2, 3)]);
        assert_eq!(names(&alkyne), ["alquino"]);
        let nitrile = drawn(&[("C", 3, 0), ("C", 0, 0), ("N", 0, 0)], &[(1, 2, 1), (2, 3, 3)]);
        assert_eq!(names(&nitrile), ["nitrilo"]);
        let imine = drawn(&[("C", 3, 0), ("C", 1, 0), ("N", 1, 0)], &[(1, 2, 1), (2, 3, 2)]);
        assert_eq!(names(&imine), ["imina"]);
        let nitro =
            drawn(&[("C", 3, 0), ("N", 0, 1), ("O", 0, 0), ("O", 0, -1)], &[(1, 2, 1), (2, 3, 2), (2, 4, 1)]);
        assert_eq!(names(&nitro), ["nitro"]);
        let azo =
            drawn(&[("C", 3, 0), ("N", 0, 0), ("N", 0, 0), ("C", 3, 0)], &[(1, 2, 1), (2, 3, 2), (3, 4, 1)]);
        assert_eq!(names(&azo), ["azo"]);
    }

    #[test]
    fn a_molecule_with_several_groups_gives_them_all() {
        // Paracetamol: fenol y amida, y ni un alcohol.
        let m = drawn(
            &[
                ("C", 0, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 0, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("O", 1, 0),
                ("N", 1, 0),
                ("C", 0, 0),
                ("O", 0, 0),
                ("C", 3, 0),
            ],
            &[
                (1, 2, 2),
                (2, 3, 1),
                (3, 4, 2),
                (4, 5, 1),
                (5, 6, 2),
                (6, 1, 1),
                (1, 7, 1),
                (4, 8, 1),
                (8, 9, 1),
                (9, 10, 2),
                (9, 11, 1),
            ],
        );
        assert_eq!(names(&m), ["amida", "fenol"]);
    }
}
