//! Esferas de coordinación: qué ligandos tiene un metal, por dónde se unen y qué carga llevan.
//!
//! Alcance: los metales de los grupos 3 a 12, los lantánidos y los actínidos. Los de los bloques s y p se
//! nombran como hidruros (P-68, P-69) o como iones.
//!
//! El estado de oxidación es la carga que quedaría en el metal si cada ligando se fuera con los
//! electrones que comparte (Red Book 2005, IR-9.1.2.8). Sale de la carga dibujada y de los enlaces, y sólo
//! se da si no hay ambigüedad (IR-9.2.2.4); cuando la hay se dice cuál es. De la geometría no se afirma
//! nada: un dibujo plano no la dice.

use crate::graph::{Link, Molecule};

/// Por qué no se sabe el estado de oxidación, o la carga de un ligando.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Unsure {
    /// Un carbeno, un nitrosilo, un dioxígeno…: la norma no reparte sus electrones de una sola manera.
    Ligand,
    /// Un metal unido a otro distinto.
    MetalBond,
    /// El donante tiene una valencia que no cuadra ni como dador neutro ni como anión.
    Valence,
}

impl Unsure {
    pub fn why(self) -> &'static str {
        match self {
            Unsure::Ligand => "un ligando admite más de una carga formal",
            Unsure::MetalBond => "hay un enlace entre metales distintos",
            Unsure::Valence => "la valencia dibujada de un átomo donante no dice si es neutro o aniónico",
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Ligand {
    /// Todos sus átomos, sin el metal.
    pub atoms: Vec<usize>,
    /// Por dónde se une a este metal. Varios átomos seguidos hacen un solo sitio: es la hapticidad.
    pub sites: Vec<Vec<usize>>,
    /// La carga con la que se iría, y cuánto cambia la dibujada de cada átomo donante.
    pub charge: Result<i32, Unsure>,
    pub shifts: Vec<(usize, i32)>,
    /// Los otros metales a los que también se une.
    pub bridges: Vec<usize>,
}

impl Ligand {
    /// Cuántos sitios ocupa: dos o más no contiguos son un quelato (IR-9.1.2.7).
    pub fn denticity(&self) -> usize {
        self.sites.len()
    }

    /// El número de átomos seguidos por los que se une, si es más de uno.
    pub fn hapticity(&self) -> Option<usize> {
        self.sites.iter().map(Vec::len).filter(|size| *size > 1).max()
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Sphere {
    pub metal: usize,
    pub ligands: Vec<Ligand>,
    /// Otros metales unidos directamente.
    pub metals: Vec<usize>,
    pub oxidation: Result<i32, Unsure>,
}

impl Sphere {
    /// Los sitios ocupados, metales vecinos aparte. Una hapticidad cuenta como uno: el número de
    /// coordinación de IR-9.1.2.6 sólo está definido para enlaces σ.
    pub fn sites(&self) -> usize {
        self.ligands.iter().map(Ligand::denticity).sum()
    }

    pub fn has_hapticity(&self) -> bool {
        self.ligands.iter().any(|one| one.hapticity().is_some())
    }
}

/// Un metal de transición, lantánido o actínido.
pub fn is_metal(z: u8) -> bool {
    matches!(z, 21..=30 | 39..=48 | 57..=80 | 89..=112)
}

/// La valencia de un átomo donante sin el metal, y la que tendría saturado con su carga.
fn filling(m: &Molecule, atom: usize, metals: &[bool]) -> Option<(i32, i32)> {
    let seen = m.atom(atom);
    let full = match seen.z {
        1 | 9 | 17 | 35 | 53 => 1 - seen.charge.abs(),
        6 | 14 => 4 - seen.charge.abs(),
        7 | 15 | 33 | 51 => 3 + seen.charge,
        8 | 16 | 34 | 52 => 2 + seen.charge,
        5 => 3 - seen.charge,
        _ => return None,
    };
    let own: i32 = m
        .neighbors(atom)
        .iter()
        .filter(|n| !metals[n.atom] && m.bond(n.bond).kind == Link::Covalent)
        .map(|n| m.order(n.bond))
        .sum();
    let own = own + seen.hydrogens.max(0);
    // El azufre de un sulfóxido también tiene un par que dar.
    let full = if matches!(seen.z, 16 | 34 | 52) && seen.charge == 0 && own == 4 { 4 } else { full };
    Some((own, full))
}

/// Lo que cambia la carga dibujada de un donante cuando se va sin los metales a los que se une.
pub fn leaving(m: &Molecule, atom: usize) -> Result<i32, Unsure> {
    let metals: Vec<bool> = m.atoms().iter().map(|atom| is_metal(atom.z)).collect();
    shift(m, atom, &metals)
}

/// Lo que cambia la carga dibujada de un donante cuando el metal se va sin el par compartido.
fn shift(m: &Molecule, atom: usize, metals: &[bool]) -> Result<i32, Unsure> {
    let (own, full) = filling(m, atom, metals).ok_or(Unsure::Valence)?;
    let seen = m.atom(atom);
    let to_metal = || m.neighbors(atom).iter().filter(|n| metals[n.atom]);
    let given = to_metal().any(|n| m.bond(n.bond).kind == Link::Coordination);
    let shared: i32 =
        to_metal().filter(|n| m.bond(n.bond).kind == Link::Covalent).map(|n| m.order(n.bond)).sum();
    // El monóxido de carbono, dibujado con doble o con triple enlace: siempre se va neutro.
    if seen.z == 6 && m.degree(atom) == 1 + to_metal().count() && seen.hydrogens <= 0 {
        let oxygen = m.neighbors(atom).iter().find(|n| m.atom(n.atom).z == 8);
        if let Some(oxygen) = oxygen.filter(|n| m.degree(n.atom) == 1) {
            return Ok(-seen.charge - m.atom(oxygen.atom).charge);
        }
    }
    // Un par entero, dibujado como flecha: el donante ya está completo.
    if given && shared == 0 {
        return if own == full { Ok(0) } else { Err(Unsure::Valence) };
    }
    // Un cloruro con una raya a un metal y una flecha a otro: el par de la flecha es suyo.
    if given && !(shared == 1 && full - own == 1) {
        return Err(Unsure::Valence);
    }
    // Un enlace doble a un carbono es un carbeno: neutro o con dos cargas, según a quién se pregunte.
    if seen.z == 6 && shared > 1 {
        return Err(Unsure::Ligand);
    }
    match full - own {
        // «H₃N–Pt», con una raya corriente: le sobra justo el enlace al metal.
        0 => Ok(0),
        // «H₃N⁺–Pt²⁻» y «Cl–Pt»: el par se va con él.
        free if free == shared => Ok(-shared),
        // Un puente: una raya a cada metal, y una sola es la suya.
        free if free < shared && free > 0 => Ok(-free),
        _ => Err(Unsure::Valence),
    }
}

/// Cuántos átomos y electrones tiene un ligando insaturado que se une por átomos seguidos.
fn haptic(m: &Molecule, atoms: &[usize], site: &[usize]) -> Result<i32, Unsure> {
    let drawn: i32 = atoms.iter().map(|atom| m.atom(*atom).charge).sum();
    // Alilo, dienilo y ciclopentadienilo, aniones por convenio; alqueno, dieno y areno, neutros. Del
    // cicloheptatrienilo y del ciclooctatetraeno hay dos lecturas.
    if site.len() > 6 || site.iter().any(|atom| m.atom(*atom).z != 6) {
        return Err(Unsure::Ligand);
    }
    match (drawn, site.len() % 2) {
        (0, 1) => Ok(-1),
        (0, 0) => Ok(0),
        (-1, 1) => Ok(-1),
        _ => Err(Unsure::Ligand),
    }
}

fn ligand(m: &Molecule, metal: usize, start: usize, metals: &[bool]) -> Ligand {
    let mut seen = vec![start];
    let mut head = 0;
    while head < seen.len() {
        for n in m.neighbors(seen[head]) {
            if !metals[n.atom] && !seen.contains(&n.atom) {
                seen.push(n.atom);
            }
        }
        head += 1;
    }
    seen.sort_by_key(|atom| m.atom_id(*atom));
    let holds = |atom: usize, metal: usize| m.bond_between(atom, metal).is_some();
    let donors: Vec<usize> = seen.iter().copied().filter(|atom| holds(*atom, metal)).collect();
    // Los donantes unidos entre sí forman un solo sitio.
    let mut sites: Vec<Vec<usize>> = Vec::new();
    for donor in &donors {
        let (near, mut apart): (Vec<_>, Vec<_>) =
            sites.into_iter().partition(|site| site.iter().any(|one| holds(*one, *donor)));
        let mut joined: Vec<usize> = near.into_iter().flatten().chain([*donor]).collect();
        joined.sort_by_key(|atom| m.atom_id(*atom));
        apart.push(joined);
        sites = apart;
    }
    sites.sort_by_key(|site| m.atom_id(site[0]));
    let mut bridges: Vec<usize> = (0..m.atom_count())
        .filter(|at| metals[*at] && *at != metal && seen.iter().any(|a| holds(*a, *at)))
        .collect();
    bridges.sort_by_key(|at| m.atom_id(*at));
    let drawn: i32 = seen.iter().map(|atom| m.atom(*atom).charge).sum();
    let mut shifts = Vec::new();
    let bound: Vec<usize> =
        seen.iter().copied().filter(|atom| m.neighbors(*atom).iter().any(|n| metals[n.atom])).collect();
    let charge = match sites.iter().find(|site| site.len() > 1) {
        Some(site) if sites.len() == 1 && bridges.is_empty() => haptic(m, &seen, site),
        Some(_) => Err(Unsure::Ligand),
        // El nitrosilo es NO⁺ o NO⁻ según el ángulo, y el dinitrógeno o el dioxígeno de un extremo, también.
        None if nitrosyl(m, &seen, donors[0]) => Err(Unsure::Ligand),
        None => bound.iter().try_fold(drawn, |all, atom| {
            let by = shift(m, *atom, metals)?;
            shifts.push((*atom, by));
            Ok(all + by)
        }),
    };
    Ligand { atoms: seen, sites, charge, shifts, bridges }
}

/// El monóxido de nitrógeno y el dioxígeno, unidos por un extremo.
fn nitrosyl(m: &Molecule, atoms: &[usize], donor: usize) -> bool {
    let [a, b] = atoms else { return false };
    let other = if *a == donor { *b } else { *a };
    let bare = atoms.iter().all(|atom| m.atom(*atom).hydrogens <= 0);
    bare && matches!((m.atom(donor).z, m.atom(other).z), (7, 8) | (8, 8))
}

/// La esfera de cada metal de la foto.
pub fn spheres(m: &Molecule) -> Vec<Sphere> {
    let metals: Vec<bool> = m.atoms().iter().map(|atom| is_metal(atom.z)).collect();
    let mut out = Vec::new();
    for metal in (0..m.atom_count()).filter(|at| metals[*at] && m.degree(*at) > 0) {
        let mut ligands: Vec<Ligand> = Vec::new();
        for n in m.neighbors(metal).iter().filter(|n| !metals[n.atom]) {
            if !ligands.iter().any(|one| one.atoms.contains(&n.atom)) {
                ligands.push(ligand(m, metal, n.atom, &metals));
            }
        }
        let others: Vec<usize> = m.neighbors(metal).iter().map(|n| n.atom).filter(|at| metals[*at]).collect();
        let oxidation = state(m, metal, &ligands, &others);
        out.push(Sphere { metal, ligands, metals: others, oxidation });
    }
    out.sort_by_key(|one| m.atom_id(one.metal));
    out
}

fn state(m: &Molecule, metal: usize, ligands: &[Ligand], others: &[usize]) -> Result<i32, Unsure> {
    if others.iter().any(|other| m.atom(*other).z != m.atom(metal).z) {
        return Err(Unsure::MetalBond);
    }
    ligands.iter().try_for_each(|one| one.charge.map(|_| ()))?;
    // Con puentes o enlaces entre metales la carga total no dice cuánto toca a cada uno: cada enlace
    // dibujado, sí, mientras el puente sea de un solo átomo por metal.
    let mut state = m.atom(metal).charge + m.atom(metal).hydrogens.max(0);
    for one in ligands {
        if let Some(size) = one.hapticity() {
            // Las rayas a un anillo no son pares compartidos uno a uno.
            debug_assert!(size > 1);
            state -= one.charge?;
            continue;
        }
        for site in &one.sites {
            let atom = site[0];
            let bond = m.bond_between(atom, metal).expect("es un donante");
            let by = one.shifts.iter().find(|(own, _)| *own == atom).map_or(0, |(_, by)| *by);
            let shared = if m.bond(bond).kind == Link::Covalent { m.order(bond) } else { 0 };
            let all: i32 = m
                .neighbors(atom)
                .iter()
                .filter(|n| is_metal(m.atom(n.atom).z) && m.bond(n.bond).kind == Link::Covalent)
                .map(|n| m.order(n.bond))
                .sum();
            // Entre dos metales un cloruro tiene una carga y dos rayas, o una raya y una flecha: no es de
            // ninguno de los dos.
            let arrows = m
                .neighbors(atom)
                .iter()
                .any(|n| is_metal(m.atom(n.atom).z) && m.bond(n.bond).kind == Link::Coordination);
            if (all != shared && -by != all) || (all > 0 && arrows) {
                return Err(Unsure::Ligand);
            }
            state += if -by == all { shared } else { -by };
        }
    }
    Ok(state)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::{Atom, Bond, Policy};

    /// Átomos `(elemento, H, carga)` y enlaces `(a, b, orden)`; orden 0 es una flecha de `a` a `b`.
    fn seen(atoms: &[(&str, i32, i32)], bonds: &[(i64, i64, i32)]) -> Vec<Sphere> {
        let atoms = atoms.iter().enumerate();
        let atoms =
            atoms.map(|(at, (e, h, q))| Atom { hydrogens: *h, charge: *q, ..Atom::new(at as i64 + 1, *e) });
        let bonds = bonds.iter().enumerate().map(|(at, (a, b, order))| {
            let kind = if *order == 0 { Link::Coordination } else { Link::Covalent };
            Bond { kind, ..Bond::new(100 + at as i64, *a, *b, (*order).max(1)) }
        });
        spheres(&Molecule::new(atoms.collect(), bonds.collect(), Policy::WithCoordination))
    }

    fn charges(one: &Sphere) -> Vec<Result<i32, Unsure>> {
        one.ligands.iter().map(|ligand| ligand.charge).collect()
    }

    #[test]
    fn the_same_complex_drawn_four_ways_has_the_same_state() {
        let star = |order: i32| [(2, 1, order), (3, 1, order), (4, 1, 1), (5, 1, 1)];
        for (metal, nitrogen, order) in [(0, 0, 0), (0, 0, 1), (-2, 1, 1)] {
            let atoms =
                [("Pt", 0, metal), ("N", 3, nitrogen), ("N", 3, nitrogen), ("Cl", 0, 0), ("Cl", 0, 0)];
            let all = seen(&atoms, &star(order));
            assert_eq!(charges(&all[0]), [Ok(0), Ok(0), Ok(-1), Ok(-1)], "{metal} {nitrogen} {order}");
            assert_eq!(all[0].oxidation, Ok(2));
            assert_eq!(all[0].sites(), 4);
        }
        // Con los iones separados y flechas.
        let atoms = [("Pt", 0, 2), ("N", 3, 0), ("N", 3, 0), ("Cl", 0, -1), ("Cl", 0, -1)];
        let all = seen(&atoms, &[(2, 1, 0), (3, 1, 0), (4, 1, 0), (5, 1, 0)]);
        assert_eq!(all[0].oxidation, Ok(2));
    }

    #[test]
    fn carbonyls_oxides_and_hydrides() {
        // Ni(CO)4, dibujado M–C≡O⁺, M=C=O y M←C≡O.
        for (order, inside, carbon, oxygen) in [(1, 3, 0, 1), (2, 2, 0, 0), (0, 3, -1, 1)] {
            let mut atoms = vec![("Ni", 0, -4 * i32::from(order == 1))];
            let mut bonds = Vec::new();
            for at in 0..4 {
                atoms.extend([("C", 0, carbon), ("O", 0, oxygen)]);
                bonds.extend([(2 * at + 2, 1, order), (2 * at + 2, 2 * at + 3, inside)]);
            }
            let all = seen(&atoms, &bonds);
            assert!(charges(&all[0]).iter().all(|one| *one == Ok(0)), "{order}: {:?}", all[0]);
            assert_eq!(all[0].oxidation, Ok(0), "{order}");
        }
        let permanganate = [("Mn", 0, 0), ("O", 0, 0), ("O", 0, 0), ("O", 0, 0), ("O", 0, -1)];
        let all = seen(&permanganate, &[(1, 2, 2), (1, 3, 2), (1, 4, 2), (1, 5, 1)]);
        assert_eq!(all[0].oxidation, Ok(7));
    }

    #[test]
    fn a_chelate_has_one_ligand_and_two_sites() {
        // N–C–C–N unido por los dos nitrógenos.
        let atoms = [("Co", 0, 3), ("N", 2, 0), ("C", 2, 0), ("C", 2, 0), ("N", 2, 0)];
        let all = seen(&atoms, &[(2, 1, 0), (5, 1, 0), (2, 3, 1), (3, 4, 1), (4, 5, 1)]);
        assert_eq!(all[0].ligands.len(), 1);
        assert_eq!((all[0].ligands[0].denticity(), all[0].ligands[0].hapticity()), (2, None));
        assert_eq!(all[0].oxidation, Ok(3));
    }

    #[test]
    fn what_the_drawing_does_not_decide_stays_undecided() {
        // Un carbeno, un nitrosilo y un enlace entre metales distintos.
        let all = seen(&[("W", 0, 0), ("C", 2, 0)], &[(1, 2, 2)]);
        assert_eq!(all[0].oxidation, Err(Unsure::Ligand));
        let all = seen(&[("Fe", 0, 0), ("N", 0, 0), ("O", 0, 0)], &[(1, 2, 1), (2, 3, 2)]);
        assert_eq!(all[0].oxidation, Err(Unsure::Ligand));
        let all = seen(&[("Fe", 0, 0), ("Co", 0, 0)], &[(1, 2, 1)]);
        assert_eq!(all[0].oxidation, Err(Unsure::MetalBond));
        // Dos metales iguales con un cloruro entre los dos.
        let all = seen(&[("Pd", 0, 0), ("Pd", 0, 0), ("Cl", 0, 0)], &[(1, 3, 1), (2, 3, 1)]);
        assert_eq!(all[0].ligands[0].bridges, [1]);
        assert_eq!(all[0].oxidation, Err(Unsure::Ligand));
        // Con una raya y una flecha tampoco se reparte.
        let all = seen(&[("Pd", 0, 0), ("Pd", 0, 0), ("Cl", 0, 0)], &[(1, 3, 1), (3, 2, 0)]);
        assert!(all.iter().all(|one| one.oxidation.is_err()));
    }

    #[test]
    fn ferrocene_has_two_haptic_ligands() {
        let mut atoms = vec![("Fe", 0, 0)];
        let mut bonds = Vec::new();
        for ring in 0..2 {
            for at in 0..5 {
                let own = 2 + 5 * ring + at;
                atoms.push(("C", 1, 0));
                bonds.push((own, 2 + 5 * ring + (at + 1) % 5, 1));
                bonds.push((1, own, 1));
            }
        }
        let all = seen(&atoms, &bonds);
        assert_eq!(all[0].ligands.len(), 2);
        assert!(all[0].ligands.iter().all(|one| one.hapticity() == Some(5) && one.charge == Ok(-1)));
        assert_eq!(all[0].oxidation, Ok(2));
    }
}
