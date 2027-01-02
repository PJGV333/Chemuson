//! Los oxoácidos con varios átomos centrales iguales en fila (P-67.2) y el orden entre todos los
//! oxoácidos (P-42.3 a P-42.5).

use std::cmp::Reverse;

use super::{around, oxo_parts, Characteristic, Doubled, Function, Joined, Near, Oxo};
use crate::Molecule;

/// Un oxoácido de dos o más centros: «difosfórico», «hipodifosforoso», «trisulfúrico».
#[derive(Clone, Debug)]
pub struct PolyAcid {
    /// Los centros en su orden, con lo que llevan aparte de lo que los une.
    pub centers: Vec<Oxo>,
    /// Lo que hay entre cada uno y el siguiente; nada, si se unen entre sí: «hipo».
    pub bridges: Vec<usize>,
}

impl PolyAcid {
    /// Si los centros se unen entre sí, sin nada en medio.
    pub fn is_hypo(&self) -> bool {
        self.bridges.is_empty()
    }

    /// Los átomos del grupo, sin los sustituyentes de sus centros.
    pub fn atoms(&self) -> Vec<usize> {
        let mut atoms: Vec<usize> = self.centers.iter().map(|one| one.center).collect();
        atoms.extend(&self.bridges);
        for one in &self.centers {
            atoms.extend(one.doubles.iter().map(|double| double.1));
            atoms.extend(one.chalcogens.iter().map(|single| single.0));
            atoms.extend(one.halides.iter().chain(&one.amines));
        }
        atoms
    }
}

/// Un átomo que puede ser uno de los centros de la fila.
fn is_center(near: &Near, atom: usize, z: u8) -> bool {
    near.z(atom) == z
        && !near.ring(atom)
        && near.charged(atom, 0)
        // Un azufre sin dobles es un puente, y no un centro: «2-tiodisulfúrico».
        && (!matches!(z, 16 | 34 | 52) || near.links(atom).iter().any(|(_, order)| *order == 2))
}

/// A qué centros está unido éste, con el puente que haya en medio.
fn joined_to(near: &Near, center: usize) -> Vec<(usize, Option<usize>)> {
    let z = near.z(center);
    let mut out = Vec::new();
    for (next, order) in near.links(center) {
        if order != 1 {
            continue;
        }
        if is_center(near, next, z) {
            out.push((next, None));
        } else if matches!(near.z(next), 7 | 8 | 16) && !near.ring(next) {
            let far = near.beyond(next, center).filter(|far| is_center(near, *far, z));
            out.extend(far.map(|far| (far, Some(next))));
        }
    }
    out
}

/// El poliácido del que `center` es uno de los centros, o nada si no lo es o si lo que lleva no se dice
/// con esta nomenclatura. Empieza siempre por el extremo de índice más bajo.
pub fn polyacid(m: &Molecule, center: usize) -> Option<PolyAcid> {
    let near = Near { m, second: &[] };
    let z = near.z(center);
    if !matches!(z, 5 | 14 | 15 | 16 | 33 | 34 | 51 | 52) || !is_center(&near, center, z) {
        return None;
    }
    // Todos los de la fila, desde un extremo.
    let mut seen = vec![center];
    let mut at = 0;
    while at < seen.len() {
        let next: Vec<usize> = joined_to(&near, seen[at]).iter().map(|one| one.0).collect();
        seen.extend(next.into_iter().filter(|one| !seen.contains(one)).collect::<Vec<_>>());
        at += 1;
    }
    let first = seen.iter().copied().filter(|c| joined_to(&near, *c).len() == 1).min()?;
    let (mut row, mut bridges) = (vec![first], Vec::new());
    while let Some((next, bridge)) =
        joined_to(&near, row[row.len() - 1]).into_iter().find(|one| !row.contains(&one.0))
    {
        if joined_to(&near, next).len() > 2 {
            return None;
        }
        row.push(next);
        bridges.extend(bridge);
    }
    let hypo = bridges.is_empty();
    let even = if hypo { row.len() == 2 } else { bridges.len() + 1 == row.len() };
    if row.len() != seen.len() || !even {
        return None;
    }
    let centers: Vec<Oxo> = row
        .iter()
        .map(|c| {
            let inside: Vec<usize> = near
                .links(*c)
                .into_iter()
                .map(|one| one.0)
                .filter(|next| bridges.contains(next) || row.contains(next))
                .collect();
            around(&near, *c, &inside)
        })
        .collect::<Option<_>>()?;
    let acid = PolyAcid { centers, bridges };
    (is_regular(&near, z, &acid) && is_said(&near, &acid)).then_some(acid)
}

/// Todos los centros, con los mismos dobles y los mismos sustituyentes, y los sitios de los «–OH» llenos.
fn is_regular(near: &Near, z: u8, acid: &PolyAcid) -> bool {
    let (doubles, own) = (acid.centers[0].doubles.len(), acid.centers[0].own());
    let last = acid.centers.len() - 1;
    let known = match z {
        15 | 33 | 51 => doubles < 2 && own < 2,
        // «Disulfuroso» es otro ácido en la nomenclatura inorgánica (P-67.3.2).
        16 | 34 | 52 => own == 0 && (doubles == 2 || doubles == 1 && acid.is_hypo()),
        5 => doubles == 0 && own < 2 && last == 1,
        _ => doubles == 0 && own == 0 && last == 1 && !acid.is_hypo(),
    };
    let places = match z {
        5 => 3,
        14 => 4,
        16 | 34 | 52 => 2,
        _ => 3,
    };
    known
        && acid.centers.iter().enumerate().all(|(at, one)| {
            let links = if at == 0 || at == last { 1 } else { 2 };
            let singles = one.chalcogens.len() + one.halides.len() + one.amines.len();
            one.hydrazines.is_empty()
                && one.doubles.len() == doubles
                && one.own() == own
                && singles + own + links == places
        })
        && acid.bridges.iter().all(|one| near.z(*one) != 7 || near.links(*one).len() == 2)
}

/// Lo que esta nomenclatura dice sin ambigüedad: los sitios, todos con oxígeno, o todos con el mismo
/// halógeno o con amidas; y los isótopos no tienen dónde ponerse.
fn is_said(near: &Near, acid: &PolyAcid) -> bool {
    let all = |of: fn(&Oxo) -> usize| acid.centers.iter().map(of).sum::<usize>();
    let (oxygens, halides, amines) =
        (all(|one| one.chalcogens.len()), all(|one| one.halides.len()), all(|one| one.amines.len()));
    let single = [oxygens, halides, amines].iter().filter(|count| **count > 0).count() == 1;
    let plain = acid.centers.iter().all(|one| {
        one.chalcogens.iter().all(|single| single.1 == Joined::Oxygen)
            && one.doubles.iter().all(|double| matches!(double.0, Doubled::Oxygen | Doubled::Sulfur))
    });
    // «–SH» y «=S» se cambian uno por otro: con un ácido haría falta decir en cuál está.
    let sulfurs = acid.centers.iter().any(|one| one.doubles.iter().any(|d| d.0 == Doubled::Sulfur));
    let free = acid.centers.iter().any(|one| one.chalcogens.iter().any(|single| single.2.is_none()));
    let element = acid.centers.first().and_then(|one| one.halides.first()).map(|one| near.z(*one));
    let alike = acid
        .centers
        .iter()
        .flat_map(|one| &one.halides)
        .all(|one| near.halogen(*one) && Some(near.z(*one)) == element);
    let light = acid.atoms().iter().all(|atom| near.m.atom(*atom).isotope.is_none_or(|mass| mass == 0));
    single && plain && placed(near, acid) && !(sulfurs && free) && alike && light
}

/// «Hidrogenodifosfato» no dice en qué centro está cada carga. Sólo vale si da lo mismo: si no hay manera de
/// repartirlas que no sea ésta o su reflejo en una fila de centros sin nada puesto.
fn placed(near: &Near, acid: &PolyAcid) -> bool {
    let free = |one: &Oxo| {
        let ends = || one.chalcogens.iter().filter(|single| single.2.is_none());
        (ends().filter(|single| near.m.atom(single.0).charge < 0).count(), ends().count())
    };
    let own: Vec<(usize, usize)> = acid.centers.iter().map(free).collect();
    let here: Vec<usize> = own.iter().map(|one| one.0).collect();
    let total: usize = here.iter().sum();
    let bare = acid.centers.iter().all(|one| {
        one.bodies.is_empty()
            && one.chalcogens.iter().all(|single| single.2.is_none())
            && one.doubles.iter().all(|double| double.0 == Doubled::Oxygen)
    });
    let mirrored: Vec<usize> = here.iter().rev().copied().collect();
    // Todos los repartos, de centro en centro. Un polifosfato largo tiene demasiados: no se dice.
    let mut open: Vec<Vec<usize>> = vec![Vec::new()];
    for (_, places) in &own {
        open = open
            .iter()
            .flat_map(|row| (0..=*places).map(move |count| [&row[..], &[count]].concat()))
            .collect();
        open.retain(|row| row.iter().sum::<usize>() <= total);
        if open.len() > 200 {
            return false;
        }
    }
    open.iter()
        .filter(|row| row.iter().sum::<usize>() == total)
        .all(|row| *row == here || bare && *row == mirrored)
}

/// El poliácido como progenitor, una sola vez: desde su primer centro.
pub(super) fn own_parent(near: &Near, center: usize, acid: &PolyAcid) -> Option<Characteristic> {
    if acid.centers[0].center != center {
        return None;
    }
    let singles = || acid.centers.iter().flat_map(|one| &one.chalcogens);
    let has =
        |charge: i32| singles().any(|(atom, _, far)| far.is_none() && near.m.atom(*atom).charge == charge);
    let function = if has(-1) {
        Function::OxoAnion
    } else if has(0) {
        Function::OxoAcid
    } else if singles().next().is_some() {
        Function::OxoEster
    } else if acid.centers.iter().any(|one| !one.halides.is_empty()) {
        Function::OxoHalide
    } else {
        Function::OxoAmide
    };
    Some(Characteristic {
        function,
        swap: Default::default(),
        center,
        inside: false,
        hangs: Vec::new(),
        atoms: acid.atoms(),
    })
}

/// El orden entre oxoácidos de la misma clase: los que admiten sustituyentes en el centro, los que no y
/// los de un solo «–OH»; en cada uno, el elemento, cuántos centros, si van con algo en medio, cuántos
/// «–OH», el estado de oxidación (P-42.3 a P-42.5) y los calcógenos, oxígeno primero. Menor es mejor.
pub type AcidOrder = (u8, usize, Reverse<usize>, bool, Reverse<usize>, Reverse<usize>, Vec<u8>);

pub fn acid_order(m: &Molecule, group: &Characteristic) -> AcidOrder {
    const SUBSTITUTABLE: [u8; 5] = [7, 15, 33, 51, 5];
    const FULL: [u8; 8] = [15, 33, 51, 14, 5, 16, 34, 52];
    const HALOGENS: [u8; 5] = [7, 9, 17, 35, 53];
    let z = m.atom(group.center).z;
    let (centers, hypo) = match polyacid(m, group.center) {
        Some(acid) => (acid.centers.clone(), acid.is_hypo()),
        None => (oxo_parts(m, group.center).into_iter().collect(), false),
    };
    let own = centers.first().is_some_and(|one| one.own() > 0);
    let (class, all) = match () {
        _ if centers.is_empty() => (2, &HALOGENS[..]),
        _ if own => (0, &SUBSTITUTABLE[..]),
        _ => (1, &FULL[..]),
    };
    let element = all.iter().position(|one| *one == z).unwrap_or(all.len());
    let singles = |one: &Oxo| one.chalcogens.len() + one.halides.len() + one.amines.len();
    let places = centers.iter().map(singles).sum();
    let doubles = centers.iter().map(|one| one.doubles.len()).sum();
    let mut chalcogens: Vec<u8> = Vec::new();
    for one in &centers {
        let double = |kind: &Doubled| match kind {
            Doubled::Oxygen => 0,
            Doubled::Sulfur => 2,
            Doubled::Selenium => 3,
            Doubled::Tellurium => 4,
            _ => 5,
        };
        chalcogens.extend(one.doubles.iter().map(|kind| double(&kind.0)));
        chalcogens.extend(one.chalcogens.iter().map(|single| match single.1 {
            Joined::Oxygen => 0,
            Joined::Peroxy => 1,
            Joined::Sulfur => 2,
            Joined::Selenium => 3,
            Joined::Tellurium => 4,
        }));
    }
    chalcogens.sort_unstable();
    (class, element, Reverse(centers.len()), hypo, Reverse(places), Reverse(doubles), chalcogens)
}
