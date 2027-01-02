//! Los hidruros progenitores acíclicos que no son sólo de carbono (P-21.1, P-21.2, P-51.4.1): un
//! heteroátomo solo, varios iguales seguidos, dos que se alternan, y las cadenas de carbono con cuatro o
//! más heterounidades dentro, que se nombran por reemplazo.
//!
//! Aquí sólo se dice **qué** átomos pueden ser uno de ellos. Cuál manda lo decide
//! [`characteristic::senior_parents`](crate::characteristic::senior_parents), con P-44.

use crate::characteristic::polyacids::polyacid;
use crate::characteristic::{chain_carbons, Characteristic, Function};
use crate::graph::Molecule;

/// P-41 y P-44.1.2: qué átomo hace más antiguo a su hidruro. El carbono, el último.
const SENIOR: [u8; 23] =
    [7, 15, 33, 51, 83, 14, 32, 50, 82, 5, 13, 31, 49, 81, 8, 16, 34, 52, 9, 17, 35, 53, 6];

/// P-44.3 (c) y P-15.4.1.2: entre cadenas, y para numerarlas.
pub const REPLACING: [u8; 22] =
    [9, 17, 35, 53, 8, 16, 34, 52, 7, 15, 33, 51, 83, 14, 32, 50, 82, 5, 13, 31, 49, 81];

/// Cuántas heterounidades hacen falta para el nombre de reemplazo (P-51.4.1.1).
const UNITS: usize = 4;

/// Cuántos caminos se miran como mucho.
const PATHS: usize = 20_000;

/// Lo que es una cadena de éstas.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Carbon,
    /// Un solo átomo, o varios del mismo elemento.
    Same(u8),
    /// «Disiloxano», «ditioxano»: los de las puntas y los de en medio.
    Alternating(u8, u8),
    /// Con «oxa», «aza», «sila»…
    Replaced,
}

/// Qué es una cadena por sus elementos.
pub fn kind(m: &Molecule, atoms: &[usize]) -> Kind {
    let z = |at: usize| m.atom(atoms[at]).z;
    let carbons = (0..atoms.len()).filter(|at| z(*at) == 6).count();
    if carbons == atoms.len() {
        Kind::Carbon
    } else if carbons > 0 {
        Kind::Replaced
    } else if (0..atoms.len()).all(|at| z(at) == z(0)) {
        Kind::Same(z(0))
    } else {
        Kind::Alternating(z(0), z(1))
    }
}

/// El puesto del átomo más antiguo de un esqueleto (P-44.1.2).
pub fn senior_atom(m: &Molecule, atoms: &[usize]) -> usize {
    let rank = |atom: &usize| SENIOR.iter().position(|z| *z == m.atom(*atom).z).unwrap_or(SENIOR.len());
    atoms.iter().map(rank).min().unwrap_or(SENIOR.len())
}

/// P-44.3: cuántos heteroátomos, cuántos átomos, y cuántos de cada elemento. Mayor es mejor.
pub fn length_order(m: &Molecule, atoms: &[usize]) -> (usize, usize, Vec<usize>) {
    let of = |z: u8| atoms.iter().filter(|atom| m.atom(**atom).z == z).count();
    let each: Vec<usize> = REPLACING.iter().map(|z| of(*z)).collect();
    (each.iter().sum(), atoms.len(), each)
}

/// Los átomos que pueden ser de una de estas cadenas.
#[derive(Clone, Debug)]
pub struct Pool {
    hetero: Vec<bool>,
    carbon: Vec<bool>,
    /// Los que tienen carga o electrones desapareados: uno solo ya es progenitor.
    centers: Vec<bool>,
    /// Si hay heteroátomos de sobra para un nombre de reemplazo.
    enough: bool,
}

struct Chains<'a> {
    m: &'a Molecule,
    hetero: Vec<bool>,
    carbon: Vec<bool>,
    centers: Vec<bool>,
    steps: usize,
}

/// Las cadenas que no son sólo de carbono, y si están todas.
pub fn acyclic(
    m: &Molecule,
    found: &[Characteristic],
    principal: &[Characteristic],
) -> (Vec<Vec<usize>>, bool) {
    let pool = Pool::new(m, found, principal);
    let mut search = Chains::new(m, &pool);
    let suffixed = |path: &[usize]| {
        principal.iter().any(|group| !group.inside && group.hangs.iter().any(|atom| path.contains(atom)))
    };
    let mut out = search.same(&suffixed);
    out.extend(search.alternating());
    if pool.enough {
        out.extend(search.replaced(None));
    }
    (out, search.steps < PATHS)
}

impl Pool {
    pub fn new(m: &Molecule, found: &[Characteristic], principal: &[Characteristic]) -> Pool {
        let mut centers = vec![false; m.atom_count()];
        let own = |one: &&Characteristic| one.function.is_center() || one.function == Function::SkeletalOxide;
        for group in found.iter().filter(own) {
            centers[group.center] = m.atom(group.center).z != 6 && !m.rings().atom_in_ring[group.center];
        }
        let fits = |atom: usize| centers[atom] || eligible(m, atom, &centers);
        let mut hetero: Vec<bool> = (0..m.atom_count()).map(fits).collect();
        for group in found {
            // El centro de un oxoácido es del ácido, y lo que forma el sufijo no es del esqueleto; las
            // aminas de dentro de una cadena sí (P-51.4.1.2).
            // Uno de varios centros, si no es el principal, es un hidruro: «difosfoxan-1-ilo» (P-67.2.6).
            if group.function.is_oxoacid() && polyacid(m, group.center).is_none() {
                hetero[group.center] = false;
            }
            if principal.contains(group) && group.function != Function::Amine {
                group.atoms.iter().for_each(|atom| hetero[*atom] = false);
            }
        }
        let inner = |atom: &usize| hetero[*atom] && (m.neighbors(*atom).len() > 1 || closes(m.atom(*atom).z));
        let enough = (0..m.atom_count()).filter(inner).count() >= UNITS;
        Pool { carbon: chain_carbons(m, found, principal), hetero, centers, enough }
    }

    /// Las cadenas de reemplazo de un sustituyente: las que pasan por `s` sin volver por `p`.
    pub fn replaced(&self, m: &Molecule, p: usize, s: usize) -> Vec<Vec<usize>> {
        if !self.enough {
            return Vec::new();
        }
        let mut search = Chains::new(m, self);
        (search.hetero[p], search.carbon[p]) = (false, false);
        search.replaced(Some(s))
    }

    /// Las cadenas de heteroátomos de un sustituyente, iguales o alternados, que pasan por `s`.
    pub fn hetero(&self, m: &Molecule, p: usize, s: usize) -> Vec<Vec<usize>> {
        if !self.hetero[s] || !m.neighbors(s).iter().any(|n| n.atom != p && self.hetero[n.atom]) {
            return Vec::new();
        }
        let mut search = Chains::new(m, self);
        if let Some(from) = search.hetero.get_mut(p) {
            *from = false;
        }
        let mut out = search.same(&|path: &[usize]| path.len() == 2);
        out.extend(search.alternating());
        out.retain(|path| path.len() > 1 && path.contains(&s));
        out
    }
}

impl<'a> Chains<'a> {
    fn new(m: &'a Molecule, pool: &Pool) -> Chains<'a> {
        Chains {
            m,
            hetero: pool.hetero.clone(),
            carbon: pool.carbon.clone(),
            centers: pool.centers.clone(),
            steps: 0,
        }
    }

    fn z(&self, atom: usize) -> u8 {
        self.m.atom(atom).z
    }

    fn near(&self, atom: usize) -> Vec<usize> {
        self.m.neighbors(atom).iter().map(|n| n.atom).filter(|other| self.z(*other) != 1).collect()
    }

    /// Todos los caminos que no se pueden alargar por enlaces que cumplan `step`, desde cada átomo de
    /// `starts`, una vez cada uno.
    fn paths(&mut self, starts: &[usize], step: &dyn Fn(&Chains, usize, usize) -> bool) -> Vec<Vec<usize>> {
        let mut out = Vec::new();
        for start in starts {
            let mut open = vec![vec![*start]];
            while let Some(path) = open.pop() {
                self.steps += 1;
                if self.steps >= PATHS {
                    return out;
                }
                let last = path[path.len() - 1];
                let near = self.near(last).into_iter();
                let next: Vec<usize> =
                    near.filter(|other| !path.contains(other) && step(self, last, *other)).collect();
                if next.is_empty() {
                    // Desde un extremo sólo, no hay otra vez la misma vista al revés.
                    if starts.len() == 1 || path[0] <= last {
                        out.push(path);
                    }
                    continue;
                }
                open.extend(next.into_iter().map(|other| [&path[..], &[other]].concat()));
            }
        }
        out
    }

    /// Los de un solo elemento. Dos calcógenos seguidos no son progenitor —«(metildisulfanil)metano»—
    /// salvo si llevan el sufijo —«metildisulfanol»—.
    fn same(&mut self, wanted: &dyn Fn(&[usize]) -> bool) -> Vec<Vec<usize>> {
        let step = |one: &Chains, a: usize, b: usize| one.hetero[b] && one.z(a) == one.z(b);
        let ends = self.ends(&step);
        let found = self.paths(&ends, &step);
        let fits = |path: &Vec<usize>| match (self.z(path[0]), path.len()) {
            (_, 1) if self.centers[path[0]] => true,
            (7, count) => count > 1,
            (9 | 17 | 35 | 53, count) => count == 1,
            (16 | 34 | 52, 1) => sulfane(self.m, path[0]) || wanted(path),
            (8 | 16 | 34 | 52, count) => count > 2 || (count == 2 && wanted(path)),
            _ => true,
        };
        found.into_iter().filter(fits).collect()
    }

    /// Los átomos desde los que una cadena no sigue hacia los dos lados.
    fn ends(&self, step: &dyn Fn(&Chains, usize, usize) -> bool) -> Vec<usize> {
        let fits = |atom: &usize| {
            self.hetero[*atom] && self.near(*atom).into_iter().filter(|o| step(self, *atom, *o)).count() < 2
        };
        (0..self.m.atom_count()).filter(fits).collect()
    }

    /// P-21.2.3.1: dos elementos que se alternan, con el que va detrás en las puntas. El nitrógeno es una
    /// amina del otro.
    fn alternating(&mut self) -> Vec<Vec<usize>> {
        let order = |z: u8| REPLACING.iter().position(|one| *one == z).unwrap_or(REPLACING.len());
        let mut out = Vec::new();
        let starts: Vec<usize> =
            (0..self.m.atom_count()).filter(|atom| self.hetero[*atom] && !halogen(self.z(*atom))).collect();
        for start in starts {
            let outer = self.z(start);
            let mut middles: Vec<u8> = self.near(start).iter().map(|o| self.z(*o)).collect();
            middles.sort_unstable();
            middles.dedup();
            for middle in middles.into_iter().filter(|z| *z != 7 && !halogen(*z) && order(*z) < order(outer))
            {
                let step = move |one: &Chains, a: usize, b: usize| {
                    let other = if one.z(a) == outer { middle } else { outer };
                    one.hetero[b]
                        && one.z(b) == other
                        && one.m.neighbors(b).len() > usize::from(other == middle)
                };
                for mut path in self.paths(&[start], &step) {
                    if self.z(path[path.len() - 1]) == middle {
                        path.pop();
                    }
                    out.push(path);
                }
            }
        }
        out.retain(|path| path.len() > 2);
        // Uno contenido en otro no es el esqueleto entero.
        let whole: Vec<Vec<usize>> = out.clone();
        out.retain(|path| !whole.iter().any(|o| o.len() > path.len() && path.iter().all(|a| o.contains(a))));
        for path in &mut out {
            if path[0] > path[path.len() - 1] {
                path.reverse();
            }
        }
        out.sort();
        out.dedup();
        out
    }

    /// P-51.4.1: cadenas con algún carbono y cuatro o más heterounidades, acabadas en carbono o en un
    /// elemento de los grupos 13 a 15 que no sea nitrógeno.
    fn replaced(&mut self, through: Option<usize>) -> Vec<Vec<usize>> {
        let step = |one: &Chains, _: usize, b: usize| (one.hetero[b] && !halogen(one.z(b))) || one.carbon[b];
        let mut found = match through {
            None => {
                let end = |atom: &usize| {
                    step(self, *atom, *atom)
                        && self.near(*atom).into_iter().filter(|o| step(self, *atom, *o)).count() < 2
                };
                let starts: Vec<usize> = (0..self.m.atom_count()).filter(end).collect();
                self.paths(&starts, &step)
            }
            Some(s) => self.through(s, &step),
        };
        for path in &mut found {
            while path.last().is_some_and(|atom| !closes(self.z(*atom))) {
                path.pop();
            }
            while path.first().is_some_and(|atom| !closes(self.z(*atom))) {
                path.remove(0);
            }
        }
        found.retain(|path| {
            through.is_none_or(|s| path.contains(&s))
                && path.iter().any(|atom| self.z(*atom) == 6)
                && self.units(path).is_some_and(|units| units >= UNITS)
        });
        found.sort();
        found.dedup();
        found
    }

    /// Los caminos que pasan por un átomo.
    fn through(&mut self, s: usize, step: &dyn Fn(&Chains, usize, usize) -> bool) -> Vec<Vec<usize>> {
        let mut arms: Vec<Vec<usize>> = Vec::new();
        let mut open = vec![vec![s]];
        while let Some(path) = open.pop() {
            self.steps += 1;
            if self.steps >= PATHS {
                break;
            }
            let last = path[path.len() - 1];
            let near = self.near(last).into_iter();
            let next: Vec<usize> = near.filter(|o| !path.contains(o) && step(self, last, *o)).collect();
            if next.is_empty() {
                arms.push(path);
            } else {
                open.extend(next.into_iter().map(|other| [&path[..], &[other]].concat()));
            }
        }
        let mut out = arms.clone();
        // Cuentan como los demás: si no caben, quien pregunta sabe que no se miraron todas.
        self.steps += arms.len() * arms.len() / 2;
        if self.steps >= PATHS {
            return out;
        }
        for (at, one) in arms.iter().enumerate() {
            for two in &arms[at + 1..] {
                if one.len() > 1 && two.len() > 1 && one[1] != two[1] {
                    out.push(one.iter().rev().chain(&two[1..]).copied().collect());
                }
            }
        }
        out
    }

    /// Cuántas heterounidades tiene una cadena (P-51.4.1.1), o nada si lleva dentro un hidruro que es
    /// progenitor por sí mismo, como el trisulfano.
    fn units(&self, path: &[usize]) -> Option<usize> {
        let z: Vec<u8> = path.iter().map(|atom| self.z(*atom)).collect();
        let order = |z: u8| REPLACING.iter().position(|one| *one == z).unwrap_or(REPLACING.len());
        let (mut at, mut units) = (0, 0);
        while at < z.len() {
            if z[at] == 6 {
                at += 1;
                continue;
            }
            let same = z[at..].iter().take_while(|one| **one == z[at]).count();
            if same > 2 && matches!(z[at], 7 | 8 | 16 | 34 | 52) {
                return None;
            }
            // «–SiH2–O–SiH2–» es una sola unidad; «–O–SiH2–O–», tres.
            let mut run = same;
            if same == 1 {
                while z.get(at + run + 1) == Some(&z[at])
                    && !matches!(z[at + run], 6 | 7)
                    && z[at + run] == z[at + 1]
                    && order(z[at + run]) < order(z[at])
                {
                    run += 2;
                }
            }
            units += 1;
            at += run;
        }
        Some(units)
    }
}

/// Un azufre con más enlaces de los suyos que no es un sulfóxido ni una sulfona, que se dicen con
/// «sulfinil» y «sulfonil» (P-63.6): «tetrametoxi-λ⁴-sulfano», «dimetil(metilideno)-λ⁴-sulfano».
fn sulfane(m: &Molecule, atom: usize) -> bool {
    let near = m.neighbors(atom);
    let doubles: Vec<usize> = near.iter().filter(|n| m.order(n.bond) == 2).map(|n| n.atom).collect();
    let singles = near.len() - doubles.len();
    let oxo = |x: &usize| matches!(m.atom(*x).z, 8 | 16 | 34 | 52) && m.neighbors(*x).len() == 1;
    // Con sus hidrógenos, pero sin contar dos veces los que están dibujados.
    let hidden = m.atom(atom).hydrogens.max(0) as usize;
    let many = singles + 2 * doubles.len() + hidden > 2;
    many && !(singles <= 2 && !doubles.is_empty() && doubles.iter().all(oxo))
}

fn halogen(z: u8) -> bool {
    matches!(z, 9 | 17 | 35 | 53)
}

/// Los oxígenos de un `–XO`, `–XO2` o `–XO3`, que son prefijos obligados (P-61.3.2.3).
pub fn halosyl(m: &Molecule, atom: usize) -> Option<Vec<usize>> {
    let near = m.neighbors(atom);
    let oxygens: Vec<usize> = near.iter().filter(|n| m.order(n.bond) == 2).map(|n| n.atom).collect();
    let plain = |x: &usize| {
        let seen = m.atom(*x);
        seen.z == 8 && seen.charge == 0 && !seen.radical && m.neighbors(*x).len() == 1
    };
    let seen = m.atom(atom);
    let right = halogen(seen.z)
        && seen.charge == 0
        && !seen.radical
        && seen.hydrogens <= 0
        && near.len() == oxygens.len() + 1
        && (1..4).contains(&oxygens.len())
        && oxygens.iter().all(plain);
    right.then_some(oxygens)
}

/// Lo que puede cerrar una cadena de reemplazo (P-15.4.3.1).
fn closes(z: u8) -> bool {
    !matches!(z, 7 | 8 | 16 | 34 | 52)
}

/// Un heteroátomo neutro fuera de los anillos que puede ser de un hidruro: no el de un nitro, una azida,
/// un nitrilo o un isocianato, que se dicen enteros.
fn eligible(m: &Molecule, atom: usize, centers: &[bool]) -> bool {
    let seen = m.atom(atom);
    // Un halógeno es hidruro si lleva tres enlaces o más: «dicloro(metil)-λ³-yodano» (P-68.5.1). Con
    // sus oxígenos y nada más es un prefijo: «yodosilo».
    let near = m.neighbors(atom);
    let bound = near.iter().map(|n| m.order(n.bond)).sum::<i32>() + seen.hydrogens.max(0);
    if !REPLACING.contains(&seen.z)
        || (halogen(seen.z) && (bound < 3 || halosyl(m, atom).is_some()))
        || seen.charge != 0
        || seen.radical
        || m.rings().atom_in_ring[atom]
    {
        return false;
    }
    let doubles: Vec<usize> = near.iter().filter(|n| m.order(n.bond) == 2).map(|n| n.atom).collect();
    let organic = matches!(seen.z, 7 | 8 | 16 | 34 | 52);
    // «Disilino»: un triple entre dos del grupo 14.
    let triple = |n: &crate::graph::Neighbor| {
        m.order(n.bond) > 2 && !(matches!(seen.z, 14 | 32 | 50) && m.atom(n.atom).z == seen.z)
    };
    if near.iter().any(|n| triple(n) || (organic && m.atom(n.atom).charge != 0 && !centers[n.atom])) {
        return false;
    }
    match seen.z {
        7 => {
            let cumulated = |other: &usize| {
                m.neighbors(*other).iter().filter(|n| m.order(n.bond) == 2).count() > 1
                    || matches!(m.atom(*other).z, 8 | 16)
            };
            doubles.len() < 2 && !doubles.iter().any(cumulated)
        }
        8 | 16 | 34 | 52 => near.iter().all(|n| m.atom(n.atom).z == 6 || m.order(n.bond) == 1 || seen.z != 8),
        _ => true,
    }
}
