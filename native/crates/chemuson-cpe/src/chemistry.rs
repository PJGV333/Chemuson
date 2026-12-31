//! Lo electrónico: electrones de valencia, pares libres, hibridación,
//! insaturación y aromaticidad por el criterio de Hückel.
//!
//! Aquí se cuenta, no se adivina. Cuando un átomo no es del grupo principal
//! —un metal de transición, un lantánido— el conteo de pares libres no
//! significa lo que significa en el carbono, y el motor lo dice en vez de
//! devolver un número que nadie debería usar.

use crate::cycles::Ring;
use crate::graph::Molecule;
use crate::Origin;

/// Electrones de valencia de un elemento del grupo principal.
///
/// `None` para los bloques d y f: contarlos como si fueran del grupo
/// principal daría pares libres e hibridaciones falsas. También lo es para el
/// grupo 12 y para los superpesados del bloque p (113 a 118), cuya química no
/// permite dar por bueno el patrón de su grupo.
pub fn valence_electrons(z: u8) -> Option<i32> {
    let group = match z {
        1 => 1,
        2 => 2,
        3..=10 => z as i32 - 2,
        11..=18 => z as i32 - 10,
        19 | 20 => z as i32 - 18,
        31..=36 => z as i32 - 28,
        37 | 38 => z as i32 - 36,
        49..=54 => z as i32 - 46,
        55 | 56 => z as i32 - 54,
        81..=86 => z as i32 - 78,
        // Francio y radio: bloque s, como el resto de sus grupos.
        87 | 88 => z as i32 - 86,
        _ => return None,
    };
    Some(group)
}

/// El recuento de un átomo: lo que tiene alrededor y lo que le sobra.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Shell {
    /// Enlaces σ: uno por enlace del grafo **más los hidrógenos**.
    pub sigma: i32,
    /// Enlaces π: lo que pasa de uno en cada orden.
    pub pi: i32,
    pub hydrogens: i32,
    pub charge: i32,
    /// Electrones que no están en enlaces. `None` fuera del grupo principal.
    pub lone: Option<i32>,
}

impl Shell {
    /// Pares libres, redondeando hacia arriba un electrón desapareado.
    pub fn lone_pairs(&self) -> Option<i32> {
        self.lone.map(|lone| lone.div_euclid(2) + lone.rem_euclid(2))
    }

    /// Número estérico: σ más pares libres, que es lo que fija la forma.
    pub fn steric(&self) -> Option<i32> {
        Some(self.sigma + self.lone_pairs()?)
    }
}

/// El recuento de un átomo de la foto.
pub fn shell(m: &Molecule, atom: usize) -> Shell {
    let seen = &m.atoms()[atom];
    let (mut sigma, mut pi) = (0, 0);
    for neighbor in m.neighbors(atom) {
        sigma += 1;
        pi += (m.order(neighbor.bond) - 1).max(0);
    }
    let hydrogens = seen.hydrogens;
    let charge = seen.charge;
    sigma += hydrogens;
    let lone =
        valence_electrons(seen.z).map(|valence| valence - charge - sigma - pi).filter(|lone| *lone >= 0);
    Shell { sigma, pi, hydrogens, charge, lone }
}

/// Hibridación por el número estérico, que es como se enseña y como se usa.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Hybrid {
    Sp,
    Sp2,
    Sp3,
    /// Número estérico de cinco o seis: la descripción con orbitales d es
    /// discutida, así que se nombra sin comprometerse con ella.
    Hypervalent(i32),
    Unknown,
}

impl Hybrid {
    pub fn name(self) -> &'static str {
        match self {
            Hybrid::Sp => "sp",
            Hybrid::Sp2 => "sp2",
            Hybrid::Sp3 => "sp3",
            Hybrid::Hypervalent(_) => "hipervalente",
            Hybrid::Unknown => "desconocida",
        }
    }
}

/// Hibridación de un átomo, con de dónde sale.
pub fn hybridization(m: &Molecule, atom: usize) -> (Hybrid, Origin) {
    let shell = shell(m, atom);
    if m.atoms()[atom].is_pseudo() {
        return (Hybrid::Unknown, Origin::Unknown);
    }
    match shell.steric() {
        Some(2) => (Hybrid::Sp, Origin::Electronic),
        Some(3) => (Hybrid::Sp2, Origin::Electronic),
        Some(4) => (Hybrid::Sp3, Origin::Electronic),
        Some(n) if n >= 5 => (Hybrid::Hypervalent(n), Origin::Electronic),
        // Un átomo con un solo vecino y sin pares libres —un hidrógeno— no
        // tiene hibridación de la que hablar.
        _ => (Hybrid::Unknown, Origin::Unknown),
    }
}

/// Insaturación: la que sale de la fórmula y la que sale del grafo.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Unsaturation {
    /// (2C + 2 + N − H − X) / 2, duplicada para no perder el medio punto.
    pub from_formula: Option<i32>,
    /// Ciclos independientes más enlaces π, que es lo mismo contado en el
    /// grafo.
    pub from_graph: i32,
    pub agree: bool,
    pub notes: Vec<String>,
}

/// Grados de insaturación por los dos caminos. Que no coincidan es un aviso
/// de que algo falta: hidrógenos sin poner, una carga sin declarar, un
/// pseudoátomo.
pub fn unsaturation(m: &Molecule) -> Unsaturation {
    let mut notes = Vec::new();
    let mut four = 0; // carbonos y tetravalentes del grupo 14
    let mut three = 0; // nitrógenos y trivalentes del grupo 15
    let mut one = 0; // hidrógenos y halógenos
    let mut known = true;
    for (index, atom) in m.atoms().iter().enumerate() {
        if atom.is_pseudo() {
            known = false;
            notes.push(format!("el átomo {} no es un elemento", m.atom_id(index)));
            continue;
        }
        one += atom.hydrogens;
        match atom.z {
            6 | 14 | 32 | 50 | 82 => four += 1,
            7 | 15 | 33 | 51 | 83 => three += 1,
            1 | 9 | 17 | 35 | 53 | 85 => one += 1,
            8 | 16 | 34 | 52 | 84 => {}
            _ => {
                known = false;
                notes.push(format!("{} no entra en la cuenta de la fórmula", m.atoms()[index].element));
            }
        }
        if atom.charge != 0 {
            known = false;
            notes.push(format!("el átomo {} tiene carga", m.atom_id(index)));
        }
    }
    let pi: i32 = (0..m.bond_count()).map(|bond| (m.order(bond) - 1).max(0)).sum();
    if m.kekule().unresolved.contains(&true) {
        notes.push("hay marcas aromáticas a las que no se les encuentra reparto de dobles".to_owned());
    }
    let cycles = crate::cycles::cyclomatic(m);
    let from_graph = pi + cycles as i32;
    let from_formula = known.then(|| (2 * four + 2 + three - one) / 2);
    let agree = from_formula.is_some_and(|formula| formula == from_graph);
    if let Some(formula) = from_formula {
        if !agree {
            notes.push(format!(
                "la fórmula da {formula} y el grafo {from_graph}: faltan hidrógenos o sobra algo"
            ));
        }
    }
    Unsaturation { from_formula, from_graph, agree, notes }
}

/// Lo que un anillo aporta al criterio de Hückel.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Huckel {
    /// Electrones π del anillo, si se han podido contar todos.
    pub electrons: Option<i32>,
    /// Aromático por 4n+2, con todos los átomos capaces de ser planos.
    pub aromatic: Option<bool>,
    /// Por qué se ha dicho lo que se ha dicho.
    pub reason: &'static str,
}

/// Criterio de Hückel sobre un anillo.
///
/// Reglas, en este orden, para cada átomo del anillo:
///
/// 1. Si tiene un enlace múltiple con otro átomo **del mismo anillo**, pone
///    un electrón π (el doble enlace pone dos entre los dos átomos).
/// 2. Si lo tiene con un átomo **de fuera**, no pone ninguno, y el anillo
///    puede seguir siendo aromático: es el caso de las ciclopentadienonas.
/// 3. Si le quedan pares libres, pone dos: el nitrógeno del pirrol, el
///    oxígeno del furano, el carbanión del ciclopentadienuro.
/// 4. Si no le queda nada y no tiene enlaces múltiples, pone cero y el
///    orbital queda vacío: el carbocatión del tropilio.
///
/// 5. Si no es nada de lo anterior —un carbono neutro sin enlace múltiple—,
///    el anillo **no es aromático**: o el átomo es sp3, como el CH₂ del
///    ciclopentadieno, o la estructura está a medio escribir. En ninguno de
///    los dos casos hay aromaticidad que declarar.
///
/// El par libre sólo entra en el sistema π si es de un heteroátomo o de un
/// carbanión. Un carbono neutro al que le sobran electrones porque le
/// faltan hidrógenos no es un donante π: es un dibujo incompleto.
///
/// Esto es el criterio de Hückel sobre un anillo aislado y plano. No decide
/// sobre sistemas fusionados —para eso hay que mirar el sistema entero—, no
/// mide planaridad real, y no distingue antiaromático de no aromático: 4n
/// electrones salen aquí como «no aromático».
pub fn huckel(m: &Molecule, ring: &Ring) -> Huckel {
    let inside: std::collections::HashSet<usize> = ring.atoms.iter().copied().collect();
    counted(m, &ring.atoms, &inside, &inside)
}

/// Lo mismo, pero contando dentro de un sistema de anillos: un enlace π que
/// sale del anillo pero se queda **en el sistema** —el que comparten dos
/// anillos fusionados— sí aporta, y uno que se va fuera del sistema —el
/// carbonilo de una quinona— no.
pub fn huckel_in_system(m: &Molecule, ring: &Ring, system: &[usize]) -> Huckel {
    let inside: std::collections::HashSet<usize> = ring.atoms.iter().copied().collect();
    let around: std::collections::HashSet<usize> = system.iter().copied().collect();
    counted(m, &ring.atoms, &inside, &around)
}

/// La cuenta de electrones π de **un sistema de anillos entero**, que es el
/// circuito por el que da la vuelta la aromaticidad cuando la cuenta por
/// anillo no vale. Diez en el azuleno, ocho en el pentaleno.
pub fn huckel_of_system(m: &Molecule, system: &[usize]) -> Huckel {
    let around: std::collections::HashSet<usize> = system.iter().copied().collect();
    counted(m, system, &around, &around)
}

/// La cuenta de electrones π de `atoms`. `inside` es el anillo; `around`,
/// lo que cuenta como «dentro» para un enlace múltiple compartido.
fn counted(
    m: &Molecule,
    atoms: &[usize],
    inside: &std::collections::HashSet<usize>,
    around: &std::collections::HashSet<usize>,
) -> Huckel {
    let mut electrons = 0;
    for atom in atoms {
        let shell = shell(m, *atom);
        if shell.lone.is_none() {
            return Huckel {
                electrons: None,
                aromatic: None,
                reason: "hay un átomo fuera del grupo principal y no se pueden contar sus electrones",
            };
        }
        let shares_multiple =
            m.neighbors(*atom).iter().any(|n| around.contains(&n.atom) && m.order(n.bond) > 1);
        let outside_multiple =
            m.neighbors(*atom).iter().any(|n| !around.contains(&n.atom) && m.order(n.bond) > 1);
        if shares_multiple {
            electrons += 1;
            continue;
        }
        if outside_multiple {
            continue; // El π se va fuera: no entra en este sistema.
        }
        let _ = inside;
        let heteroatom = m.atoms()[*atom].z != 6;
        let pairs = shell.lone_pairs().unwrap_or(0);
        if pairs > 0 && (heteroatom || shell.charge < 0) {
            // El nitrógeno del pirrol, el oxígeno del furano, el carbanión
            // del ciclopentadienuro: el par libre entra en el sistema π.
            electrons += 2;
            continue;
        }
        if shell.charge > 0 && pairs == 0 {
            // El carbocatión del tropilio: orbital vacío, cero electrones,
            // y el anillo sigue.
            continue;
        }
        // Un carbono neutro sin enlace múltiple no tiene con qué entrar en
        // el sistema π: o es sp3, o la estructura está a medio escribir.
        // En cualquiera de los dos casos, no hay aromaticidad que declarar.
        return Huckel {
            electrons: None,
            aromatic: Some(false),
            reason: "hay un átomo del anillo que no aporta al sistema π",
        };
    }
    let aromatic = electrons % 4 == 2;
    Huckel {
        electrons: Some(electrons),
        aromatic: Some(aromatic),
        reason: if aromatic { "4n+2 electrones π" } else { "los electrones π no son 4n+2" },
    }
}

/// Lo que se puede decir de la aromaticidad de un anillo.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Aromatic {
    Yes,
    No,
    /// No se puede decidir con lo que hay: un metal en el anillo, por
    /// ejemplo.
    Unknown,
}

/// En qué se apoya el juicio de aromaticidad de un anillo. No es lo mismo un
/// anillo que cumple 4n+2 por su cuenta que uno que sale aromático porque el
/// **sistema** lo es: la diferencia decide qué enlaces están dentro del
/// circuito aromático.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Basis {
    /// La cuenta de Hückel del anillo, aislado o dentro de su sistema.
    Huckel,
    /// La conjugación completa del sistema, cuando la cuenta por anillo no
    /// vale porque un enlace compartido reparte un electrón a cada lado.
    Conjugation,
    /// No se pudo decidir.
    Unknown,
}

/// Aromaticidad de cada anillo de la percepción, con su explicación.
///
/// **Un anillo aislado** se decide con Hückel: 4n+2 electrones π.
///
/// **Un anillo fusionado** se cuenta con Hückel **dentro de su sistema**: el
/// π que comparte con el anillo de al lado cuenta uno, y el que se va fuera
/// del sistema —el carbonilo de una quinona— no cuenta. Así el benceno de la
/// morfina sale aromático aunque esté pegado a tres anillos saturados, los
/// saturados no, y el anillo central de una antraquinona tampoco, que es una
/// quinona.
///
/// Cuando esa cuenta sale **impar** es que un enlace compartido ha repartido
/// un electrón a cada anillo y la cuenta por anillo no vale: ahí manda la
/// conjugación completa del sistema, que es el caso del azuleno. Ese camino
/// **no es Hückel**, y por ahí un sistema fusionado de 4n electrones saldría
/// aromático.
pub fn aromaticity(m: &Molecule, rings: &crate::cycles::Perception) -> Vec<(Aromatic, &'static str)> {
    (0..rings.rings.len())
        .map(|index| {
            let (answer, why, _) = judge(m, rings, index);
            (answer, why)
        })
        .collect()
}

/// Electrones π con los que se juzga un anillo: los suyos si está aislado, y los
/// que le tocan **dentro de su sistema** si está fusionado. [`huckel`] sólo vale
/// para lo primero.
pub fn ring_electrons(m: &Molecule, rings: &crate::cycles::Perception, index: usize) -> Option<i32> {
    let ring = &rings.rings[index];
    if ring.bonds.iter().any(|bond| m.kekule().unresolved[*bond]) {
        return None;
    }
    match rings.systems.iter().find(|system| system.rings.contains(&index)) {
        Some(system) if system.rings.len() > 1 => huckel_in_system(m, ring, &system.atoms).electrons,
        _ => huckel(m, ring).electrons,
    }
}

/// Lo mismo, y además en qué se apoya.
fn judge(m: &Molecule, rings: &crate::cycles::Perception, index: usize) -> (Aromatic, &'static str, Basis) {
    let ring = &rings.rings[index];
    if ring.bonds.iter().any(|bond| m.kekule().unresolved[*bond]) {
        return (
            Aromatic::Unknown,
            "el anillo está marcado como aromático y no se le encuentra reparto de dobles enlaces",
            Basis::Unknown,
        );
    }
    let system = rings.systems.iter().find(|system| system.rings.contains(&index));
    let fused = system.is_some_and(|system| system.rings.len() > 1);
    if !fused {
        return match huckel(m, ring).aromatic {
            Some(true) => (Aromatic::Yes, "anillo aislado con 4n+2 electrones π", Basis::Huckel),
            Some(false) => (Aromatic::No, "anillo aislado sin 4n+2 electrones π", Basis::Huckel),
            None => (Aromatic::Unknown, "no se pudieron contar los electrones π", Basis::Unknown),
        };
    }
    let inside: std::collections::HashSet<usize> = ring.atoms.iter().copied().collect();
    let all_conjugated = ring.atoms.iter().all(|atom| contributes(m, *atom, &inside));
    if !all_conjugated {
        return (Aromatic::No, "el anillo fusionado tiene un átomo que no aporta orbital p", Basis::Huckel);
    }
    let atoms = system.map_or_else(Vec::new, |system| system.atoms.to_vec());
    match huckel_in_system(m, ring, &atoms).electrons {
        // Un enlace compartido reparte un electrón a cada anillo, y con
        // anillos impares la cuenta por anillo sale impar: ahí esa cuenta no
        // vale y hay que contar **el sistema**, que es el circuito por el que
        // da la vuelta la aromaticidad. Diez en el azuleno, que es
        // aromático; ocho en el pentaleno, que no lo es.
        Some(count) if count % 2 == 1 => match huckel_of_system(m, &atoms).electrons {
            Some(whole) if whole % 4 == 2 => {
                (Aromatic::Yes, "el sistema fusionado tiene 4n+2 electrones π", Basis::Conjugation)
            }
            Some(_) => (
                Aromatic::No,
                "el sistema fusionado está conjugado, pero no tiene 4n+2 electrones π",
                Basis::Huckel,
            ),
            None => (Aromatic::Unknown, "no se pudieron contar los electrones π", Basis::Unknown),
        },
        Some(count) if count % 4 == 2 => {
            (Aromatic::Yes, "anillo fusionado con 4n+2 electrones π", Basis::Huckel)
        }
        Some(_) => (Aromatic::No, "anillo fusionado conjugado, pero sin 4n+2 electrones π", Basis::Huckel),
        None => (Aromatic::Unknown, "no se pudieron contar los electrones π", Basis::Unknown),
    }
}

/// Qué queda dentro de la aromaticidad de una molécula, separando las cuatro
/// cosas que suelen confundirse: anillos, átomos, enlaces y circuitos.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Parts {
    /// Índices de los anillos juzgados aromáticos.
    pub rings: Vec<usize>,
    /// Átomos de esos anillos.
    pub atoms: std::collections::BTreeSet<usize>,
    /// Enlaces que están **dentro de un circuito aromático**, que no son
    /// todos los enlaces de un anillo aromático: ver abajo.
    pub bonds: std::collections::BTreeSet<usize>,
}

/// Átomos y enlaces aromáticos de una molécula.
///
/// Un átomo de un anillo aromático es aromático. Con los enlaces hay que
/// distinguir, y es donde dos modelos se separan:
///
/// - Si el anillo cumple la cuenta de Hückel, **su circuito es el anillo** y
///   todos sus enlaces están dentro, el compartido con el anillo de al lado
///   incluido. Es el caso del naftaleno: su enlace de fusión es aromático.
/// - Si el anillo sale aromático sólo porque **el sistema** está conjugado
///   —la cuenta por anillo salió impar—, el circuito es el perímetro del
///   sistema, y un enlace compartido con otro anillo **no está en él**. Es el
///   caso del azuleno: diez electrones dando la vuelta por fuera, y el enlace
///   de fusión, que es prácticamente sencillo, fuera del circuito.
pub fn aromatic_parts(m: &Molecule, rings: &crate::cycles::Perception) -> Parts {
    let mut parts = Parts::default();
    let judged: Vec<(Aromatic, &'static str, Basis)> =
        (0..rings.rings.len()).map(|index| judge(m, rings, index)).collect();
    // Cuántos anillos comparten cada enlace: lo que distingue un enlace de
    // fusión de uno del perímetro.
    let mut shared: std::collections::HashMap<usize, usize> = std::collections::HashMap::new();
    for ring in &rings.rings {
        for bond in &ring.bonds {
            *shared.entry(*bond).or_default() += 1;
        }
    }
    for (index, (answer, _, basis)) in judged.iter().enumerate() {
        if *answer != Aromatic::Yes {
            continue;
        }
        let ring = &rings.rings[index];
        parts.rings.push(index);
        parts.atoms.extend(ring.atoms.iter().copied());
        for bond in &ring.bonds {
            let fusion = shared.get(bond).copied().unwrap_or(1) > 1;
            if *basis == Basis::Conjugation && fusion {
                continue;
            }
            parts.bonds.insert(*bond);
        }
    }
    parts
}

/// Si un átomo aporta un orbital p al sistema π del conjunto que se le pasa.
fn contributes(m: &Molecule, atom: usize, inside: &std::collections::HashSet<usize>) -> bool {
    let shell = shell(m, atom);
    if shell.lone.is_none() {
        return false;
    }
    if m.neighbors(atom).iter().any(|n| m.order(n.bond) > 1) {
        return true; // Tiene un enlace múltiple, dentro o fuera.
    }
    let _ = inside;
    let heteroatom = m.atoms()[atom].z != 6;
    let pairs = shell.lone_pairs().unwrap_or(0);
    (pairs > 0 && (heteroatom || shell.charge < 0)) || (shell.charge > 0 && pairs == 0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::examples;
    use crate::graph::{Atom, Bond, Molecule, Policy};

    /// El anillo central de una quinona fusionada **no** es aromático: sus
    /// dos carbonilos sacan el π fuera del sistema y la cuenta se queda en
    /// cuatro electrones. Antes salía aromático por estar conjugado, y era
    /// lo único que separaba al motor de RDKit en la batería de comparación.
    #[test]
    fn the_quinoid_ring_of_anthraquinone_is_not_aromatic() {
        let m = examples::drawn(
            &[
                ("C", 0, 0),
                ("C", 0, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 0, 0),
                ("C", 0, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 0, 0),
                ("C", 0, 0),
                ("O", 0, 0),
                ("O", 0, 0),
            ],
            &[
                (1, 2, 1),
                (2, 3, 2),
                (3, 4, 1),
                (4, 5, 2),
                (5, 6, 1),
                (6, 1, 2),
                (7, 8, 1),
                (8, 9, 2),
                (9, 10, 1),
                (10, 11, 2),
                (11, 12, 1),
                (12, 7, 2),
                (1, 13, 1),
                (13, 7, 1),
                (8, 14, 1),
                (14, 2, 1),
                (13, 15, 2),
                (14, 16, 2),
            ],
        );
        let rings = crate::cycles::perceive(&m);
        let judged = aromaticity(&m, &rings);
        assert_eq!(rings.rings.len(), 3, "tres anillos");
        assert_eq!(
            judged.iter().filter(|(answer, _)| *answer == Aromatic::Yes).count(),
            2,
            "los dos bencénicos sí, el central no: {judged:?}"
        );
    }

    /// El azuleno sí: cinco y siete, diez electrones π, aromático. Con la
    /// cuenta por anillo sale impar —el enlace compartido reparte un
    /// electrón a cada lado—, y ahí manda la conjugación.
    #[test]
    fn azulene_is_aromatic_on_both_rings() {
        let m = examples::drawn(
            &[
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 0, 0),
                ("C", 0, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0),
            ],
            &[
                (1, 2, 2),
                (2, 3, 1),
                (3, 4, 2),
                (4, 5, 1),
                (5, 1, 1),
                (5, 6, 2),
                (6, 7, 1),
                (7, 8, 2),
                (8, 9, 1),
                (9, 10, 2),
                (10, 4, 1),
            ],
        );
        let rings = crate::cycles::perceive(&m);
        let judged = aromaticity(&m, &rings);
        assert!(
            judged.iter().all(|(answer, _)| *answer == Aromatic::Yes),
            "los dos anillos del azuleno: {judged:?}"
        );
    }

    /// Un anillo con sus elementos, órdenes, hidrógenos y cargas.
    fn ring(elements: &[(&str, i32, i32)], orders: &[i32]) -> Molecule {
        let n = elements.len();
        let atoms: Vec<Atom> = elements
            .iter()
            .enumerate()
            .map(|(i, (element, hydrogens, charge))| Atom {
                hydrogens: *hydrogens,
                charge: *charge,
                ..Atom::new(i as i64 + 1, (*element).to_owned())
            })
            .collect();
        let bonds: Vec<Bond> = orders
            .iter()
            .enumerate()
            .map(|(i, order)| Bond::new(100 + i as i64, i as i64 + 1, (i as i64 + 1) % n as i64 + 1, *order))
            .collect();
        Molecule::new(atoms, bonds, Policy::Covalent)
    }

    fn only_ring(m: &Molecule) -> Ring {
        crate::cycles::perceive(m).rings.into_iter().next().expect("hay un anillo")
    }

    #[test]
    fn the_valence_electrons_are_the_ones_of_the_group() {
        assert_eq!(valence_electrons(6), Some(4), "carbono");
        assert_eq!(valence_electrons(7), Some(5), "nitrógeno");
        assert_eq!(valence_electrons(8), Some(6), "oxígeno");
        assert_eq!(valence_electrons(16), Some(6), "azufre");
        assert_eq!(valence_electrons(17), Some(7), "cloro");
        assert_eq!(valence_electrons(1), Some(1), "hidrógeno");
        assert_eq!(valence_electrons(26), None, "el hierro no es del grupo principal");
        assert_eq!(valence_electrons(64), None, "ni el gadolinio");
    }

    #[test]
    fn the_lone_pairs_come_out_right_where_a_chemist_knows_them() {
        // Agua, amoniaco, metano: dos pares, uno y ninguno.
        let water = Molecule::new(
            vec![Atom { hydrogens: 2, ..Atom::new(1, "O".to_owned()) }],
            vec![],
            Policy::Covalent,
        );
        assert_eq!(shell(&water, 0).lone_pairs(), Some(2));
        assert_eq!(hybridization(&water, 0).0, Hybrid::Sp3);

        let ammonia = Molecule::new(
            vec![Atom { hydrogens: 3, ..Atom::new(1, "N".to_owned()) }],
            vec![],
            Policy::Covalent,
        );
        assert_eq!(shell(&ammonia, 0).lone_pairs(), Some(1));
        assert_eq!(hybridization(&ammonia, 0).0, Hybrid::Sp3);

        let methane = Molecule::new(
            vec![Atom { hydrogens: 4, ..Atom::new(1, "C".to_owned()) }],
            vec![],
            Policy::Covalent,
        );
        assert_eq!(shell(&methane, 0).lone_pairs(), Some(0));
        assert_eq!(hybridization(&methane, 0).0, Hybrid::Sp3);
    }

    #[test]
    fn the_hybridisation_follows_the_steric_number() {
        // Etino: dos σ, ningún par libre.
        let ethyne = Molecule::new(
            vec![
                Atom { hydrogens: 1, ..Atom::new(1, "C".to_owned()) },
                Atom { hydrogens: 1, ..Atom::new(2, "C".to_owned()) },
            ],
            vec![Bond::new(100, 1, 2, 3)],
            Policy::Covalent,
        );
        assert_eq!(hybridization(&ethyne, 0).0, Hybrid::Sp);

        // Benceno: tres σ y ningún par libre en cada carbono.
        let benzene = ring(&[("C", 1, 0); 6], &[2, 1, 2, 1, 2, 1]);
        for atom in 0..6 {
            assert_eq!(hybridization(&benzene, atom).0, Hybrid::Sp2, "carbono {atom}");
        }

        // Piridina: el nitrógeno es sp2 con su par libre en el plano.
        let pyridine = ring(
            &[("N", 0, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0)],
            &[2, 1, 2, 1, 2, 1],
        );
        assert_eq!(hybridization(&pyridine, 0).0, Hybrid::Sp2);
        assert_eq!(shell(&pyridine, 0).lone_pairs(), Some(1));

        // Y un metal no se describe con esto.
        let iron = Molecule::new(vec![Atom::new(1, "Fe".to_owned())], vec![], Policy::Covalent);
        assert_eq!(hybridization(&iron, 0), (Hybrid::Unknown, Origin::Unknown));
    }

    #[test]
    fn huckel_says_what_a_chemist_says() {
        let cases: [(&str, Molecule, i32, bool); 8] = [
            ("benceno", ring(&[("C", 1, 0); 6], &[2, 1, 2, 1, 2, 1]), 6, true),
            (
                "piridina",
                ring(
                    &[("N", 0, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0)],
                    &[2, 1, 2, 1, 2, 1],
                ),
                6,
                true,
            ),
            (
                "pirrol",
                ring(&[("N", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0)], &[1, 2, 1, 2, 1]),
                6,
                true,
            ),
            (
                "furano",
                ring(&[("O", 0, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0)], &[1, 2, 1, 2, 1]),
                6,
                true,
            ),
            (
                "tiofeno",
                ring(&[("S", 0, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0)], &[1, 2, 1, 2, 1]),
                6,
                true,
            ),
            (
                "ciclopentadienuro",
                ring(&[("C", 1, -1), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0)], &[1, 2, 1, 2, 1]),
                6,
                true,
            ),
            (
                "tropilio",
                ring(
                    &[
                        ("C", 1, 1),
                        ("C", 1, 0),
                        ("C", 1, 0),
                        ("C", 1, 0),
                        ("C", 1, 0),
                        ("C", 1, 0),
                        ("C", 1, 0),
                    ],
                    &[1, 2, 1, 2, 1, 2, 1],
                ),
                6,
                true,
            ),
            ("ciclobutadieno", ring(&[("C", 1, 0); 4], &[2, 1, 2, 1]), 4, false),
        ];
        for (name, m, electrons, aromatic) in cases {
            let answer = huckel(&m, &only_ring(&m));
            assert_eq!(answer.electrons, Some(electrons), "{name}: electrones π");
            assert_eq!(answer.aromatic, Some(aromatic), "{name}: {}", answer.reason);
        }
    }

    #[test]
    fn a_saturated_atom_breaks_the_ring() {
        // Ciclopentadieno: el CH₂ interrumpe el sistema π, y eso es lo que
        // lo distingue de su anión.
        let m = ring(&[("C", 2, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0)], &[1, 2, 1, 2, 1]);
        let answer = huckel(&m, &only_ring(&m));
        assert_eq!(answer.aromatic, Some(false));
        assert_eq!(answer.reason, "hay un átomo del anillo que no aporta al sistema π");
        // Y el ciclooctatetraeno tiene ocho, que no son 4n+2.
        let coc = ring(&[("C", 1, 0); 8], &[2, 1, 2, 1, 2, 1, 2, 1]);
        let answer = huckel(&coc, &only_ring(&coc));
        assert_eq!(answer.electrons, Some(8));
        assert_eq!(answer.aromatic, Some(false));
    }

    #[test]
    fn an_exocyclic_double_bond_does_not_spoil_the_ring() {
        // Tropona: el C=O sale del anillo y el anillo se queda con seis.
        let mut atoms: Vec<Atom> = (1..=7)
            .map(|i| Atom { hydrogens: if i == 1 { 0 } else { 1 }, ..Atom::new(i, "C".to_owned()) })
            .collect();
        atoms.push(Atom::new(8, "O".to_owned()));
        let mut bonds: Vec<Bond> = (0..7)
            .map(|i| {
                let order = if i % 2 == 1 { 2 } else { 1 };
                Bond::new(100 + i, i + 1, (i + 1) % 7 + 1, order)
            })
            .collect();
        bonds.push(Bond::new(200, 1, 8, 2));
        let m = Molecule::new(atoms, bonds, Policy::Covalent);
        let ring = crate::cycles::perceive(&m).rings.into_iter().next().expect("el anillo");
        let answer = huckel(&m, &ring);
        assert_eq!(answer.electrons, Some(6), "el carbonilo no pone electrones en el anillo");
        assert_eq!(answer.aromatic, Some(true));
    }

    #[test]
    fn the_unsaturation_adds_up_both_ways() {
        // Benceno: cuatro grados, por la fórmula y por el grafo.
        let benzene = ring(&[("C", 1, 0); 6], &[2, 1, 2, 1, 2, 1]);
        let answer = unsaturation(&benzene);
        assert_eq!(answer.from_formula, Some(4));
        assert_eq!(answer.from_graph, 4);
        assert!(answer.agree, "{:?}", answer.notes);

        // Piridina: también cuatro.
        let pyridine = ring(
            &[("N", 0, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0)],
            &[2, 1, 2, 1, 2, 1],
        );
        assert!(unsaturation(&pyridine).agree);

        // Y si faltan hidrógenos, no cuadra y se dice.
        let naked = ring(&[("C", 0, 0); 6], &[2, 1, 2, 1, 2, 1]);
        let answer = unsaturation(&naked);
        assert_eq!(answer.from_formula, Some(7));
        assert_eq!(answer.from_graph, 4);
        assert!(!answer.agree);
        assert!(!answer.notes.is_empty(), "y se explica");
    }

    /// EL-01: el francio y el radio son del bloque s, y se siguen por su grupo entero. Los
    /// que no tienen un patrón fiable siguen sin contestarse.
    #[test]
    fn the_last_two_main_group_metals_are_counted_and_the_rest_is_not_guessed() {
        for (group, want) in [([3, 11, 19, 37, 55, 87], 1), ([4, 12, 20, 38, 56, 88], 2)] {
            for z in group {
                assert_eq!(valence_electrons(z), Some(want), "Z = {z}");
            }
        }
        for z in [0].into_iter().chain(21..=30).chain(39..=48).chain(57..=80).chain(89..=255) {
            assert_eq!(valence_electrons(z), None, "Z = {z}");
        }
    }
}
