//! Prioridades químicas: qué manda sobre qué, y por qué regla.
//!
//! Esto **no** es un motor de nombres. Es la infraestructura para comparar
//! candidatos —grupos, cadenas, anillos— aplicando criterios jerárquicos en
//! el orden que dice la norma, y poder explicar después qué se descartó y con
//! qué regla. El nombre, las palabras y los sufijos son otro oficio y están en
//! otro sitio: aquí no hay ni una palabra de nomenclatura.
//!
//! # Lo que se compara, y lo que no
//!
//! Las prioridades CIP, la antigüedad de clases de la nomenclatura, la
//! selección de cadena principal y la equivalencia estructural **son problemas
//! distintos**, con reglas distintas. Comparten la aritmética —comparar
//! secuencias, eliminar candidatos por etapas— y no comparten los criterios.
//! Por eso este módulo da el mecanismo y cada dominio pone sus criterios; no
//! hay aquí ninguna puntuación única que pretenda resolver la química.
//!
//! # Nada de sumas ponderadas
//!
//! Los criterios se aplican **por etapas de eliminación**, en orden: el
//! primero descarta a los que no lo cumplen, el segundo decide entre los que
//! quedan, y así. Nunca se suman. Cuando la norma pide comparar secuencias de
//! localizadores, se comparan las secuencias ordenadas, no su suma: `{2,2,6}`
//! y `{1,3,6}` suman lo mismo y no son lo mismo.
//!
//! # Cuándo se permite un desempate técnico
//!
//! Sólo entre alternativas **químicamente equivalentes**, y eso no se supone:
//! se comprueba con [`crate::symmetry::orbits`], que busca el automorfismo. Si
//! dos candidatos son equivalentes, se queda el de la secuencia menor, que es
//! determinista y da igual cuál sea. Si no lo son y los criterios no los
//! separan, la respuesta es que **no se ha decidido**, no un candidato elegido
//! por su orden de creación, su identificador interno o su posición en la
//! pantalla.

use crate::graph::Molecule;
use crate::groups::{self, Kind};

/// Cuántas cadenas candidatas se enumeran como mucho.
const CHAINS: usize = 20_000;

/// La clase de un grupo característico en el orden de antigüedad de P-41.
///
/// `number` es el número de clase de P-41 —menor es más antiguo—, y `within`
/// ordena dentro de la clase cuando la norma la subdivide: en la clase 7a el
/// ácido carboxílico va antes que el sulfónico, y en la 17 el `-OH` antes que
/// el `-SH`, porque el oxígeno va antes que el azufre.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Class {
    pub number: u8,
    pub within: u8,
}

impl Class {
    const fn new(number: u8, within: u8) -> Class {
        Class { number, within }
    }

    /// Si esta clase es más antigua que la otra.
    pub fn senior_to(self, other: Class) -> bool {
        self < other
    }
}

/// Qué clase de P-41 es un grupo del catálogo, o `None` si ese grupo no es de
/// los que dan sufijo: un nitro, un halógeno o un azo se citan siempre como
/// prefijo, y una insaturación es parte del hidruro progenitor, no un grupo
/// característico.
///
/// Las clases y su orden salen de P-41 (tabla 4.1), y el orden dentro de la
/// clase de la tabla 4.4 de sufijos.
pub fn class_of(kind: Kind) -> Option<Class> {
    Some(match kind {
        // 4, aniones; 6, cationes. Van por delante de los ácidos.
        Kind::Carboxylate => Class::new(4, 0),
        Kind::Ammonium => Class::new(6, 0),
        // 7a, ácidos: carboxílico antes que sulfónico.
        Kind::CarboxylicAcid => Class::new(7, 0),
        Kind::SulfonicAcid => Class::new(7, 1),
        Kind::Anhydride => Class::new(8, 0),
        Kind::Ester | Kind::Lactone => Class::new(9, 0),
        Kind::AcylHalide => Class::new(10, 0),
        Kind::Amide | Kind::Lactam => Class::new(11, 0),
        Kind::Nitrile => Class::new(14, 0),
        Kind::Aldehyde => Class::new(15, 0),
        Kind::Ketone => Class::new(16, 0),
        // 17, hidroxilos: alcoholes y fenoles juntos —la norma de 2013 dejó
        // de separarlos— y los tioles detrás, porque O va antes que S.
        Kind::Alcohol1 | Kind::Alcohol2 | Kind::Alcohol3 | Kind::Phenol => Class::new(17, 0),
        Kind::Thiol => Class::new(17, 1),
        Kind::Amine1 | Kind::Amine2 | Kind::Amine3 | Kind::Aniline => Class::new(19, 0),
        Kind::Imine => Class::new(20, 0),
        // 41, éteres y sus análogos de azufre, en ese orden.
        Kind::Ether | Kind::Epoxide => Class::new(41, 0),
        Kind::Thioether => Class::new(41, 1),
        Kind::Sulfoxide => Class::new(41, 2),
        Kind::Sulfone => Class::new(41, 3),
        // 42, peróxidos y análogos.
        Kind::Disulfide => Class::new(42, 0),
        // Prefijos siempre, o insaturación: no son clases con sufijo.
        Kind::Nitro
        | Kind::Azo
        | Kind::Haloalkane
        | Kind::Haloarene
        | Kind::Alkene
        | Kind::Alkyne
        | Kind::Hemiacetal
        | Kind::Acetal => return None,
    })
}

/// El grupo característico principal de una molécula: el más antiguo de los
/// que tiene, y dónde está.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Principal {
    /// La clase, o `None` si la molécula no tiene ningún grupo con sufijo.
    pub class: Option<Class>,
    /// Los átomos que llevan ese grupo: el carbono del ácido, el oxígeno del
    /// alcohol, el nitrógeno de la amina. Uno por aparición.
    pub sites: Vec<usize>,
    /// Qué grupos del catálogo son de esa clase.
    pub kinds: Vec<Kind>,
}

/// Qué grupo manda en esta molécula.
pub fn principal_group(m: &Molecule) -> Principal {
    let found = groups::find(m);
    let mut best: Option<Class> = None;
    for group in &found {
        if let Some(class) = class_of(group.kind) {
            if best.is_none_or(|current| class.senior_to(current)) {
                best = Some(class);
            }
        }
    }
    let Some(class) = best else {
        return Principal { class: None, sites: Vec::new(), kinds: Vec::new() };
    };
    let mut sites = Vec::new();
    let mut kinds = Vec::new();
    for group in &found {
        if class_of(group.kind) == Some(class) {
            sites.push(group.center);
            if !kinds.contains(&group.kind) {
                kinds.push(group.kind);
            }
        }
    }
    sites.sort_unstable();
    sites.dedup();
    Principal { class: Some(class), sites, kinds }
}

/// Un criterio de desempate, con su referencia normativa y si esa referencia
/// está comprobada **palabra por palabra** o viene de un resumen.
///
/// Lo segundo importa: un criterio cuya referencia no se ha leído literal
/// puede estar en el sitio equivocado del orden, y el orden lo es todo.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Test {
    /// P-44.1.1, leído literal: «The senior parent structure has the maximum
    /// number of substituents corresponding to the principal characteristic
    /// group».
    MostPrincipalGroups,
    /// P-44.0, leído literal: «the first criterion to be considered in
    /// choosing a preferred parent acyclic chain is the length of the chain».
    MostSkeletalAtoms,
    /// P-44.4(a), **de resumen, sin comprobar literal**: mayor número de
    /// enlaces múltiples.
    MostMultipleBonds,
    /// P-44.4(b), **de resumen, sin comprobar literal**: mayor número de
    /// enlaces dobles.
    MostDoubleBonds,
    /// P-44.4, **de resumen, sin comprobar literal**: localizadores más bajos
    /// para el grupo principal. Se comparan las secuencias ordenadas, no su
    /// suma.
    LowestPrincipalLocants,
}

impl Test {
    pub fn reference(self) -> &'static str {
        match self {
            Test::MostPrincipalGroups => "P-44.1.1",
            Test::MostSkeletalAtoms => "P-44.0",
            Test::MostMultipleBonds | Test::MostDoubleBonds | Test::LowestPrincipalLocants => "P-44.4",
        }
    }

    /// Si la referencia se ha leído palabra por palabra.
    pub fn verbatim(self) -> bool {
        matches!(self, Test::MostPrincipalGroups | Test::MostSkeletalAtoms)
    }

    pub fn told(self) -> &'static str {
        match self {
            Test::MostPrincipalGroups => "lleva más veces el grupo principal",
            Test::MostSkeletalAtoms => "tiene más átomos de esqueleto",
            Test::MostMultipleBonds => "tiene más enlaces múltiples",
            Test::MostDoubleBonds => "tiene más enlaces dobles",
            Test::LowestPrincipalLocants => "da localizadores más bajos al grupo principal",
        }
    }
}

/// El orden en que se aplican los criterios a una cadena principal. No es una
/// suma: es una eliminación por etapas.
pub const CHAIN_ORDER: [Test; 5] = [
    Test::MostPrincipalGroups,
    Test::MostSkeletalAtoms,
    Test::MostMultipleBonds,
    Test::MostDoubleBonds,
    Test::LowestPrincipalLocants,
];

/// Qué pasó en una etapa de la eliminación.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Step {
    pub test: Test,
    /// Cuántos candidatos entraron en la etapa.
    pub before: usize,
    /// Cuántos salieron.
    pub after: usize,
}

/// El resultado de elegir, con el rastro de cómo se eligió.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Choice {
    /// El candidato elegido, o `None` si no se pudo decidir.
    pub winner: Option<Vec<usize>>,
    /// Qué criterio descartó qué, en orden.
    pub steps: Vec<Step>,
    /// Los que quedaron empatados al acabar los criterios.
    pub tied: Vec<Vec<usize>>,
    /// Si el empate se resolvió porque los candidatos son **equivalentes**
    /// —hay un automorfismo que lleva uno al otro— y entonces da igual cuál.
    pub tie_was_symmetry: bool,
}

/// Elige entre candidatos aplicando los criterios en orden.
///
/// `principal` son los átomos que llevan el grupo principal, para los
/// criterios que lo miran.
pub fn choose(m: &Molecule, candidates: &[Vec<usize>], principal: &[usize], order: &[Test]) -> Choice {
    let mut alive: Vec<Vec<usize>> = candidates.to_vec();
    let mut steps = Vec::new();
    if alive.is_empty() {
        return Choice { winner: None, steps, tied: Vec::new(), tie_was_symmetry: false };
    }
    for test in order {
        if alive.len() == 1 {
            break;
        }
        let before = alive.len();
        let keys: Vec<Key> = alive.iter().map(|chain| key(m, chain, principal, *test)).collect();
        let best = keys.iter().max().expect("hay candidatos").clone();
        alive =
            alive.iter().zip(&keys).filter(|(_, k)| **k == best).map(|(chain, _)| chain.clone()).collect();
        steps.push(Step { test: *test, before, after: alive.len() });
    }
    if alive.len() == 1 {
        return Choice { winner: Some(alive.remove(0)), steps, tied: Vec::new(), tie_was_symmetry: false };
    }
    // Empate: sólo se rompe si los candidatos son equivalentes de verdad.
    let equivalent = all_equivalent(m, &alive);
    if equivalent {
        let mut sorted = alive.clone();
        sorted.sort();
        return Choice { winner: Some(sorted.remove(0)), steps, tied: alive, tie_was_symmetry: true };
    }
    Choice { winner: None, steps, tied: alive, tie_was_symmetry: false }
}

/// La clave de un candidato para un criterio. Mayor es mejor, siempre: los
/// criterios de «localizadores más bajos» guardan el negativo, para que el
/// sentido de la comparación no cambie de un criterio a otro.
type Key = Vec<i64>;

fn key(m: &Molecule, chain: &[usize], principal: &[usize], test: Test) -> Key {
    match test {
        Test::MostPrincipalGroups => {
            vec![chain.iter().filter(|atom| principal.contains(atom)).count() as i64]
        }
        Test::MostSkeletalAtoms => vec![chain.len() as i64],
        Test::MostMultipleBonds => vec![bonds_within(m, chain, |order| order > 1) as i64],
        Test::MostDoubleBonds => vec![bonds_within(m, chain, |order| order == 2) as i64],
        Test::LowestPrincipalLocants => {
            // Los localizadores que el grupo principal recibiría numerando la
            // cadena desde el extremo que mejor salga, comparados como
            // secuencia ordenada y en negativo para que mayor siga siendo
            // mejor.
            let forward: Vec<i64> = locants(chain, principal);
            let mut backward_chain = chain.to_vec();
            backward_chain.reverse();
            let backward: Vec<i64> = locants(&backward_chain, principal);
            let best = if lower(&forward, &backward) { forward } else { backward };
            best.iter().map(|value| -value).collect()
        }
    }
}

/// Los localizadores, en orden ascendente, que esos átomos tienen en la
/// cadena numerada desde su primer extremo.
fn locants(chain: &[usize], marked: &[usize]) -> Vec<i64> {
    let mut out: Vec<i64> = chain
        .iter()
        .enumerate()
        .filter(|(_, atom)| marked.contains(atom))
        .map(|(index, _)| index as i64 + 1)
        .collect();
    out.sort_unstable();
    out
}

/// Si la primera secuencia de localizadores es más baja que la segunda, en el
/// primer punto de diferencia. **No** se comparan sumas.
fn lower(a: &[i64], b: &[i64]) -> bool {
    for (x, y) in a.iter().zip(b) {
        if x != y {
            return x < y;
        }
    }
    // Si una secuencia es principio de la otra, la corta es la más baja: lo
    // que falta no es un localizador bajo, es que no hay localizador. Cuántos
    // hay ya lo decidió un criterio anterior.
    a.len() <= b.len()
}

/// Cuántos enlaces de la cadena cumplen la condición. Sólo los enlaces entre
/// átomos consecutivos de la cadena: los de fuera no son de la cadena.
fn bonds_within(m: &Molecule, chain: &[usize], want: impl Fn(i32) -> bool) -> usize {
    chain
        .windows(2)
        .filter(|pair| {
            m.neighbors(pair[0])
                .iter()
                .find(|n| n.atom == pair[1])
                .is_some_and(|n| want(m.bonds()[n.bond].order))
        })
        .count()
}

/// Si todos los candidatos son equivalentes entre sí: hay un automorfismo del
/// grafo que lleva cada uno al primero, átomo a átomo y en orden.
fn all_equivalent(m: &Molecule, candidates: &[Vec<usize>]) -> bool {
    let Some(first) = candidates.first() else { return true };
    let orbits = crate::symmetry::orbits(m);
    if !orbits.complete() {
        return false;
    }
    candidates.iter().all(|other| {
        other.len() == first.len()
            && (other.iter().zip(first).all(|(a, b)| orbits.same(*a, *b))
                || other.iter().rev().zip(first).all(|(a, b)| orbits.same(*a, *b)))
    })
}

/// Todas las cadenas candidatas de un esqueleto: los caminos entre átomos
/// terminales. En un árbol son todos los caminos entre hojas; con anillos, se
/// recorren sin repetir átomo.
///
/// `allowed` dice qué átomos pueden formar parte de la cadena: así se deja
/// fuera lo que ya es de un anillo, o los hidrógenos.
pub fn chains(m: &Molecule, allowed: &dyn Fn(usize) -> bool) -> Vec<Vec<usize>> {
    let atoms: Vec<usize> = (0..m.atom_count()).filter(|atom| allowed(*atom)).collect();
    let ends: Vec<usize> = atoms
        .iter()
        .copied()
        .filter(|atom| m.neighbors(*atom).iter().filter(|n| allowed(n.atom)).count() <= 1)
        .collect();
    let mut found = Vec::new();
    // Un solo átomo que no se une a nada: es una cadena de uno.
    if ends.len() == 1 && atoms.len() == 1 {
        return vec![vec![atoms[0]]];
    }
    for (index, start) in ends.iter().enumerate() {
        for goal in ends.iter().skip(index + 1) {
            let mut path = vec![*start];
            let mut seen = vec![false; m.atom_count()];
            seen[*start] = true;
            walk(m, allowed, *start, *goal, &mut path, &mut seen, &mut found);
            if found.len() >= CHAINS {
                return found;
            }
        }
    }
    if found.is_empty() && !atoms.is_empty() {
        // Todo son anillos: no hay cadena con extremos.
        return Vec::new();
    }
    found
}

#[allow(clippy::too_many_arguments)]
fn walk(
    m: &Molecule,
    allowed: &dyn Fn(usize) -> bool,
    at: usize,
    goal: usize,
    path: &mut Vec<usize>,
    seen: &mut Vec<bool>,
    found: &mut Vec<Vec<usize>>,
) {
    if at == goal {
        found.push(path.clone());
        return;
    }
    if found.len() >= CHAINS {
        return;
    }
    for neighbor in m.neighbors(at) {
        if seen[neighbor.atom] || !allowed(neighbor.atom) {
            continue;
        }
        seen[neighbor.atom] = true;
        path.push(neighbor.atom);
        walk(m, allowed, neighbor.atom, goal, path, seen, found);
        path.pop();
        seen[neighbor.atom] = false;
    }
}

/// La cadena principal de una molécula acíclica, con el rastro de por qué es
/// ésa.
///
/// La cadena es de carbonos: la nomenclatura de reemplazo, la que mete
/// heteroátomos en el esqueleto del progenitor, no está aquí.
///
/// **Lo que esto no hace todavía**: elegir entre un anillo y una cadena
/// —P-41 pone los anillos por delante de las cadenas, clase 40—, ni ordenar
/// anillos entre sí (P-44.2), ni aplicar los criterios de P-44.4 que van más
/// allá de los cinco de [`CHAIN_ORDER`]. Con anillos en la molécula, esto
/// devuelve `None` en vez de contestar de más.
pub fn principal_chain(m: &Molecule) -> Option<Choice> {
    let rings = crate::cycles::perceive(m);
    if !rings.rings.is_empty() {
        return None;
    }
    let principal = principal_group(m);
    // La cadena de un hidruro progenitor de carbono es de **carbonos**. Un
    // heteroátomo sólo entra en la cadena con la nomenclatura de reemplazo
    // —la de los «oxa», «aza»—, que no está aquí: si se dejara entrar, el
    // oxígeno del propio carboxilo alargaría la cadena y el ácido butanoico
    // tendría cinco átomos de cadena.
    let carbon = |atom: usize| m.atoms()[atom].z == 6;
    let candidates = chains(m, &carbon);
    if candidates.is_empty() {
        return None;
    }
    Some(choose(m, &candidates, &principal.sites, &CHAIN_ORDER))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::examples::{chain, drawn};

    /// Los símbolos de una cadena, para poder leer la prueba.
    fn written(m: &Molecule, atoms: &[usize]) -> String {
        atoms.iter().map(|atom| m.atoms()[*atom].element.as_str()).collect::<Vec<_>>().join("-")
    }

    #[test]
    fn the_seniority_of_classes_follows_the_table() {
        // P-41: ácido > éster > amida > nitrilo > aldehído > cetona > alcohol
        // > amina > éter.
        let order = [
            Kind::CarboxylicAcid,
            Kind::Ester,
            Kind::Amide,
            Kind::Nitrile,
            Kind::Aldehyde,
            Kind::Ketone,
            Kind::Alcohol1,
            Kind::Amine1,
            Kind::Ether,
        ];
        for pair in order.windows(2) {
            let (first, second) = (class_of(pair[0]).expect("clase"), class_of(pair[1]).expect("clase"));
            assert!(first.senior_to(second), "{:?} tiene que ir antes que {:?}", pair[0], pair[1]);
        }
        // Y lo que no da sufijo, no da sufijo.
        for kind in [Kind::Nitro, Kind::Haloalkane, Kind::Azo, Kind::Alkene, Kind::Alkyne] {
            assert_eq!(class_of(kind), None, "{kind:?} se cita como prefijo, no como sufijo");
        }
        // Un ácido carboxílico va antes que uno sulfónico, y un alcohol antes
        // que un tiol: el orden dentro de la clase también cuenta.
        assert!(class_of(Kind::CarboxylicAcid) < class_of(Kind::SulfonicAcid));
        assert!(class_of(Kind::Alcohol1) < class_of(Kind::Thiol));
    }

    #[test]
    fn the_principal_group_is_the_most_senior_one_present() {
        // Ácido 4-hidroxibutanoico: manda el ácido, no el alcohol.
        let m = drawn(
            &[("C", 0, 0), ("O", 0, 0), ("O", 1, 0), ("C", 2, 0), ("C", 2, 0), ("C", 2, 0), ("O", 1, 0)],
            &[(1, 2, 2), (1, 3, 1), (1, 4, 1), (4, 5, 1), (5, 6, 1), (6, 7, 1)],
        );
        let principal = principal_group(&m);
        assert_eq!(principal.class, class_of(Kind::CarboxylicAcid), "manda el ácido");
        assert_eq!(principal.sites, vec![0], "y está en el carbono del carboxilo");
    }

    #[test]
    fn a_molecule_with_no_suffix_group_says_so() {
        let m = chain(&["C", "C", "C"]);
        assert_eq!(principal_group(&m).class, None);
    }

    /// La cadena principal no es siempre la más larga: primero va el grupo
    /// principal. En el ácido 2-etilbutanoico hay una cadena de cinco carbonos
    /// que **no** pasa por el carboxilo, y la principal es la de cuatro que sí
    /// pasa.
    #[test]
    fn the_principal_chain_is_not_always_the_longest_one() {
        let m = drawn(
            &[
                ("C", 0, 0), // 0, carboxilo
                ("O", 0, 0), // 1
                ("O", 1, 0), // 2
                ("C", 1, 0), // 3, el carbono 2
                ("C", 2, 0), // 4  ─ etilo
                ("C", 3, 0), // 5
                ("C", 2, 0), // 6  ─ el otro etilo
                ("C", 3, 0), // 7
            ],
            &[(1, 2, 2), (1, 3, 1), (1, 4, 1), (4, 5, 1), (5, 6, 1), (4, 7, 1), (7, 8, 1)],
        );
        let choice = principal_chain(&m).expect("hay cadena");
        let winner = choice.winner.expect("se decide");
        assert!(winner.contains(&0), "la cadena principal pasa por el carboxilo: {}", written(&m, &winner));
        assert_eq!(winner.len(), 4, "cuatro carbonos: {}", written(&m, &winner));
        // Y el primer criterio que decidió fue el del grupo principal.
        assert_eq!(choice.steps[0].test, Test::MostPrincipalGroups);
        assert!(choice.steps[0].after < choice.steps[0].before, "descartó candidatos");
    }

    /// Sin grupo característico, manda la longitud: en el 2-metilbutano la
    /// cadena principal es la de cuatro, no la de tres.
    #[test]
    fn with_no_group_the_longest_chain_wins() {
        let m = drawn(
            &[("C", 3, 0), ("C", 1, 0), ("C", 2, 0), ("C", 3, 0), ("C", 3, 0)],
            &[(1, 2, 1), (2, 3, 1), (3, 4, 1), (2, 5, 1)],
        );
        let choice = principal_chain(&m).expect("hay cadena");
        let winner = choice.winner.expect("se decide");
        assert_eq!(winner.len(), 4, "{}", written(&m, &winner));
    }

    /// Entre dos cadenas igual de largas con el grupo en el mismo sitio, manda
    /// la insaturación: pent-2-eno frente a pentano.
    #[test]
    fn a_double_bond_decides_between_two_equal_chains() {
        // 3-metilpent-1-eno: dos cadenas de cinco, una con el doble enlace.
        let m = drawn(
            &[
                ("C", 2, 0), // 0 =CH2
                ("C", 1, 0), // 1 =CH-
                ("C", 1, 0), // 2
                ("C", 2, 0), // 3
                ("C", 3, 0), // 4
                ("C", 3, 0), // 5, el metilo
            ],
            &[(1, 2, 2), (2, 3, 1), (3, 4, 1), (4, 5, 1), (3, 6, 1)],
        );
        let choice = principal_chain(&m).expect("hay cadena");
        let winner = choice.winner.expect("se decide");
        assert_eq!(winner.len(), 5, "{}", written(&m, &winner));
        assert!(winner.contains(&0) && winner.contains(&1), "la cadena lleva el doble enlace");
    }

    /// Dos candidatos que la norma no separa pero que son **la misma cosa**
    /// —hay un automorfismo que lleva uno al otro— se desempatan y se dice que
    /// fue por simetría, no por un criterio químico.
    #[test]
    fn a_symmetric_tie_is_broken_and_it_is_said() {
        // Propano: las dos cadenas C1-C2-C3 y C3-C2-C1 son la misma.
        let m = chain(&["C", "C", "C"]);
        let choice = principal_chain(&m).expect("hay cadena");
        assert!(choice.winner.is_some());
        assert_eq!(choice.winner.as_ref().expect("hay").len(), 3);

        // Y el 3-etilpentano: tres etilos iguales en el mismo carbono, así
        // que las tres cadenas de cinco que se pueden trazar son la misma
        // cadena vista de tres maneras. Ningún criterio químico las separa
        // —ni debe—, y el desempate es legítimo porque son equivalentes.
        let m = drawn(
            &[
                ("C", 1, 0), // 0, el carbono central
                ("C", 2, 0),
                ("C", 3, 0), // etilo
                ("C", 2, 0),
                ("C", 3, 0), // etilo
                ("C", 2, 0),
                ("C", 3, 0), // etilo
            ],
            &[(1, 2, 1), (2, 3, 1), (1, 4, 1), (4, 5, 1), (1, 6, 1), (6, 7, 1)],
        );
        let choice = principal_chain(&m).expect("hay cadena");
        assert!(choice.winner.is_some(), "se elige una");
        assert_eq!(choice.tied.len(), 3, "tres cadenas de cinco: {choice:?}");
        assert!(choice.tie_was_symmetry, "y se dice que fue por simetría: {choice:?}");
    }

    /// Con anillos, este motor **no contesta**: la antigüedad de un anillo
    /// frente a una cadena es otra regla y todavía no está.
    #[test]
    fn rings_are_left_alone_for_now() {
        let m = crate::examples::benzene();
        assert_eq!(principal_chain(&m), None, "con anillos no se contesta de más");
    }

    /// Los criterios dicen de dónde salen y cuáles no se han comprobado
    /// palabra por palabra. Es parte del contrato: un criterio mal colocado en
    /// el orden da un resultado que parece bueno.
    #[test]
    fn every_criterion_says_where_it_comes_from() {
        for test in CHAIN_ORDER {
            assert!(test.reference().starts_with("P-4"), "{test:?}");
            assert!(!test.told().is_empty());
        }
        assert!(Test::MostPrincipalGroups.verbatim(), "P-44.1.1 se leyó literal");
        assert!(Test::MostSkeletalAtoms.verbatim(), "P-44.0 se leyó literal");
        assert!(!Test::MostMultipleBonds.verbatim(), "P-44.4 todavía no");
    }

    /// Las secuencias de localizadores se comparan término a término, no por
    /// su suma: `{2,2,6}` y `{1,3,6}` suman lo mismo.
    #[test]
    fn locants_are_compared_term_by_term_and_not_added_up() {
        assert!(lower(&[1, 3, 6], &[2, 2, 6]), "la menor es la que empieza más baja");
        assert!(!lower(&[2, 2, 6], &[1, 3, 6]));
        assert!(lower(&[1, 2], &[1, 2, 3]), "lo que falta no es un localizador bajo");
        assert!(!lower(&[1, 2, 3], &[1, 2]));
    }
}
