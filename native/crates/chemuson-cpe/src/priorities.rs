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
//! se comprueba con [`crate::symmetry::Symmetry`], que busca **un mismo** automorfismo
//! para todo el candidato: que cada átomo comparta órbita con el suyo no basta. Si
//! dos candidatos son equivalentes, se queda el de la secuencia menor, que es
//! determinista y da igual cuál sea. Si no lo son y los criterios no los
//! separan, la respuesta es que **no se ha decidido**, no un candidato elegido
//! por su orden de creación, su identificador interno o su posición en la
//! pantalla.
//!
//! # Cómo se buscan las cadenas
//!
//! Lo que puede ser cadena —carbonos fuera de los anillos— es siempre un bosque, y
//! los criterios anteriores a los localizadores son **sumas** a lo largo del camino:
//! cuántos grupos, cuántos átomos, cuántos enlaces múltiples. El mejor camino en el
//! orden lexicográfico de esas cuentas sale por programación dinámica en tiempo
//! lineal, sin listar los demás; el orden lexicográfico no las mezcla en una
//! puntuación. Si las cadenas caben en una lista corta se listan, para poder
//! contar qué criterio descartó cuáles. [`Status`] dice siempre en qué se apoya la
//! respuesta, y una búsqueda que no se completó nunca tiene ganador.

use crate::graph::Molecule;
use crate::groups::{self, Kind};

/// Cuántas cadenas devuelve como mucho [`chains`].
const CHAINS: usize = 20_000;

/// Hasta cuántas cadenas se listan enteras para contar cómo se eligió. Por encima se va
/// derecho a las mejores.
const LISTED: usize = 500;

/// Cuántas cadenas **empatadas en lo mejor** se comparan como mucho.
const BEST: usize = 4_096;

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
        Kind::CarbonateIon | Kind::CarbamateIon => Class::new(4, 1),
        Kind::Ammonium => Class::new(6, 0),
        // 7a, ácidos: carboxílico antes que sulfónico.
        Kind::CarboxylicAcid => Class::new(7, 0),
        Kind::ThioAcid => Class::new(7, 1),
        Kind::SulfonicAcid => Class::new(7, 2),
        // 7b: los ácidos carbónicos van detrás de los ácidos con sufijo.
        Kind::CarbonicAcid | Kind::CarbamicAcid => Class::new(7, 3),
        Kind::Anhydride => Class::new(8, 0),
        // 9 a 11: ésteres, haluros y amidas, en el orden de sus ácidos.
        Kind::Ester | Kind::Lactone => Class::new(9, 0),
        Kind::Thioester => Class::new(9, 1),
        Kind::Carbonate | Kind::Carbamate | Kind::Haloformate => Class::new(9, 2),
        Kind::Thiocarbonate | Kind::Thiocarbamate => Class::new(9, 3),
        Kind::AcylHalide => Class::new(10, 0),
        Kind::Amide | Kind::Lactam => Class::new(11, 0),
        Kind::Thioamide => Class::new(11, 1),
        Kind::Urea => Class::new(11, 2),
        Kind::Thiourea => Class::new(11, 3),
        Kind::Imide => Class::new(13, 0),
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
    /// **Todos** los átomos de esos grupos, no sólo el que los define: el
    /// oxígeno de un carbonilo es del grupo, y no es un sustituyente que haya
    /// que citar como prefijo.
    pub members: Vec<usize>,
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
        return Principal { class: None, sites: Vec::new(), kinds: Vec::new(), members: Vec::new() };
    };
    let mut sites = Vec::new();
    let mut kinds = Vec::new();
    let mut members = Vec::new();
    for group in &found {
        if class_of(group.kind) == Some(class) {
            sites.push(group.center);
            members.extend(group.atoms.iter().copied());
            if !kinds.contains(&group.kind) {
                kinds.push(group.kind);
            }
        }
    }
    sites.sort_unstable();
    sites.dedup();
    members.sort_unstable();
    members.dedup();
    Principal { class: Some(class), sites, kinds, members }
}

/// Un criterio de desempate, con su referencia normativa y si esa referencia
/// está comprobada **palabra por palabra** o viene de un resumen.
///
/// Lo segundo importa: un criterio cuya referencia no se ha leído literal
/// puede estar en el sitio equivocado del orden, y el orden lo es todo.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Test {
    /// P-44.1.1: «The senior parent structure has the maximum number of
    /// substituents corresponding to the principal characteristic group
    /// (suffix)». Cuenta los que están **en** la estructura y los que cuelgan
    /// de ella: el carboxilo del ácido benzoico cuelga del anillo y cuenta.
    MostPrincipalGroups,
    /// Que el átomo central del grupo sea **del esqueleto** del progenitor.
    ///
    /// Esto no es un criterio de P-44: sale de la elección de sufijo —se
    /// prefiere «-oico», que mete el carbono en el progenitor, a
    /// «-carboxílico», que lo deja fuera—, que es lo que hace del ácido
    /// 2-etilbutanoico lo que es y no «pentano-3-carboxílico». La referencia
    /// es P-65.1.1.1 y **no se ha leído palabra por palabra**.
    ///
    /// Se aplica **después** de decidir entre anillo y cadena: cuando el
    /// progenitor es el anillo, ese carbono no puede estar en el esqueleto.
    GroupCarbonInside,
    /// P-44.1.2.2, método (1): «Within the same class, a ring or ring system
    /// has seniority over a chain».
    RingOverChain,
    /// P-44.2.1(a): «is a heterocycle».
    Heterocycle,
    /// P-44.2.1(b): «has at least one nitrogen atom».
    HasNitrogen,
    /// P-44.2.1(c): el heteroátomo que aparece antes en la secuencia, cuando
    /// no hay nitrógeno.
    EarlierHeteroatom,
    /// P-44.2.1(d): «has the greater number of rings».
    MoreRings,
    /// P-44.2.1(e) y P-44.3(b): «has the greater number of skeletal atoms».
    MostSkeletalAtoms,
    /// P-44.2.1(f): «has the greater number of heteroatoms of any kind».
    MoreHeteroatoms,
    /// P-44.2.1(g): más heteroátomos de los que aparecen antes en la
    /// secuencia, ésta con el nitrógeno dentro.
    MoreHeteroatomsEarlier,
    /// P-44.4.1(a): «has the greater number of multiple bonds».
    MostMultipleBonds,
    /// P-44.4.1(b): «has the greater number of double bonds».
    MostDoubleBonds,
    /// P-44.4.1(h): «has the lower locant for an attached group expressed as a
    /// suffix». Se comparan las secuencias ordenadas, no su suma.
    LowestPrincipalLocants,
}

impl Test {
    pub fn reference(self) -> &'static str {
        match self {
            Test::MostPrincipalGroups => "P-44.1.1",
            Test::GroupCarbonInside => "P-65.1.1.1",
            Test::RingOverChain => "P-44.1.2.2(1)",
            Test::Heterocycle => "P-44.2.1(a)",
            Test::HasNitrogen => "P-44.2.1(b)",
            Test::EarlierHeteroatom => "P-44.2.1(c)",
            Test::MoreRings => "P-44.2.1(d)",
            Test::MostSkeletalAtoms => "P-44.2.1(e), P-44.3(b)",
            Test::MoreHeteroatoms => "P-44.2.1(f)",
            Test::MoreHeteroatomsEarlier => "P-44.2.1(g)",
            Test::MostMultipleBonds => "P-44.4.1(a)",
            Test::MostDoubleBonds => "P-44.4.1(b)",
            Test::LowestPrincipalLocants => "P-44.4.1(h)",
        }
    }

    /// Si la referencia se ha leído palabra por palabra. El único que no es
    /// `GroupCarbonInside`, y está anotado en `AUDIT_QUEUE.md`.
    pub fn verbatim(self) -> bool {
        !matches!(self, Test::GroupCarbonInside)
    }

    pub fn told(self) -> &'static str {
        match self {
            Test::MostPrincipalGroups => "lleva más veces el grupo principal",
            Test::GroupCarbonInside => "mete en el esqueleto el átomo del grupo principal",
            Test::RingOverChain => "es un anillo, y un anillo manda sobre una cadena",
            Test::Heterocycle => "es un heterociclo",
            Test::HasNitrogen => "tiene nitrógeno",
            Test::EarlierHeteroatom => "tiene un heteroátomo que va antes en la secuencia",
            Test::MoreRings => "tiene más anillos",
            Test::MostSkeletalAtoms => "tiene más átomos de esqueleto",
            Test::MoreHeteroatoms => "tiene más heteroátomos",
            Test::MoreHeteroatomsEarlier => "tiene más heteroátomos de los que van antes",
            Test::MostMultipleBonds => "tiene más enlaces múltiples",
            Test::MostDoubleBonds => "tiene más enlaces dobles",
            Test::LowestPrincipalLocants => "da localizadores más bajos al grupo principal",
        }
    }
}

/// La secuencia de heteroátomos de P-44.2.1(c) y P-44.4.1(f), con el
/// nitrógeno entre el teluro y el fósforo. `None` para lo que no está en ella
/// —el carbono y el hidrógeno no son heteroátomos—.
pub(crate) fn in_sequence(z: u8) -> Option<usize> {
    const SEQUENCE: [u8; 22] = [
        9, 17, 35, 53, // F, Cl, Br, I
        8, 16, 34, 52, // O, S, Se, Te
        7,  // N
        15, 33, 51, 83, // P, As, Sb, Bi
        14, 32, 50, 82, // Si, Ge, Sn, Pb
        5, 13, 31, 49, 81, // B, Al, Ga, In, Tl
    ];
    SEQUENCE.iter().position(|element| *element == z)
}

/// El orden en que se aplican los criterios a una cadena principal. No es una
/// suma: es una eliminación por etapas.
pub const CHAIN_ORDER: [Test; 6] = [
    Test::MostPrincipalGroups,
    Test::GroupCarbonInside,
    Test::MostSkeletalAtoms,
    Test::MostMultipleBonds,
    Test::MostDoubleBonds,
    Test::LowestPrincipalLocants,
];

/// El orden para elegir entre estructuras, anillos y cadenas juntos: primero
/// lo de P-44.1, que manda sobre todo lo demás; después, lo propio de los
/// anillos (P-44.2.1) o de las cadenas (P-44.3); y al final, lo común
/// (P-44.4.1).
pub const STRUCTURE_ORDER: [Test; 13] = [
    Test::MostPrincipalGroups,
    Test::RingOverChain,
    // Después de decidir anillo o cadena, y no antes: si el progenitor es el
    // anillo, el carbono del carboxilo **no puede** estar en el esqueleto y el
    // sufijo es «-carboxílico» por fuerza. Es lo que hace del ácido benzoico
    // un derivado del benceno y no del ácido fórmico.
    Test::GroupCarbonInside,
    Test::Heterocycle,
    Test::HasNitrogen,
    Test::EarlierHeteroatom,
    Test::MoreRings,
    Test::MostSkeletalAtoms,
    Test::MoreHeteroatoms,
    Test::MoreHeteroatomsEarlier,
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
    /// Algunos de los descartados, los primeros [`SHOWN`].
    pub out: Vec<Vec<usize>>,
}

/// Cuántos descartados se guardan de cada etapa, para contarlos.
pub const SHOWN: usize = 6;

/// En qué se apoya una respuesta.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Status {
    /// Un criterio dejó uno solo.
    Decided,
    /// Quedaron varios y está demostrado que son el mismo.
    Symmetric,
    /// Quedaron varios que los criterios que hay no separan y no son el mismo, o no se
    /// pudo demostrar que lo fueran.
    Undecided,
    /// Hay demasiados candidatos y no se miraron todos: no hay ganador.
    Incomplete,
    /// El grupo principal no cuelga de un hidruro progenitor de carbono —una urea, un
    /// carbonato—: estos criterios no son los suyos.
    OutOfScope,
    /// No había ningún candidato.
    Empty,
}

/// El resultado de elegir, con el rastro de cómo se eligió.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Choice {
    /// El candidato elegido, o `None` si no se pudo decidir.
    pub winner: Option<Candidate>,
    /// Qué criterio descartó qué, en orden.
    pub steps: Vec<Step>,
    /// Los que quedaron empatados al acabar los criterios.
    pub tied: Vec<Candidate>,
    /// Si el empate se resolvió porque los candidatos son **equivalentes**
    /// —hay un automorfismo que lleva uno al otro— y entonces da igual cuál.
    pub tie_was_symmetry: bool,
    /// En qué se apoya la respuesta.
    pub status: Status,
}

impl Choice {
    fn none(status: Status) -> Choice {
        Choice { winner: None, steps: Vec::new(), tied: Vec::new(), tie_was_symmetry: false, status }
    }
}

/// Un candidato a progenitor: sus átomos, y si es un sistema de anillos o una
/// cadena. La diferencia importa: P-44.1.2.2 pone el anillo por delante.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Candidate {
    pub atoms: Vec<usize>,
    pub ring: bool,
    /// Cuántos anillos tiene el sistema, cero si es una cadena.
    pub rings: usize,
}

impl Candidate {
    pub fn chain(atoms: Vec<usize>) -> Candidate {
        Candidate { atoms, ring: false, rings: 0 }
    }
}

/// Lo que hace falta saber de la molécula para aplicar los criterios.
pub struct Where<'a> {
    pub m: &'a Molecule,
    /// Los átomos que llevan el grupo característico principal.
    pub principal: &'a [usize],
}

/// Elige entre candidatos aplicando los criterios en orden.
pub fn choose(at: &Where, candidates: &[Candidate], order: &[Test]) -> Choice {
    let mut alive: Vec<Candidate> = candidates.to_vec();
    let mut steps = Vec::new();
    if alive.is_empty() {
        return Choice::none(Status::Empty);
    }
    for test in order {
        if alive.len() == 1 {
            break;
        }
        // Un criterio que no se sabe aplicar corta: los de detrás no lo suplen.
        let Some(keys) = keys(at, &alive, *test) else { break };
        let before = alive.len();
        let best = keys.iter().max().expect("hay candidatos").clone();
        let out =
            || alive.iter().zip(&keys).filter(|(_, key)| **key != best).map(|(one, _)| one.atoms.clone());
        let out: Vec<Vec<usize>> = out().take(SHOWN).collect();
        let mut keep = keys.iter().map(|k| *k == best);
        alive.retain(|_| keep.next().unwrap_or(false));
        if alive.len() != before {
            steps.push(Step { test: *test, before, after: alive.len(), out });
        }
    }
    if alive.len() == 1 {
        return Choice { winner: alive.pop(), steps, ..Choice::none(Status::Decided) };
    }
    // Empate: sólo se rompe si los candidatos son equivalentes de verdad.
    if all_equivalent(at.m, &alive) {
        let winner = alive.iter().min_by(|a, b| a.atoms.cmp(&b.atoms)).cloned();
        return Choice { winner, steps, tied: alive, tie_was_symmetry: true, status: Status::Symmetric };
    }
    Choice { steps, tied: alive, ..Choice::none(Status::Undecided) }
}

/// La clave de un candidato para un criterio. Mayor es mejor, siempre: los
/// criterios de «localizadores más bajos» guardan el negativo, para que el
/// sentido de la comparación no cambie de un criterio a otro.
type Key = Vec<i64>;

/// Las claves de todos los que quedan, o `None` si a alguno no se le sabe aplicar.
fn keys(at: &Where, alive: &[Candidate], test: Test) -> Option<Vec<Key>> {
    use crate::numbering::{ring_candidates, Low, Parent, What};
    if test != Test::LowestPrincipalLocants {
        return Some(alive.iter().map(|candidate| key(at, candidate, test)).collect());
    }
    // Los localizadores del sufijo salen de numerar cada candidato como mejor le vaya, y
    // en un anillo sólo valen las numeraciones que respetan lo que va antes: los
    // heteroátomos y el hidrógeno indicado.
    let what = What { m: at.m, principal: at.principal, members: &[] };
    let mut before: Option<[Key; 2]> = None;
    let mut out = Vec::new();
    for candidate in alive {
        let mut ways = if candidate.ring {
            // Un sistema fusionado tiene numeración fija, y no está aquí.
            ring_candidates(at.m, &candidate.atoms)?
        } else {
            let mut back = candidate.atoms.clone();
            back.reverse();
            vec![candidate.atoms.clone(), back]
        };
        let parent = Parent::new(&what, &candidate.atoms);
        let mut fixed: [Key; 2] = Default::default();
        for (slot, low) in fixed.iter_mut().zip([Low::Heteroatoms, Low::IndicatedHydrogen]) {
            let keys: Vec<Key> = ways.iter().map(|way| parent.key(way, low)).collect::<Option<_>>()?;
            *slot = keys.iter().max()?.clone();
            let mut keep = keys.iter().map(|k| k == slot);
            ways.retain(|_| keep.next().unwrap_or(false));
        }
        // Si los heteroátomos no caen en los mismos sitios —una piridazina y una
        // pirimidina—, los separa un criterio anterior que no está.
        if before.get_or_insert_with(|| fixed.clone()) != &fixed {
            return None;
        }
        let locants: Vec<Key> =
            ways.iter().map(|way| parent.key(way, Low::Suffixes)).collect::<Option<_>>()?;
        out.push(locants.into_iter().max()?);
    }
    Some(out)
}

fn key(at: &Where, candidate: &Candidate, test: Test) -> Key {
    let m = at.m;
    let atoms = &candidate.atoms;
    let inside = |atom: &usize| atoms.contains(atom);
    match test {
        // Los grupos que están en la estructura y los que cuelgan de ella: el
        // carboxilo del ácido benzoico cuelga del anillo, y cuenta para él.
        Test::MostPrincipalGroups => vec![at
            .principal
            .iter()
            .filter(|site| inside(site) || m.neighbors(**site).iter().any(|neighbor| inside(&neighbor.atom)))
            .count() as i64],
        Test::GroupCarbonInside => vec![at.principal.iter().filter(|site| inside(site)).count() as i64],
        Test::RingOverChain => vec![i64::from(candidate.ring)],
        Test::Heterocycle => {
            vec![i64::from(candidate.ring && atoms.iter().any(|atom| m.atoms()[*atom].z != 6))]
        }
        Test::HasNitrogen => vec![i64::from(atoms.iter().any(|atom| m.atoms()[*atom].z == 7))],
        Test::EarlierHeteroatom => {
            // El que va antes en la secuencia; en negativo, para que «antes»
            // siga siendo «mayor».
            let best = atoms.iter().filter_map(|atom| in_sequence(m.atoms()[*atom].z)).min();
            vec![best.map_or(i64::MIN, |rank| -(rank as i64))]
        }
        Test::MoreRings => vec![candidate.rings as i64],
        Test::MostSkeletalAtoms => vec![atoms.len() as i64],
        Test::MoreHeteroatoms => {
            vec![atoms.iter().filter(|atom| m.atoms()[**atom].z != 6).count() as i64]
        }
        Test::MoreHeteroatomsEarlier => {
            // Cuántos hay de cada rango, en orden: comparado término a
            // término, gana quien tenga más de los que van antes.
            let mut counts = vec![0; 22];
            for atom in atoms {
                if let Some(rank) = in_sequence(m.atoms()[*atom].z) {
                    counts[rank] += 1;
                }
            }
            counts
        }
        Test::MostMultipleBonds => vec![bonds_within(m, candidate, |order| order > 1) as i64],
        Test::MostDoubleBonds => vec![bonds_within(m, candidate, |order| order == 2) as i64],
        Test::LowestPrincipalLocants => Vec::new(), // Lo contesta `keys`, que ve a todos.
    }
}

/// Cuántos enlaces del candidato cumplen la condición: los que tienen los dos
/// extremos dentro. Los que salen fuera no son suyos.
fn bonds_within(m: &Molecule, candidate: &Candidate, want: impl Fn(i32) -> bool) -> usize {
    (0..m.bond_count())
        .filter(|bond| {
            let (a, b) = m.ends(*bond);
            candidate.atoms.contains(&a) && candidate.atoms.contains(&b) && want(m.order(*bond))
        })
        .count()
}

/// Si todos los candidatos son equivalentes entre sí: **un mismo** automorfismo del
/// grafo lleva cada uno entero al primero —una cadena, en uno de sus dos sentidos; un
/// sistema de anillos, como conjunto—.
fn all_equivalent(m: &Molecule, candidates: &[Candidate]) -> bool {
    use crate::symmetry::{classes, Same, Symmetry};
    let Some((first, rest)) = candidates.split_first() else { return true };
    if rest.iter().any(|other| other.ring != first.ring || other.atoms.len() != first.atoms.len()) {
        return false;
    }
    if !first.ring {
        // Dos cadenas que pasan por clases distintas no son equivalentes, y verlo es
        // barato.
        let classes = classes(m);
        let seen = |candidate: &Candidate| -> Vec<usize> {
            let path: Vec<usize> = candidate.atoms.iter().map(|atom| classes.of_atom[*atom]).collect();
            let back: Vec<usize> = path.iter().rev().copied().collect();
            path.min(back)
        };
        let model = seen(first);
        if rest.iter().any(|other| seen(other) != model) {
            return false;
        }
        // Y en un bosque basta: dos átomos de la misma clase llevan ramas isomorfas en
        // cada dirección, así que el camino se lleva paso a paso y las ramas detrás.
        if crate::cycles::cyclomatic(m) == 0 {
            return true;
        }
    }
    let mut symmetry = Symmetry::new(m);
    rest.iter().all(|other| {
        let same = if first.ring {
            symmetry.sets(&first.atoms, &other.atoms)
        } else {
            symmetry.paths(&first.atoms, &other.atoms, true)
        };
        same == Same::Proven
    })
}

/// Las cadenas candidatas de un esqueleto: los caminos entre átomos terminales, de
/// todos los fragmentos, y un átomo suelto como cadena de uno. En un árbol son todos
/// los caminos entre hojas; con anillos, se recorren sin repetir átomo.
///
/// `allowed` dice qué átomos pueden formar parte de la cadena: así se deja
/// fuera lo que ya es de un anillo, o los hidrógenos.
///
/// Es una lista, y tiene un tope. Si no caben todas y el esqueleto es un bosque, la
/// lista lleva **siempre** una de las más largas. Quien necesite la mejor según los
/// criterios no la busque aquí: para eso está [`principal_chain`].
pub fn chains(m: &Molecule, allowed: &dyn Fn(usize) -> bool) -> Vec<Vec<usize>> {
    let (mut found, complete) = list_chains(m, allowed, CHAINS);
    if !complete {
        let plain = Forest::new(m, allowed, &[]);
        if let Some(longest) = plain.and_then(|forest| forest.best(1).0.pop()) {
            let back: Vec<usize> = longest.iter().rev().copied().collect();
            if !found.iter().any(|path| *path == longest || *path == back) {
                found.push(longest);
            }
        }
    }
    found
}

/// Las cadenas, hasta un tope, y si están todas.
fn list_chains(m: &Molecule, allowed: &dyn Fn(usize) -> bool, limit: usize) -> (Vec<Vec<usize>>, bool) {
    let inside: Vec<bool> = (0..m.atom_count()).map(allowed).collect();
    let near = |atom: usize| m.neighbors(atom).iter().map(|n| n.atom).filter(|other| inside[*other]);
    let end: Vec<bool> = (0..m.atom_count()).map(|atom| inside[atom] && near(atom).count() <= 1).collect();
    let mut found = Vec::new();
    let mut seen = vec![false; m.atom_count()];
    // Con anillos los caminos pueden ser exponenciales aunque lleguen pocos a un final:
    // también se cuentan los pasos.
    let mut steps = limit.saturating_mul(200);
    for start in (0..m.atom_count()).filter(|atom| end[*atom]) {
        let mut path = vec![start];
        let mut cursor = vec![0usize];
        seen[start] = true;
        if near(start).next().is_none() {
            if found.len() == limit {
                return (found, false);
            }
            found.push(path.clone());
        }
        while let Some(at) = path.last().copied() {
            let next = m.neighbors(at).get(*cursor.last().expect("van a la par"));
            let Some(next) = next.map(|n| n.atom) else {
                seen[at] = false;
                path.pop();
                cursor.pop();
                continue;
            };
            *cursor.last_mut().expect("van a la par") += 1;
            if !inside[next] || seen[next] {
                continue;
            }
            if steps == 0 {
                return (found, false);
            }
            steps -= 1;
            path.push(next);
            // Cada camino se ve desde sus dos extremos: se guarda una vez.
            if end[next] && start < next {
                if found.len() == limit {
                    return (found, false);
                }
                found.push(path.clone());
            }
            seen[next] = true;
            cursor.push(0);
        }
    }
    (found, true)
}

/// Las cuentas de un camino, en el orden en que mandan: grupos principales que lleva,
/// cuántos tiene en el esqueleto, átomos, enlaces múltiples, dobles.
///
/// Se comparan término a término; no se suman entre sí.
type Tally = [i64; 5];

fn plus(a: Tally, b: Tally) -> Tally {
    std::array::from_fn(|i| a[i] + b[i])
}

/// Un esqueleto sin anillos, preparado para buscar en él los mejores caminos.
struct Forest<'a> {
    m: &'a Molecule,
    /// Los átomos, cada padre antes que sus hijos.
    order: Vec<usize>,
    parent: Vec<Option<(usize, usize)>>,
    inside: Vec<bool>,
    weight: Vec<Tally>,
    site: Vec<bool>,
}

impl<'a> Forest<'a> {
    /// `None` si lo permitido tiene algún ciclo.
    fn new(m: &'a Molecule, allowed: &dyn Fn(usize) -> bool, principal: &[usize]) -> Option<Forest<'a>> {
        let n = m.atom_count();
        let inside: Vec<bool> = (0..n).map(allowed).collect();
        let mut site = vec![false; n];
        principal.iter().for_each(|atom| site[*atom] = true);
        let mut forest =
            Forest { m, order: Vec::new(), parent: vec![None; n], inside, weight: vec![[0; 5]; n], site };
        let mut seen = vec![false; n];
        for root in 0..n {
            if seen[root] || !forest.inside[root] {
                continue;
            }
            seen[root] = true;
            let mut head = forest.order.len();
            forest.order.push(root);
            while head < forest.order.len() {
                let atom = forest.order[head];
                head += 1;
                for near in m.neighbors(atom) {
                    if !forest.inside[near.atom]
                        || forest.parent[atom].is_some_and(|(_, bond)| bond == near.bond)
                    {
                        continue;
                    }
                    if std::mem::replace(&mut seen[near.atom], true) {
                        return None;
                    }
                    forest.parent[near.atom] = Some((atom, near.bond));
                    forest.order.push(near.atom);
                }
            }
        }
        for atom in 0..n {
            // El grupo que está en el átomo y los que cuelgan de él. Los que están en
            // el átomo de al lado del propio camino se descuentan en el enlace.
            let own = i64::from(forest.site[atom]);
            let beside = m.neighbors(atom).iter().filter(|near| forest.site[near.atom]).count() as i64;
            forest.weight[atom] = [own + beside, own, 1, 0, 0];
        }
        Some(forest)
    }

    fn link(&self, a: usize, b: usize, bond: usize) -> Tally {
        let order = self.m.order(bond);
        let twice = i64::from(self.site[a]) + i64::from(self.site[b]);
        [-twice, 0, 0, i64::from(order > 1), i64::from(order == 2)]
    }

    /// Los mejores caminos, hasta un tope, y si están todos.
    ///
    /// Alargar un camino nunca lo empeora —suma un átomo, y ningún grupo se resta más
    /// veces de las que se sumó—, así que los mejores van de punta a punta.
    fn best(&self, limit: usize) -> (Vec<Vec<usize>>, bool) {
        let n = self.m.atom_count();
        // Lo mejor que se puede bajar desde cada átomo, y por qué hijos.
        let mut down: Vec<Tally> = self.weight.clone();
        let mut by: Vec<Vec<(Tally, usize)>> = vec![Vec::new(); n];
        let mut top: Option<Tally> = None;
        for atom in self.order.iter().rev().copied() {
            by[atom].sort_by(|a, b| b.cmp(a));
            let through = match &by[atom][..] {
                [] => self.weight[atom],
                [one] => plus(self.weight[atom], one.0),
                [one, two, ..] => plus(self.weight[atom], plus(one.0, two.0)),
            };
            if top.is_none_or(|best| through > best) {
                top = Some(through);
            }
            if let Some((best, _)) = by[atom].first() {
                down[atom] = plus(self.weight[atom], *best);
            }
            if let Some((parent, bond)) = self.parent[atom] {
                by[parent].push((plus(down[atom], self.link(atom, parent, bond)), atom));
            }
        }
        let Some(top) = top else { return (Vec::new(), true) };
        let mut found = Vec::new();
        for apex in self.order.iter().copied() {
            let kids = &by[apex];
            let mut pairs: Vec<(Option<usize>, Option<usize>)> = Vec::new();
            match &kids[..] {
                [] if self.weight[apex] == top => pairs.push((None, None)),
                [one] if plus(self.weight[apex], one.0) == top => pairs.push((Some(one.1), None)),
                [_, _, ..] => {
                    // Ordenados de mejor a peor: en cuanto uno no llega, los de detrás
                    // tampoco.
                    for (i, one) in kids.iter().enumerate() {
                        let reach = |two: &(Tally, usize)| plus(self.weight[apex], plus(one.0, two.0)) == top;
                        let before = pairs.len();
                        pairs.extend(
                            kids[i + 1..]
                                .iter()
                                .take_while(|two| reach(two))
                                .map(|two| (Some(one.1), Some(two.1))),
                        );
                        if pairs.len() == before || pairs.len() > limit {
                            break;
                        }
                    }
                }
                _ => {}
            }
            for (left, right) in pairs {
                let room = limit + 1 - found.len();
                let lefts = self.descents(&by, left, room);
                let rights = self.descents(&by, right, room);
                for one in &lefts {
                    for two in &rights {
                        if found.len() == limit {
                            return (found, false);
                        }
                        let mut path: Vec<usize> = one.iter().rev().copied().collect();
                        path.push(apex);
                        path.extend(two);
                        found.push(path);
                    }
                }
            }
        }
        (found, true)
    }

    /// Las mejores bajadas desde un átomo, hasta un tope. Una vacía si no hay átomo.
    fn descents(&self, by: &[Vec<(Tally, usize)>], from: Option<usize>, limit: usize) -> Vec<Vec<usize>> {
        let Some(from) = from else { return vec![Vec::new()] };
        let mut done = Vec::new();
        let mut open = vec![vec![from]];
        while let Some(mut path) = open.pop() {
            loop {
                let kids = &by[*path.last().expect("no está vacía")];
                let Some(best) = kids.first() else { break };
                for other in kids[1..].iter().take_while(|kid| kid.0 == best.0) {
                    if done.len() + open.len() < limit {
                        let mut fork = path.clone();
                        fork.push(other.1);
                        open.push(fork);
                    }
                }
                path.push(best.1);
            }
            done.push(path);
            if done.len() >= limit {
                break;
            }
        }
        done
    }
}

/// Si el grupo principal es de la familia del ácido carbónico: su carbono no lleva cadena,
/// y el progenitor no es un hidrocarburo.
fn is_carbonic(principal: &Principal) -> bool {
    principal.kinds.iter().any(|kind| {
        matches!(
            kind,
            Kind::CarbonicAcid
                | Kind::CarbamicAcid
                | Kind::CarbonateIon
                | Kind::CarbamateIon
                | Kind::Carbonate
                | Kind::Carbamate
                | Kind::Haloformate
                | Kind::Thiocarbonate
                | Kind::Thiocarbamate
                | Kind::Urea
                | Kind::Thiourea
        )
    })
}

/// Los carbonos que pueden ser de una cadena: fuera de los anillos, y sin el de un
/// nitrilo que no sea el grupo principal, que se cita entero como «ciano».
fn chain_atoms(m: &Molecule, principal: &Principal) -> Vec<bool> {
    let mut free: Vec<bool> = m.atoms().iter().map(|atom| atom.z == 6).collect();
    for (atom, ring) in m.rings().atom_in_ring.iter().enumerate() {
        free[atom] &= !ring;
    }
    if !principal.kinds.contains(&Kind::Nitrile) {
        for group in groups::find(m).iter().filter(|group| group.kind == Kind::Nitrile) {
            free[group.center] = false;
        }
    }
    free
}

/// Elige entre las cadenas y, si los hay, los sistemas de anillos.
fn choose_parent(m: &Molecule, principal: &Principal, mut rings: Vec<Candidate>, order: &[Test]) -> Choice {
    if is_carbonic(principal) {
        return Choice::none(Status::OutOfScope);
    }
    let free = chain_atoms(m, principal);
    let allowed = |atom: usize| free[atom];
    let (listed, complete) = list_chains(m, &allowed, LISTED);
    let (paths, complete) = if complete {
        (listed, true)
    } else {
        // Las cadenas no llevan anillos, así que esto siempre es un bosque.
        Forest::new(m, &allowed, &principal.sites).map_or((Vec::new(), false), |forest| forest.best(BEST))
    };
    rings.extend(paths.into_iter().map(Candidate::chain));
    let choice = choose(&Where { m, principal: &principal.sites }, &rings, order);
    // Si faltan cadenas por mirar y al final quedó alguna, pudo quedar otra mejor. Si ganó
    // un anillo, no: las que faltan son iguales que las que perdieron.
    let chain_left = choice.winner.iter().chain(&choice.tied).any(|candidate| !candidate.ring);
    if !complete && chain_left {
        return Choice { steps: choice.steps, tied: choice.tied, ..Choice::none(Status::Incomplete) };
    }
    choice
}

/// La cadena principal de una molécula acíclica, con el rastro de por qué es
/// ésa.
///
/// La cadena es de carbonos: la nomenclatura de reemplazo, la que mete
/// heteroátomos en el esqueleto del progenitor, no está aquí. Si se dejara entrar un
/// heteroátomo, el oxígeno del propio carboxilo alargaría la cadena y el ácido
/// butanoico tendría cinco átomos de cadena.
///
/// Con anillos en la molécula, esto no contesta: para eso está
/// [`principal_structure`], que los tiene en cuenta. Tampoco sin carbonos.
pub fn principal_chain(m: &Molecule) -> Option<Choice> {
    if !m.rings().rings.is_empty() {
        return None;
    }
    let choice = choose_parent(m, &principal_group(m), Vec::new(), &CHAIN_ORDER);
    (choice.status != Status::Empty).then_some(choice)
}

/// La estructura progenitora de una molécula: un sistema de anillos o una
/// cadena, con el rastro de qué criterio descartó a los demás.
///
/// Los candidatos son los sistemas de anillos de la molécula y las cadenas de
/// carbonos que no son de ningún anillo. Se aplican, en orden, los criterios
/// de [`STRUCTURE_ORDER`]: primero lo de P-44.1, que manda sobre todo lo
/// demás; después lo propio de anillos y cadenas; y al final lo común.
///
/// **Lo que esto no hace todavía**: los subcriterios de P-44.2.2 entre
/// sistemas policíclicos del mismo tipo —espiro, fusionado, puenteado, von
/// Baeyer, ensamblaje—, la nomenclatura de reemplazo, los criterios de
/// P-44.4.1 que van de (c) a (g) y de (i) a (l), y los de P-45, que cuentan
/// sustituyentes. Cuando los criterios que hay no deciden y los candidatos no son
/// equivalentes, no se elige. Una hoja con varios fragmentos se mira entera, como una
/// sola pregunta.
pub fn principal_structure(m: &Molecule) -> Choice {
    let rings = m
        .rings()
        .systems
        .iter()
        .map(|system| {
            let mut atoms = system.atoms.clone();
            atoms.sort_unstable();
            Candidate { atoms, ring: true, rings: system.rings.len() }
        })
        .collect();
    choose_parent(m, &principal_group(m), rings, &STRUCTURE_ORDER)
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
        let winner = choice.winner.expect("se decide").atoms;
        assert!(winner.contains(&0), "la cadena principal pasa por el carboxilo: {}", written(&m, &winner));
        assert_eq!(winner.len(), 4, "cuatro carbonos: {}", written(&m, &winner));
        // Y el criterio que lo decidió fue el del carbono del grupo dentro
        // del esqueleto: las dos cadenas **llevan** el carboxilo —una lo
        // tiene dentro y la otra colgando—, así que P-44.1.1 no las separa.
        // Las separa que se prefiera «-oico» a «-carboxílico».
        assert_eq!(choice.steps[0].test, Test::GroupCarbonInside);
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
        let winner = choice.winner.expect("se decide").atoms;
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
        let winner = choice.winner.expect("se decide").atoms;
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
        assert_eq!(choice.winner.as_ref().expect("hay").atoms.len(), 3);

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
        for test in STRUCTURE_ORDER {
            assert!(test.reference().starts_with("P-"), "{test:?}");
            assert!(!test.told().is_empty());
        }
        // Todos los de P-44 se leyeron palabra por palabra. El único que no es
        // el del carbono del grupo en el esqueleto, que sale de la elección de
        // sufijo (P-65.1.1.1) y está anotado en AUDIT_QUEUE.md.
        for test in STRUCTURE_ORDER {
            assert_eq!(
                test.verbatim(),
                test != Test::GroupCarbonInside,
                "{test:?} dice de dónde sale: {}",
                test.reference()
            );
        }
        // Y el orden de P-44.4.1: los enlaces múltiples antes que los dobles,
        // y los dos antes que el localizador del sufijo.
        let at = |test: Test| STRUCTURE_ORDER.iter().position(|other| *other == test).expect("está");
        assert!(at(Test::MostPrincipalGroups) < at(Test::RingOverChain), "P-44.1.1 antes que todo");
        assert!(at(Test::MoreRings) < at(Test::MostSkeletalAtoms), "P-44.2.1: (d) antes que (e)");
        assert!(at(Test::MostSkeletalAtoms) < at(Test::MostMultipleBonds), "P-44.3(b) antes que P-44.4.1(a)");
        assert!(at(Test::MostMultipleBonds) < at(Test::MostDoubleBonds), "P-44.4.1: (a) antes que (b)");
        assert!(at(Test::MostDoubleBonds) < at(Test::LowestPrincipalLocants), "(b) antes que (h)");
    }

    /// PA-04: las secuencias de localizadores que se comparan tienen siempre el mismo
    /// largo, porque P-44.1.1 ya dejó sólo a los que llevan los mismos grupos. Qué hacer
    /// con secuencias de distinto largo no llega a preguntarse.
    #[test]
    fn the_locant_lists_compared_always_have_the_same_length() {
        let mut dice = crate::testing::Dice::new(23);
        let mut compared = 0;
        for _ in 0..400 {
            let m = random_tree(&mut dice, 14, true);
            let principal = principal_group(&m);
            let at = Where { m: &m, principal: &principal.sites };
            let mut alive: Vec<Candidate> =
                chains(&m, &|atom| m.atom(atom).z == 6).into_iter().map(Candidate::chain).collect();
            for test in CHAIN_ORDER {
                let all = keys(&at, &alive, test).expect("en una cadena se aplican todos");
                if test == Test::LowestPrincipalLocants && alive.len() > 1 {
                    assert!(all.iter().all(|k| k.len() == all[0].len()));
                    compared += 1;
                }
                let best = all.iter().max().expect("hay").clone();
                let mut keep = all.iter().map(|k| *k == best);
                alive.retain(|_| keep.next().expect("a la par"));
            }
        }
        assert!(compared > 50, "{compared}");
    }

    /// Un árbol al azar de carbonos, con hidroxilos y dobles enlaces si se piden.
    fn random_tree(dice: &mut crate::testing::Dice, size: usize, dressed: bool) -> Molecule {
        let mut atoms = vec![("C", 4, 0)];
        let mut bonds = Vec::new();
        // Puede no quedar sitio: un carbono con cuatro hidroxilos está completo.
        while atoms.len() < size && atoms.iter().any(|atom| atom.0 == "C" && atom.1 > 0) {
            let at = dice.below(atoms.len());
            let oxygen = dressed && dice.below(5) == 0;
            let order = if dressed && !oxygen && dice.below(6) == 0 { 2 } else { 1 };
            if atoms[at].0 != "C" || atoms[at].1 < order {
                continue;
            }
            atoms[at].1 -= order;
            atoms.push(if oxygen { ("O", 1, 0) } else { ("C", 4 - order, 0) });
            bonds.push((at as i64 + 1, atoms.len() as i64, order));
        }
        drawn(&atoms, &bonds)
    }

    /// La búsqueda directa contra listarlas todas: los mismos caminos, ni uno más ni uno
    /// menos, en árboles al azar.
    #[test]
    fn the_direct_search_finds_exactly_the_best_listed_chains() {
        let mut dice = crate::testing::Dice::new(41);
        for round in 0..400 {
            let size = 3 + dice.below(25);
            let m = random_tree(&mut dice, size, round % 4 != 0);
            let principal = principal_group(&m);
            let free = chain_atoms(&m, &principal);
            let allowed = |atom: usize| free[atom];
            let (listed, complete) = list_chains(&m, &allowed, usize::MAX);
            assert!(complete);
            let at = Where { m: &m, principal: &principal.sites };
            let tally = |path: &Vec<usize>| -> Vec<i64> {
                let candidate = Candidate::chain(path.clone());
                CHAIN_ORDER[..5].iter().flat_map(|test| key(&at, &candidate, *test)).collect()
            };
            let best = listed.iter().map(&tally).max().expect("hay carbonos");
            let normal = |mut path: Vec<usize>| {
                if path.first() > path.last() {
                    path.reverse();
                }
                path
            };
            let mut want: Vec<_> =
                listed.into_iter().filter(|path| tally(path) == best).map(normal).collect();
            let (found, all) =
                Forest::new(&m, &allowed, &principal.sites).expect("es un árbol").best(usize::MAX - 1);
            assert!(all);
            let mut found: Vec<_> = found.into_iter().map(normal).collect();
            want.sort();
            found.sort();
            assert_eq!(found, want);
        }
    }

    /// Átomos de la cadena más larga, por doble recorrido a lo ancho: no comparte nada
    /// con la búsqueda.
    fn diameter(m: &Molecule) -> usize {
        let far = |from: usize| {
            let far = crate::topology::distances(m, &[from], &crate::topology::Walk::anywhere());
            let (at, most) = far.iter().enumerate().max_by_key(|(_, d)| **d).expect("hay");
            (at, most.expect("conexo") as usize)
        };
        far(far(0).0).1 + 1
    }

    /// PA-01: los dos árboles que daban una cadena que no era la más larga.
    #[test]
    fn a_big_tree_gives_its_longest_chain_whatever_the_order_of_its_atoms() {
        // 326 átomos: 110 de esqueleto con dos metilos en cada carbono interior.
        let mut comb = vec![("C", 0, 0); 110];
        comb[0].1 = 3;
        comb[109].1 = 3;
        let mut links: Vec<_> = (1..110).map(|i| (i, i + 1, 1)).collect();
        for at in 2..110 {
            for _ in 0..2 {
                comb.push(("C", 3, 0));
                links.push((at, comb.len() as i64, 1));
            }
        }
        let comb = drawn(&comb, &links);
        // 552 átomos: un árbol binario de profundidad ocho y dos brazos de veinte.
        let mut bonds: Vec<(i64, i64, i32)> = (2..=511).map(|i| (i / 2, i, 1)).collect();
        bonds.push((1, 512, 1));
        for arm in 0..2 {
            for i in 0..20 {
                let atom = 513 + arm * 20 + i;
                bonds.push((if i == 0 { 512 } else { atom - 1 }, atom, 1));
            }
        }
        let mut cluster = vec![("C", 4, 0); 552];
        for (a, b, _) in &bonds {
            cluster[*a as usize - 1].1 -= 1;
            cluster[*b as usize - 1].1 -= 1;
        }
        let cluster = drawn(&cluster, &bonds);
        let mut dice = crate::testing::Dice::new(13);
        for (m, atoms, longest) in [(comb, 326, 110), (cluster, 552, 41)] {
            assert_eq!((m.atom_count(), diameter(&m)), (atoms, longest));
            for _ in 0..5 {
                let m = crate::testing::shuffled(&m, &mut dice).m;
                let choice = principal_chain(&m).expect("hay cadena");
                assert_eq!(choice.winner.expect("se decide").atoms.len(), longest, "{:?}", choice.status);
                let listed = chains(&m, &|_| true);
                assert_eq!(listed.iter().map(Vec::len).max(), Some(longest), "la lista también la lleva");
            }
        }
    }

    /// Con demasiados empatados no hay ganador, y se dice por qué.
    #[test]
    fn an_unfinished_search_never_has_a_winner() {
        // Un árbol binario completo: 512 × 512 cadenas igual de largas.
        let n = 2_047i64;
        let mut atoms = vec![("C", 1, 0); n as usize];
        atoms[0].1 = 2;
        atoms[1_023..].iter_mut().for_each(|atom| atom.1 = 3);
        let bonds: Vec<_> = (2..=n).map(|i| (i / 2, i, 1)).collect();
        let choice = principal_chain(&drawn(&atoms, &bonds)).expect("contesta");
        assert_eq!((choice.winner, choice.status), (None, Status::Incomplete));
    }

    /// PA-02 y PA-03: los fragmentos de un carbono cuentan, y el carbono de un «ciano» no.
    #[test]
    fn single_carbons_are_candidates_and_a_cyano_carbon_is_not() {
        let carbons = |m: &Molecule| chains(m, &|atom| m.atom(atom).z == 6).len();
        let ether = drawn(&[("C", 3, 0), ("O", 0, 0), ("C", 3, 0)], &[(1, 2, 1), (2, 3, 1)]);
        assert_eq!(carbons(&ether), 2);
        assert_eq!(principal_chain(&ether).expect("hay").status, Status::Symmetric);
        let mixed = drawn(&[("C", 4, 0), ("C", 3, 0), ("C", 3, 0)], &[(2, 3, 1)]);
        assert_eq!(carbons(&mixed), 2);
        // Ácido 3-cianopropanoico: tres carbonos. Butanonitrilo: cuatro.
        let acid = drawn(
            &[("N", 0, 0), ("C", 0, 0), ("C", 2, 0), ("C", 2, 0), ("C", 0, 0), ("O", 0, 0), ("O", 1, 0)],
            &[(1, 2, 3), (2, 3, 1), (3, 4, 1), (4, 5, 1), (5, 6, 2), (5, 7, 1)],
        );
        assert_eq!(principal_chain(&acid).expect("hay").winner.expect("una").atoms.len(), 3);
        let nitrile = drawn(
            &[("N", 0, 0), ("C", 0, 0), ("C", 2, 0), ("C", 2, 0), ("C", 3, 0)],
            &[(1, 2, 3), (2, 3, 1), (3, 4, 1), (4, 5, 1)],
        );
        assert_eq!(principal_chain(&nitrile).expect("hay").winner.expect("una").atoms.len(), 4);
        // Y de una urea no se inventa cadena.
        let urea =
            drawn(&[("C", 0, 0), ("O", 0, 0), ("N", 2, 0), ("N", 2, 0)], &[(1, 2, 2), (1, 3, 1), (1, 4, 1)]);
        assert_eq!(principal_chain(&urea).expect("contesta").status, Status::OutOfScope);
    }

    /// NU-03: dos ciclohexanonas iguales son el mismo progenitor las una un puente o no, y
    /// empiece donde empiece la lista de átomos de cada una.
    #[test]
    fn two_equal_rings_tie_by_symmetry_wherever_their_atoms_start() {
        for joined in [true, false] {
            let mut atoms = Vec::new();
            let mut bonds = Vec::new();
            for ring in 0..2i64 {
                let base = ring * 6 + 1;
                let (carbonyl, other) = if ring == 0 { (0, 3) } else { (3, 0) };
                for i in 0..6 {
                    let h = if i == carbonyl { 0 } else { 2 - i32::from(joined && i == other) };
                    atoms.push(("C", h, 0));
                    bonds.push((base + i, base + (i + 1) % 6, 1));
                }
                bonds.push((base + carbonyl, 13 + ring, 2));
                if joined {
                    bonds.push((base + other, 15, 1));
                }
            }
            atoms.extend([("O", 0, 0), ("O", 0, 0)]);
            if joined {
                atoms.push(("C", 2, 0));
            }
            let m = drawn(&atoms, &bonds);
            let choice = principal_structure(&m);
            assert_eq!(choice.status, Status::Symmetric, "{joined}: {choice:?}");
            assert!(choice.winner.expect("uno").ring);
        }
    }
}
