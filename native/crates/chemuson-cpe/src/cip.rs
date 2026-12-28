//! Prioridades de Cahn, Ingold y Prelog: quién va delante de quién.
//!
//! Lo que hace falta para decir R o S, o E o Z, es ordenar los
//! sustituyentes de un átomo. Aquí se ordenan, y **sólo** se ordenan: este
//! módulo no mira ninguna geometría y por tanto no asigna ningún
//! descriptor. Quien tenga el dibujo delante junta este orden con la
//! disposición en el espacio y ya tiene el descriptor.
//!
//! # El árbol jerárquico
//!
//! Cada sustituyente se despliega en su árbol jerárquico, el de CIP
//! (P-92.1.4):
//!
//! - **Enlace múltiple** (P-92.1.4.2): se parte en dos o tres enlaces. Un
//!   `C=O` cuelga del carbono un oxígeno de verdad y un oxígeno duplicado, y
//!   del oxígeno un carbono duplicado. Lo que se duplica es el átomo, no lo
//!   que lleva colgando.
//! - **Anillo** (P-92.1.4.3): se corta al volver a un átomo por el que ya se
//!   pasó, y en el corte queda un duplicado de ese átomo. Así el árbol de
//!   una molécula cíclica es finito.
//! - Los hidrógenos cuentan, explícitos o implícitos.
//!
//! Un duplicado no lleva nada colgando: la norma dice que lleva átomos
//! fantasma de número atómico cero, y aquí no se materializan porque **un
//! nodo que falta se compara como fantasma**, que es lo mismo y ocupa menos.
//!
//! # Las reglas, y en qué orden
//!
//! P-92.1.3: «The Sequence Rules are hierarchical, i.e., each rule must be
//! exhaustively applied in the order given until a decision is reached», y
//! P-92.1.5(d): primero la regla 1 **agotada**, y sólo si no decide, la 2.
//! Por eso cada regla recorre el árbol **entero**, esfera a esfera, antes de
//! que se mire la siguiente. Una diferencia isotópica de la primera esfera
//! no decide nada mientras quede una diferencia constitucional en la quinta.
//!
//! | Regla | Qué dice | Aquí |
//! | --- | --- | --- |
//! | 1a (P-92.2.1) | Número atómico mayor, primero | **sí** |
//! | 1b (P-92.2.2) | De dos duplicados, va delante el del átomo más cercano a la raíz | **sí** |
//! | 2 (P-92.3) | Número másico mayor, primero | **sí** |
//! | 3 (P-92.4) | *Z* antes que *E* | no |
//! | 4 (P-92.5) | Como-contra; *R* antes que *S* | no |
//! | 5 (P-92.6) | *R* antes que *S* | no |
//!
//! Las tres últimas sólo hacen falta cuando dos ramas son iguales hasta en
//! la constitución y en los isótopos, y se diferencian nada más que por su
//! estereoquímica. Eso no se inventa: cuando pasa, la respuesta es un empate
//! que [`tie`] denuncia, y quien pregunte sabe que ahí no hay respuesta en
//! vez de recibir una al azar.
//!
//! # Regla 2 y los isótopos
//!
//! P-92.3: «When isotopes are present in a molecule, Sequence Rule 1 is
//! first applied ignoring isotopic differences […] When no decision can be
//! reached isotopes are then taken into consideration, arranged in
//! decreasing order of their atomic mass, i.e. `3H > 2H > 1H (or H)` and
//! `81Br > Br > 79Br`».
//!
//! Lo importante de esos dos ejemplos es que el átomo **sin declarar** no va
//! el primero ni el último: va en el medio, donde lo pone su masa. Un `79Br`
//! declarado va **detrás** de un bromo sin declarar. Lo que la norma no dice
//! es con qué número se compara el que no declara nada; aquí se usa su peso
//! atómico estándar, que es la lectura que reproduce los dos ejemplos, y
//! queda dicho que eso es **convención de implementación** y no texto
//! normativo.
//!
//! Con esa convención, un elemento y su isótopo dominante caen casi en el
//! mismo sitio —el hidrógeno natural pesa 1,008 y el `1H` pesa 1— y la norma
//! los escribe juntos, «1H (or H)». Por eso dos masas que difieren en menos
//! de [`SAME_MASS`] se tienen por iguales: así `1H` y `H` empatan, y `12C` y
//! `C` también, mientras `81Br > Br > 79Br` se decide.

use std::cmp::Ordering;

use crate::graph::Molecule;

/// Cuántos nodos se despliegan como mucho por rama. Un árbol jerárquico
/// crece deprisa, y una molécula grande puede dar millones de nodos; pasado
/// este tope se dice que no se pudo, en vez de quedarse pensando.
const BUDGET: usize = 20_000;

/// Cuántas esferas se recorren como mucho al comparar. Si se llega al tope
/// sin diferencia, la comparación **no** declara iguales a los dos
/// sustituyentes por su cuenta: lo dice (`Reason::limit`), y arriba eso es un
/// empate, que es la respuesta segura.
const SPHERES: usize = 64;

/// El número atómico de un nodo fantasma: el que rellena donde a un árbol le
/// falta rama. Va el último por la regla 1a.
const PHANTOM: u16 = 0;

/// Dos masas que difieren menos que esto son la misma a efectos de la regla
/// 2. Separa un isótopo de otro —y de su elemento, cuando la diferencia es
/// de una unidad— sin separar un elemento de su isótopo dominante, que la
/// norma escribe junto: «1H (or H)».
const SAME_MASS: f64 = 0.1;

/// Un sustituyente visto desde el centro.
#[derive(Clone, Debug, PartialEq)]
pub struct Branch {
    /// El átomo vecino, o `None` si es un hidrógeno implícito.
    pub atom: Option<usize>,
    /// Por qué enlace se sale del centro, si hay enlace.
    pub bond: Option<usize>,
    tree: Node,
}

/// Lo que sale de comparar los sustituyentes de un átomo.
#[derive(Clone, Debug, PartialEq)]
pub enum Order {
    /// Los sustituyentes, de mayor a menor prioridad.
    Ranked(Vec<Branch>),
    /// No se pudo ordenar, y por qué.
    Undecided(&'static str),
}

/// Las reglas que este motor sabe aplicar, en su orden normativo.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Rule {
    /// P-92.2.1: número atómico mayor, primero.
    AtomicNumber,
    /// P-92.2.2: de dos duplicados, primero el del átomo más cercano a la
    /// raíz del árbol.
    DuplicateDistance,
    /// P-92.3: número másico mayor, primero.
    MassNumber,
}

impl Rule {
    /// Las tres, en el orden en que hay que agotarlas.
    pub const ALL: [Rule; 3] = [Rule::AtomicNumber, Rule::DuplicateDistance, Rule::MassNumber];

    /// Cómo se llama en la norma.
    pub fn name(self) -> &'static str {
        match self {
            Rule::AtomicNumber => "1a",
            Rule::DuplicateDistance => "1b",
            Rule::MassNumber => "2",
        }
    }
}

/// Por qué una rama fue antes que otra, o por qué no se pudo decidir. Sale de
/// la misma comparación que usa el motor y sin trabajo de más: son cuatro
/// números que la comparación ya tenía en la mano.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Reason {
    /// La regla que decidió, si decidió alguna.
    pub rule: Option<Rule>,
    /// En qué esfera apareció la diferencia. Cero es la raíz de la rama.
    pub sphere: usize,
    /// Qué se comparó en esa esfera por cada lado: número atómico para la
    /// regla 1a, distancia a la raíz del duplicado —en negativo— para la 1b,
    /// y masa en milésimas para la 2.
    pub found: (i64, i64),
    /// Si la comparación se quedó sin esferas. Entonces el empate es del
    /// motor, no de la molécula.
    pub limit: bool,
}

impl Reason {
    fn tied() -> Reason {
        Reason { rule: None, sphere: 0, found: (0, 0), limit: false }
    }

    /// En palabras, para un diagnóstico o una traza.
    pub fn told(&self) -> String {
        match self.rule {
            Some(Rule::MassNumber) => format!(
                "regla 2, esfera {}: masa {:.3} contra {:.3}",
                self.sphere,
                self.found.0 as f64 / 1000.0,
                self.found.1 as f64 / 1000.0
            ),
            Some(Rule::DuplicateDistance) => format!(
                "regla 1b, esfera {}: duplicado a {} de la raíz contra {}",
                self.sphere, -self.found.0, -self.found.1
            ),
            Some(Rule::AtomicNumber) => format!(
                "regla 1a, esfera {}: número atómico {} contra {}",
                self.sphere, self.found.0, self.found.1
            ),
            None if self.limit => {
                "no se decidió: se agotó el recorrido antes de encontrar diferencia".to_owned()
            }
            None => "iguales hasta donde llegan las reglas 1 y 2: harían falta las reglas 3 a 5".to_owned(),
        }
    }
}

/// Un nodo del árbol jerárquico.
#[derive(Clone, Debug, PartialEq)]
struct Node {
    /// Número atómico. Un duplicado lleva el del átomo que duplica.
    z: u16,
    /// Masa con la que entra en la regla 2, en milésimas de unidad: el
    /// número másico si el documento lo declara, y si no el peso atómico
    /// estándar del elemento. `None` cuando no se sabe —un fantasma, o un
    /// elemento sin peso tabulado—, y entonces la regla 2 no decide.
    mass: Option<i64>,
    /// A qué distancia de la raíz está el átomo que este nodo duplica, para
    /// la regla 1b. `None` si el nodo no es un duplicado.
    duplicates_at: Option<u16>,
    kids: Vec<Node>,
}

impl Node {
    fn phantom() -> Node {
        Node { z: PHANTOM, mass: None, duplicates_at: None, kids: Vec::new() }
    }

    /// Lo que la regla mira de este nodo.
    fn key(&self, rule: Rule) -> i64 {
        match rule {
            Rule::AtomicNumber => i64::from(self.z),
            // Más cerca de la raíz, más prioridad: se compara el negativo
            // para que «mayor» siga queriendo decir «va delante». Un átomo
            // que no es duplicado se toma como el más cercano posible.
            Rule::DuplicateDistance => -i64::from(self.duplicates_at.unwrap_or(0)),
            Rule::MassNumber => self.mass.unwrap_or(0),
        }
    }

    /// Si la regla puede decidir algo sobre este nodo. La 2 no decide cuando
    /// no hay masa con la que comparar.
    fn speaks(&self, rule: Rule) -> bool {
        match rule {
            Rule::MassNumber => self.mass.is_some(),
            _ => true,
        }
    }
}

/// Ordena los sustituyentes de `center`, de mayor a menor prioridad.
///
/// Los hidrógenos del átomo entran como sustituyentes, que es lo que son.
pub fn rank(m: &Molecule, center: usize) -> Order {
    match branches_of(m, center) {
        Ok(mut branches) => {
            sort(&mut branches);
            // Un empate entre dos ramas distintas es una respuesta legítima
            // —dos metilos de un isopropilo empatan—, pero no deja decir R o
            // S. Quien pregunte lo sabrá por `tie`.
            Order::Ranked(branches)
        }
        Err(why) => Order::Undecided(why),
    }
}

/// Lo mismo que [`rank`], y además por qué cada rama fue antes que la
/// siguiente. Para auditar, enseñar y depurar: el motor tiene que poder
/// explicarse.
///
/// Con *n* ramas hay *n-1* razones, la de cada par consecutivo.
pub fn explain(m: &Molecule, center: usize) -> (Order, Vec<Reason>) {
    let order = rank(m, center);
    let Order::Ranked(branches) = &order else { return (order, Vec::new()) };
    let reasons = branches.windows(2).map(|pair| compare_told(&pair[0].tree, &pair[1].tree).1).collect();
    (order, reasons)
}

/// Si en el orden hay dos sustituyentes que no se pueden separar.
pub fn tie(order: &Order) -> bool {
    let Order::Ranked(branches) = order else { return true };
    branches.windows(2).any(|pair| compare(&pair[0].tree, &pair[1].tree) == Ordering::Equal)
}

/// Compara dos sustituyentes del mismo átomo. Mayor es «va delante».
pub fn compare_branches(a: &Branch, b: &Branch) -> Ordering {
    compare(&a.tree, &b.tree)
}

/// Compara dos sustituyentes y dice por qué.
pub fn tell_apart(a: &Branch, b: &Branch) -> (Ordering, Reason) {
    compare_told(&a.tree, &b.tree)
}

fn branches_of(m: &Molecule, center: usize) -> Result<Vec<Branch>, &'static str> {
    let mut branches = Vec::new();
    let mut budget = BUDGET;
    for neighbor in m.neighbors(center) {
        let tree = grow(m, &[center], neighbor.atom, m.bond(neighbor.bond).order, &mut budget);
        let Some(mut tree) = tree else {
            return Err("el árbol jerárquico se hizo demasiado grande");
        };
        // Los hijos de cada nodo quedan ordenados de una vez, de abajo
        // arriba: así cada recorrido posterior es una pasada simple y el
        // orden de exploración es el mismo para todas las reglas, que es lo
        // que pide P-92.1.5.
        settle(&mut tree);
        branches.push(Branch { atom: Some(neighbor.atom), bond: Some(neighbor.bond), tree });
    }
    for _ in 0..m.atom(center).hydrogens.max(0) {
        branches.push(Branch { atom: None, bond: None, tree: hydrogen() });
    }
    if branches.is_empty() {
        return Err("el átomo no tiene sustituyentes");
    }
    Ok(branches)
}

fn hydrogen() -> Node {
    Node { z: 1, mass: weight(1), duplicates_at: None, kids: Vec::new() }
}

fn sort(branches: &mut [Branch]) {
    branches.sort_by(|a, b| compare(&b.tree, &a.tree));
}

/// Ordena los hijos de cada nodo, de mayor a menor, de abajo arriba.
fn settle(node: &mut Node) {
    for kid in &mut node.kids {
        settle(kid);
    }
    node.kids.sort_by(|a, b| compare(b, a));
}

/// Despliega el árbol de un sustituyente. `path` son los átomos por los que
/// ya se pasó, empezando por el centro: la posición de un átomo en `path` es
/// su distancia a la raíz, que es lo que mira la regla 1b.
fn grow(m: &Molecule, path: &[usize], atom: usize, order: i32, budget: &mut usize) -> Option<Node> {
    if *budget == 0 {
        return None;
    }
    *budget -= 1;
    let data = m.atom(atom);
    let depth = path.len();
    let mut node = Node {
        z: u16::from(data.z),
        mass: mass_of(data.z, data.isotope),
        duplicates_at: None,
        kids: Vec::new(),
    };
    // El enlace por el que se llega duplica el átomo del que se viene: un
    // enlace doble, una vez; uno triple, dos. Ese duplicado corresponde al
    // átomo anterior, que está a `depth - 1` de la raíz.
    let from = path.last().copied();
    if let Some(previous) = from {
        for _ in 1..order.max(1) {
            node.kids.push(duplicate(m, previous, (depth - 1) as u16));
        }
    }
    let mut walked = path.to_vec();
    walked.push(atom);
    for neighbor in m.neighbors(atom) {
        if Some(neighbor.atom) == from {
            continue;
        }
        let bond = m.bond(neighbor.bond).order.max(1);
        if let Some(seen) = walked.iter().position(|a| *a == neighbor.atom) {
            // Cierre de anillo: un duplicado del átomo al que se vuelve, sin
            // nada colgando. Es lo que corta el árbol y lo hace finito, y su
            // distancia a la raíz es la de aquel átomo.
            for _ in 0..bond {
                node.kids.push(duplicate(m, neighbor.atom, seen as u16));
            }
            continue;
        }
        // El enlace múltiple duplica también hacia delante: el duplicado
        // corresponde al vecino, que está una esfera más allá.
        for _ in 1..bond {
            node.kids.push(duplicate(m, neighbor.atom, (depth + 1) as u16));
        }
        node.kids.push(grow(m, &walked, neighbor.atom, bond, budget)?);
    }
    for _ in 0..data.hydrogens.max(0) {
        if *budget == 0 {
            return None;
        }
        *budget -= 1;
        node.kids.push(hydrogen());
    }
    Some(node)
}

fn duplicate(m: &Molecule, atom: usize, at: u16) -> Node {
    let data = m.atom(atom);
    Node {
        z: u16::from(data.z),
        mass: mass_of(data.z, data.isotope),
        duplicates_at: Some(at),
        kids: Vec::new(),
    }
}

/// La masa con la que un átomo entra en la regla 2, en milésimas: su número
/// másico si está declarado, y si no el peso atómico estándar del elemento.
fn mass_of(z: u8, isotope: Option<i32>) -> Option<i64> {
    match isotope {
        Some(number) => Some(i64::from(number) * 1000),
        None => weight(z),
    }
}

/// Compara dos árboles. Mayor es «va delante».
fn compare(a: &Node, b: &Node) -> Ordering {
    compare_told(a, b).0
}

/// Compara dos árboles y dice qué regla decidió, en qué esfera y con qué.
///
/// Cada regla se agota sobre el árbol entero antes de pasar a la siguiente,
/// que es lo que pide P-92.1.3.
fn compare_told(a: &Node, b: &Node) -> (Ordering, Reason) {
    let mut limit = false;
    for rule in Rule::ALL {
        let (verdict, reason) = walk(a, b, rule);
        if verdict != Ordering::Equal {
            return (verdict, reason);
        }
        limit |= reason.limit;
    }
    (Ordering::Equal, Reason { limit, ..Reason::tied() })
}

/// Recorre los dos árboles esfera a esfera mirando **una sola** regla.
fn walk(a: &Node, b: &Node, rule: Rule) -> (Ordering, Reason) {
    if let Some(found) = decide(&[a], &[b], rule, 0) {
        return found;
    }
    let (mut here, mut there) = (vec![a], vec![b]);
    for sphere in 1..=SPHERES {
        let (next_here, next_there) = (children(&here), children(&there));
        if next_here.is_empty() && next_there.is_empty() {
            return (Ordering::Equal, Reason::tied());
        }
        if let Some(found) = decide(&next_here, &next_there, rule, sphere) {
            return found;
        }
        here = next_here;
        there = next_there;
    }
    // Se acabaron las esferas y seguía habiendo árbol: el empate es del
    // motor, no de la molécula, y hay que decirlo.
    (Ordering::Equal, Reason { rule: None, sphere: SPHERES, found: (0, 0), limit: true })
}

/// Compara dos esferas por una regla. `None` si esa esfera no decide.
fn decide(a: &[&Node], b: &[&Node], rule: Rule, sphere: usize) -> Option<(Ordering, Reason)> {
    let phantom = Node::phantom();
    let most = a.len().max(b.len());
    for i in 0..most {
        let one = a.get(i).copied().unwrap_or(&phantom);
        let two = b.get(i).copied().unwrap_or(&phantom);
        if !one.speaks(rule) || !two.speaks(rule) {
            continue;
        }
        let (x, y) = (one.key(rule), two.key(rule));
        let close = (SAME_MASS * 1000.0) as i64;
        let verdict = match rule {
            // La regla 2 no separa un elemento de su isótopo dominante.
            Rule::MassNumber if (x - y).abs() < close => Ordering::Equal,
            _ => x.cmp(&y),
        };
        if verdict != Ordering::Equal {
            return Some((verdict, Reason { rule: Some(rule), sphere, found: (x, y), limit: false }));
        }
    }
    None
}

/// Los hijos de una esfera, en el orden que ya tienen: por padre, y dentro de
/// cada padre de mayor a menor.
fn children<'a>(sphere: &[&'a Node]) -> Vec<&'a Node> {
    sphere.iter().flat_map(|node| node.kids.iter()).collect()
}

/// Peso atómico estándar, en milésimas de unidad. `None` para los elementos
/// sin peso tabulado —los que no tienen ningún isótopo estable— y para lo que
/// no es un elemento: ahí la regla 2 se abstiene en vez de inventar.
///
/// Valores abreviados de la tabla de pesos atómicos estándar de la IUPAC.
fn weight(z: u8) -> Option<i64> {
    // Índice = número atómico - 1. Cero significa «sin peso tabulado».
    #[rustfmt::skip]
    const WEIGHTS: [i64; 92] = [
        1_008, 4_003, 6_940, 9_012, 10_810, 12_011, 14_007, 15_999, 18_998, 20_180,
        22_990, 24_305, 26_982, 28_085, 30_974, 32_060, 35_450, 39_950, 39_098, 40_078,
        44_956, 47_867, 50_942, 51_996, 54_938, 55_845, 58_933, 58_693, 63_546, 65_380,
        69_723, 72_630, 74_922, 78_971, 79_904, 83_798, 85_468, 87_620, 88_906, 91_224,
        92_906, 95_950, 0, 101_070, 102_906, 106_420, 107_868, 112_414, 114_818, 118_710,
        121_760, 127_600, 126_904, 131_293, 132_905, 137_327, 138_905, 140_116, 140_908, 144_242,
        0, 150_360, 151_964, 157_250, 158_925, 162_500, 164_930, 167_259, 168_934, 173_045,
        174_967, 178_486, 180_948, 183_840, 186_207, 190_230, 192_217, 195_084, 196_967, 200_592,
        204_380, 207_200, 208_980, 0, 0, 0, 0, 0, 0, 232_038,
        231_036, 238_029,
    ];
    let index = usize::from(z).checked_sub(1)?;
    match WEIGHTS.get(index) {
        Some(0) | None => None,
        Some(weight) => Some(*weight),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::examples;
    use crate::graph::{Bond, Policy};

    /// Los sustituyentes de un átomo, por su símbolo, de mayor a menor.
    fn order_of(m: &Molecule, center: usize) -> Vec<String> {
        match rank(m, center) {
            Order::Ranked(branches) => branches
                .iter()
                .map(|branch| match branch.atom {
                    None => "H".to_owned(),
                    Some(atom) => m.atom(atom).element.clone(),
                })
                .collect(),
            Order::Undecided(why) => panic!("{why}"),
        }
    }

    /// Los átomos vecinos, de mayor a menor prioridad.
    fn ranked(m: &Molecule, center: usize) -> Vec<Option<usize>> {
        match rank(m, center) {
            Order::Ranked(branches) => branches.iter().map(|b| b.atom).collect(),
            Order::Undecided(why) => panic!("{why}"),
        }
    }

    /// La misma molécula con un isótopo declarado en un átomo.
    fn labelled(m: &Molecule, atom: usize, number: i32) -> Molecule {
        let mut atoms = m.atoms().to_vec();
        atoms[atom].isotope = Some(number);
        let bonds: Vec<Bond> = m.bonds().to_vec();
        Molecule::new(atoms, bonds, Policy::Covalent)
    }

    #[test]
    fn the_heavier_atom_goes_first() {
        // CHFClBr: Br > Cl > F > H, que es el ejemplo de todos los libros.
        let m = examples::drawn(
            &[("C", 1, 0), ("Br", 0, 0), ("Cl", 0, 0), ("F", 0, 0)],
            &[(1, 2, 1), (1, 3, 1), (1, 4, 1)],
        );
        assert_eq!(order_of(&m, 0), ["Br", "Cl", "F", "H"]);
    }

    #[test]
    fn a_double_bond_counts_twice() {
        // Gliceraldehído, OCC(O)C=O numerado a mano: en el carbono central
        // manda el OH, luego el CHO —que lleva (O, O, H) por el duplicado—,
        // luego el CH2OH —que lleva (O, H, H)— y el hidrógeno el último.
        let m = examples::drawn(
            &[
                ("C", 1, 0), // 0, el centro
                ("O", 1, 0), // 1, el OH
                ("C", 1, 0), // 2, el CHO
                ("O", 0, 0), // 3, el oxígeno del CHO
                ("C", 2, 0), // 4, el CH2
                ("O", 1, 0), // 5, su OH
            ],
            &[(1, 2, 1), (1, 3, 1), (3, 4, 2), (1, 5, 1), (5, 6, 1)],
        );
        assert_eq!(ranked(&m, 0), [Some(1), Some(2), Some(4), None], "OH > CHO > CH2OH > H");
        assert!(!tie(&rank(&m, 0)), "los cuatro se separan: es un estereocentro");
    }

    #[test]
    fn two_equal_branches_are_a_tie_and_it_is_said() {
        // Isopropanol: los dos metilos no se separan, y eso es la respuesta
        // correcta. No es un estereocentro.
        let m = examples::drawn(
            &[("C", 1, 0), ("O", 1, 0), ("C", 3, 0), ("C", 3, 0)],
            &[(1, 2, 1), (1, 3, 1), (1, 4, 1)],
        );
        assert!(tie(&rank(&m, 0)), "los dos metilos empatan");
    }

    #[test]
    fn the_difference_can_be_three_spheres_away() {
        let m = examples::drawn(
            &[
                ("C", 1, 0),  // 0, el centro
                ("O", 1, 0),  // 1
                ("C", 2, 0),  // 2  ─ rama del cloro
                ("C", 2, 0),  // 3
                ("C", 2, 0),  // 4
                ("Cl", 0, 0), // 5
                ("C", 2, 0),  // 6  ─ rama del flúor
                ("C", 2, 0),  // 7
                ("C", 2, 0),  // 8
                ("F", 0, 0),  // 9
            ],
            &[
                (1, 2, 1),
                (1, 3, 1),
                (3, 4, 1),
                (4, 5, 1),
                (5, 6, 1),
                (1, 7, 1),
                (7, 8, 1),
                (8, 9, 1),
                (9, 10, 1),
            ],
        );
        assert_eq!(ranked(&m, 0), [Some(1), Some(2), Some(6), None], "el cloro gana aunque esté lejos");
    }

    #[test]
    fn a_ring_closes_instead_of_growing_for_ever() {
        let m = examples::ring(6);
        let order = rank(&m, 0);
        assert!(matches!(order, Order::Ranked(_)), "el anillo no cuelga el árbol");
        assert!(tie(&order), "en el ciclohexano todo empata, que es la verdad");
    }

    #[test]
    fn the_heavier_isotope_goes_first_when_it_is_declared() {
        let plain = examples::drawn(
            &[("C", 1, 0), ("O", 1, 0), ("C", 3, 0), ("C", 3, 0)],
            &[(1, 2, 1), (1, 3, 1), (1, 4, 1)],
        );
        assert!(tie(&rank(&plain, 0)), "sin isótopos, los dos metilos empatan");
        let m = labelled(&plain, 2, 13);
        assert_eq!(ranked(&m, 0), [Some(1), Some(2), Some(3), None], "13C va delante de 12C");
    }

    /// P-92.3: `81Br > Br > 79Br`. El bromo sin declarar no va el primero ni
    /// el último: va donde lo pone su masa, entre los dos isótopos.
    #[test]
    fn an_undeclared_element_sits_between_its_isotopes() {
        let plain = examples::drawn(
            &[("C", 1, 0), ("Br", 0, 0), ("Br", 0, 0), ("Br", 0, 0)],
            &[(1, 2, 1), (1, 3, 1), (1, 4, 1)],
        );
        let heavy = labelled(&plain, 1, 81);
        let m = labelled(&heavy, 3, 79);
        assert_eq!(
            ranked(&m, 0),
            [Some(1), Some(2), Some(3), None],
            "81Br > Br > 79Br, y no «cualquier isótopo declarado primero»"
        );
    }

    /// El caso que lo rompía antes: un isótopo ligero declarado tiene que ir
    /// **detrás** del mismo elemento sin declarar.
    #[test]
    fn a_light_isotope_goes_behind_the_plain_element() {
        let plain = examples::drawn(
            &[("C", 1, 0), ("Br", 0, 0), ("Br", 0, 0), ("Cl", 0, 0)],
            &[(1, 2, 1), (1, 3, 1), (1, 4, 1)],
        );
        let m = labelled(&plain, 1, 79);
        assert_eq!(ranked(&m, 0), [Some(2), Some(1), Some(3), None], "Br > 79Br > Cl");
    }

    /// «1H (or H)»: la norma los escribe juntos, y aquí empatan.
    #[test]
    fn the_dominant_isotope_does_not_beat_its_own_element() {
        let plain = examples::drawn(
            &[("C", 1, 0), ("O", 1, 0), ("C", 3, 0), ("C", 3, 0)],
            &[(1, 2, 1), (1, 3, 1), (1, 4, 1)],
        );
        let m = labelled(&plain, 2, 12);
        assert!(tie(&rank(&m, 0)), "12C y C son la misma masa a efectos de la regla 2");
    }

    /// Lo que arregla el pendiente A: una diferencia isotópica de la primera
    /// esfera **no** puede decidir mientras quede una diferencia
    /// constitucional más lejos. P-92.1.3 y P-92.1.5(d).
    #[test]
    fn rule_one_is_exhausted_before_rule_two_is_looked_at() {
        // Dos ramas de carbono: la primera lleva 13C en la raíz y un metilo
        // detrás; la segunda, carbono normal y un cloro detrás. Por la regla
        // 1 gana la segunda en la primera esfera de hijos: cloro contra
        // carbono. La diferencia isotópica de la raíz no pinta nada.
        let plain = examples::drawn(
            &[
                ("C", 1, 0),  // 0, el centro
                ("O", 1, 0),  // 1, para que no haya más empates
                ("C", 2, 0),  // 2, raíz de la rama marcada
                ("C", 3, 0),  // 3, su metilo
                ("C", 2, 0),  // 4, raíz de la rama del cloro
                ("Cl", 0, 0), // 5
            ],
            &[(1, 2, 1), (1, 3, 1), (3, 4, 1), (1, 5, 1), (5, 6, 1)],
        );
        let m = labelled(&plain, 2, 13);
        assert_eq!(
            ranked(&m, 0),
            [Some(1), Some(4), Some(2), None],
            "la rama del cloro gana a la rama marcada con 13C"
        );
        let (_, reasons) = explain(&m, 0);
        assert_eq!(reasons[1].rule, Some(Rule::AtomicNumber), "decide la regla 1a, no la 2");
        assert_eq!(reasons[1].sphere, 1, "en la primera esfera de hijos: Cl contra C");
        assert_eq!(reasons[1].found, (17, 6), "cloro contra carbono");
    }

    /// La distancia del duplicado se guarda, y es la del átomo duplicado.
    #[test]
    fn a_ring_closure_remembers_how_far_it_closed() {
        let m = examples::ring(6);
        let Ok(branches) = branches_of(&m, 0) else { panic!("se puede desplegar") };
        let mut node = &branches[0].tree;
        let mut closures = Vec::new();
        for _ in 0..8 {
            for kid in &node.kids {
                if let Some(at) = kid.duplicates_at {
                    closures.push(at);
                }
            }
            match node.kids.iter().find(|k| k.z == 6 && k.duplicates_at.is_none()) {
                Some(next) => node = next,
                None => break,
            }
        }
        assert_eq!(closures, [0], "el único cierre duplica el átomo del centro, a distancia 0");
    }

    /// Un enlace doble deja su duplicado a la distancia del átomo duplicado,
    /// no a la suya.
    #[test]
    fn a_double_bond_duplicate_knows_which_atom_it_copies() {
        // Acetaldehído visto desde el metilo: C1 lleva un O de verdad, un O
        // duplicado —que copia al oxígeno, en la esfera 2— y un H.
        let m = examples::drawn(&[("C", 3, 0), ("C", 1, 0), ("O", 0, 0)], &[(1, 2, 1), (2, 3, 2)]);
        let Ok(branches) = branches_of(&m, 0) else { panic!("se puede desplegar") };
        let carbonyl = &branches[0].tree;
        let copies: Vec<Option<u16>> = carbonyl.kids.iter().map(|k| k.duplicates_at).collect();
        assert!(copies.contains(&Some(2)), "el duplicado copia al oxígeno, a distancia 2: {copies:?}");
    }

    /// El motor tiene que poder decir por qué, y cuándo no puede decir nada.
    #[test]
    fn the_engine_explains_itself() {
        let m = examples::drawn(
            &[("C", 1, 0), ("Br", 0, 0), ("Cl", 0, 0), ("F", 0, 0)],
            &[(1, 2, 1), (1, 3, 1), (1, 4, 1)],
        );
        let (_, reasons) = explain(&m, 0);
        assert_eq!(reasons.len(), 3, "cuatro ramas, tres comparaciones");
        assert!(reasons.iter().all(|r| r.rule == Some(Rule::AtomicNumber)));
        assert_eq!(reasons[0].found, (35, 17), "bromo contra cloro");
        assert!(reasons[0].told().contains("regla 1a"), "{}", reasons[0].told());

        // Y en un empate de verdad, lo dice sin inventarse una regla.
        let flat = examples::drawn(
            &[("C", 1, 0), ("O", 1, 0), ("C", 3, 0), ("C", 3, 0)],
            &[(1, 2, 1), (1, 3, 1), (1, 4, 1)],
        );
        let (_, reasons) = explain(&flat, 0);
        let tied = reasons.iter().find(|r| r.rule.is_none()).expect("hay un empate");
        assert!(!tied.limit, "no es un límite del motor: es que son iguales");
        assert!(tied.told().contains("reglas 3 a 5"), "{}", tied.told());
    }
}
