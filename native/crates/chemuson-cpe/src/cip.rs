//! Prioridades de Cahn, Ingold y Prelog: quién va delante de quién.
//!
//! Lo que hace falta para decir R o S, o E o Z, es ordenar los
//! sustituyentes de un átomo. Aquí se ordenan, y **sólo** se ordenan: este
//! módulo no mira ninguna geometría y por tanto no asigna ningún
//! descriptor. Quien tenga el dibujo delante junta este orden con la
//! disposición en el espacio y ya tiene el descriptor.
//!
//! # Cómo se compara
//!
//! Cada sustituyente se despliega en su **árbol jerárquico**, el de CIP:
//!
//! - Un enlace múltiple duplica el átomo del otro extremo: un `C=O` cuelga
//!   del carbono un oxígeno de verdad y un oxígeno duplicado, y ese
//!   duplicado no tiene nada colgando.
//! - Un anillo se corta cuando se vuelve a un átomo por el que ya se pasó:
//!   en el corte queda un duplicado de ese átomo, sin nada colgando. Así el
//!   árbol de una molécula cíclica es finito.
//! - Los hidrógenos cuentan, explícitos o implícitos.
//!
//! Dos árboles se comparan **por esferas**: primero los números atómicos de
//! la esfera uno, luego los de la dos, y así. Dentro de cada esfera los
//! nodos van en el orden que marcan sus padres, y los hijos de un nodo, de
//! mayor a menor según esta misma comparación. Donde a un árbol le falta
//! nodo, cuenta como número atómico cero —el fantasma—, que es lo último.
//!
//! # Qué reglas están y cuáles no
//!
//! | Regla | Qué dice | Aquí |
//! | --- | --- | --- |
//! | 1a | Número atómico mayor, primero | **sí** |
//! | 1b | Duplicado antes que fantasma; anillo cortado | **sí** |
//! | 2 | Masa atómica mayor, primero | **sí**, si el documento declara el isótopo |
//! | 3 | *Z* antes que *E* | no |
//! | 4 | Como-contra, *R* antes que *S* | no |
//! | 5 | *R* antes que *S* | no |
//!
//! Las tres últimas sólo hacen falta cuando dos ramas son iguales hasta en
//! la constitución y se diferencian nada más que por su estereoquímica. Eso
//! no se inventa: cuando pasa, la respuesta es [`Order::Undecided`] con su
//! motivo, y quien pregunte sabe que ahí no hay respuesta en vez de recibir
//! una al azar.

use std::cmp::Ordering;

use crate::graph::Molecule;

/// Cuántos nodos se despliegan como mucho por rama. Un árbol jerárquico
/// crece deprisa, y una molécula grande puede dar millones de nodos; pasado
/// este tope se dice que no se pudo, en vez de quedarse pensando.
const BUDGET: usize = 20_000;

/// Cuántas esferas se exploran como mucho.
const SPHERES: usize = 20;

/// El número atómico de un nodo fantasma: el que rellena donde a un árbol
/// le falta rama.
const PHANTOM: u16 = 0;

/// Un sustituyente visto desde el centro.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Branch {
    /// El átomo vecino, o `None` si es un hidrógeno implícito.
    pub atom: Option<usize>,
    /// Por qué enlace se sale del centro, si hay enlace.
    pub bond: Option<usize>,
    tree: Node,
}

/// Lo que sale de comparar los sustituyentes de un átomo.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Order {
    /// Los sustituyentes, de mayor a menor prioridad.
    Ranked(Vec<Branch>),
    /// No se pudo ordenar, y por qué.
    Undecided(&'static str),
}

/// Un nodo del árbol jerárquico.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Node {
    /// Número atómico. Un duplicado lleva el del átomo que duplica.
    z: u16,
    /// Número másico declarado, para la regla 2. Sin declarar, no decide.
    mass: Option<i32>,
    /// Un duplicado —de enlace múltiple o de cierre de anillo— no tiene
    /// nada colgando y, a igualdad de número atómico, va detrás del átomo
    /// de verdad.
    duplicate: bool,
    kids: Vec<Node>,
}

impl Node {
    fn phantom() -> Node {
        Node { z: PHANTOM, mass: None, duplicate: true, kids: Vec::new() }
    }
}

/// Ordena los sustituyentes de `center`, de mayor a menor prioridad.
///
/// Los hidrógenos del átomo entran como sustituyentes, que es lo que son.
pub fn rank(m: &Molecule, center: usize) -> Order {
    let mut branches = Vec::new();
    let mut budget = BUDGET;
    for neighbor in m.neighbors(center) {
        let tree = grow(m, &[center], neighbor.atom, m.bond(neighbor.bond).order, &mut budget);
        let Some(tree) = tree else {
            return Order::Undecided("el árbol jerárquico se hizo demasiado grande");
        };
        branches.push(Branch { atom: Some(neighbor.atom), bond: Some(neighbor.bond), tree });
    }
    let hydrogens = m.atom(center).hydrogens.max(0);
    for _ in 0..hydrogens {
        let tree = Node { z: 1, mass: None, duplicate: false, kids: Vec::new() };
        branches.push(Branch { atom: None, bond: None, tree });
    }
    if branches.is_empty() {
        return Order::Undecided("el átomo no tiene sustituyentes");
    }
    sort(&mut branches);
    // Un empate entre dos ramas distintas es una respuesta legítima —dos
    // metilos de un isopropilo empatan—, pero no deja decir R o S. Quien
    // pregunte lo sabrá por `tie`.
    Order::Ranked(branches)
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

fn sort(branches: &mut [Branch]) {
    branches.sort_by(|a, b| compare(&b.tree, &a.tree));
}

/// Despliega el árbol de un sustituyente. `path` son los átomos por los que
/// ya se pasó: volver a uno de ellos cierra el anillo con un duplicado.
fn grow(m: &Molecule, path: &[usize], atom: usize, order: i32, budget: &mut usize) -> Option<Node> {
    if *budget == 0 {
        return None;
    }
    *budget -= 1;
    let data = m.atom(atom);
    let mut node = Node { z: u16::from(data.z), mass: data.isotope, duplicate: false, kids: Vec::new() };
    // El enlace por el que se llega duplica el átomo del que se viene: un
    // enlace doble, una vez; uno triple, dos.
    let from = path.last().copied();
    if let Some(previous) = from {
        for _ in 1..order.max(1) {
            let back = m.atom(previous);
            node.kids.push(Node {
                z: u16::from(back.z),
                mass: back.isotope,
                duplicate: true,
                kids: Vec::new(),
            });
        }
    }
    let mut walked = path.to_vec();
    walked.push(atom);
    for neighbor in m.neighbors(atom) {
        if Some(neighbor.atom) == from {
            continue;
        }
        let bond = m.bond(neighbor.bond).order.max(1);
        if walked.contains(&neighbor.atom) {
            // Cierre de anillo: un duplicado del átomo al que se vuelve, sin
            // nada colgando. Es lo que corta el árbol y lo hace finito.
            let closed = m.atom(neighbor.atom);
            for _ in 0..bond {
                node.kids.push(Node {
                    z: u16::from(closed.z),
                    mass: closed.isotope,
                    duplicate: true,
                    kids: Vec::new(),
                });
            }
            continue;
        }
        // El enlace múltiple duplica también hacia delante.
        for _ in 1..bond {
            let ahead = m.atom(neighbor.atom);
            node.kids.push(Node {
                z: u16::from(ahead.z),
                mass: ahead.isotope,
                duplicate: true,
                kids: Vec::new(),
            });
        }
        node.kids.push(grow(m, &walked, neighbor.atom, bond, budget)?);
    }
    for _ in 0..data.hydrogens.max(0) {
        if *budget == 0 {
            return None;
        }
        *budget -= 1;
        node.kids.push(Node { z: 1, mass: None, duplicate: false, kids: Vec::new() });
    }
    Some(node)
}

/// Compara dos árboles. Mayor es «va delante».
fn compare(a: &Node, b: &Node) -> Ordering {
    // Regla 1a en la raíz.
    match a.z.cmp(&b.z) {
        Ordering::Equal => {}
        other => return other,
    }
    // Esfera a esfera. En cada una, los nodos en el orden que marcan sus
    // padres; los hijos de cada nodo, ya ordenados entre sí.
    let (mut here, mut there) = (vec![a], vec![b]);
    for _ in 0..SPHERES {
        let (next_here, next_there) = (children(&here), children(&there));
        if next_here.is_empty() && next_there.is_empty() {
            break;
        }
        match sphere(&next_here, &next_there) {
            Ordering::Equal => {}
            other => return other,
        }
        here = next_here;
        there = next_there;
    }
    // Hasta aquí son iguales en constitución. Lo que quedaría por mirar son
    // las reglas 3 a 5, que necesitan estereoquímica ya asignada.
    Ordering::Equal
}

/// Los hijos de una esfera, en orden: por padre, y dentro de cada padre de
/// mayor a menor.
fn children<'a>(sphere: &[&'a Node]) -> Vec<&'a Node> {
    let mut out = Vec::new();
    for node in sphere {
        let mut kids: Vec<&Node> = node.kids.iter().collect();
        kids.sort_by(|a, b| compare(b, a));
        out.extend(kids);
    }
    out
}

/// Compara dos esferas: número atómico uno a uno, y donde falta nodo, el
/// fantasma. Si los números atómicos empatan, decide la masa —regla 2—, y
/// si tampoco, el átomo de verdad va delante del duplicado.
fn sphere(a: &[&Node], b: &[&Node]) -> Ordering {
    let phantom = Node::phantom();
    let most = a.len().max(b.len());
    for i in 0..most {
        let one = a.get(i).copied().unwrap_or(&phantom);
        let two = b.get(i).copied().unwrap_or(&phantom);
        match one.z.cmp(&two.z) {
            Ordering::Equal => {}
            other => return other,
        }
    }
    for i in 0..most {
        let one = a.get(i).copied().unwrap_or(&phantom);
        let two = b.get(i).copied().unwrap_or(&phantom);
        // Regla 2: a igual elemento, el isótopo más pesado va delante.
        //
        // PENDIENTE (ver `docs/cpe/PROGRESS.md`, pendientes A, B y C de la
        // siguiente campaña): esto pone cualquier isótopo declarado por
        // delante del elemento sin especificar, y el Blue Book P-92.3 dice
        // que el elemento sin especificar se ordena por su masa atómica
        // media: `81Br > Br > 79Br`. Además, aquí la regla 2 se aplica en
        // cuanto empata la 1 **en esta esfera**, y la regla 1 tendría que
        // agotarse en todas las esferas antes de pasar a la 2. No se toca
        // en esta tanda: se cambia con su batería de pruebas delante.
        match (one.mass, two.mass) {
            (Some(x), Some(y)) if x != y => return x.cmp(&y),
            (Some(_), None) => return Ordering::Greater,
            (None, Some(_)) => return Ordering::Less,
            _ => {}
        }
    }
    for i in 0..most {
        let one = a.get(i).copied().unwrap_or(&phantom);
        let two = b.get(i).copied().unwrap_or(&phantom);
        match (one.duplicate, two.duplicate) {
            (false, true) => return Ordering::Greater,
            (true, false) => return Ordering::Less,
            _ => {}
        }
    }
    Ordering::Equal
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::examples;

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
        let Order::Ranked(branches) = rank(&m, 0) else { panic!("se puede ordenar") };
        let atoms: Vec<Option<usize>> = branches.iter().map(|b| b.atom).collect();
        assert_eq!(atoms, [Some(1), Some(2), Some(4), None], "OH > CHO > CH2OH > H");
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
        let order = rank(&m, 0);
        assert!(tie(&order), "los dos metilos empatan");
    }

    #[test]
    fn the_difference_can_be_three_spheres_away() {
        // CH2CH2CH2Cl frente a CH2CH2CH2F sobre el mismo carbono: la primera
        // esfera es igual, la segunda también, la tercera también, y sólo en
        // la cuarta aparece el cloro contra el flúor.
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
        let Order::Ranked(branches) = rank(&m, 0) else { panic!("se puede ordenar") };
        let atoms: Vec<Option<usize>> = branches.iter().map(|b| b.atom).collect();
        assert_eq!(atoms, [Some(1), Some(2), Some(6), None], "el cloro gana aunque esté lejos");
    }

    #[test]
    fn a_ring_closes_instead_of_growing_for_ever() {
        // El árbol de un átomo de un anillo es finito: el cierre se duplica
        // y se corta. Si no, esto no terminaría.
        let m = examples::ring(6);
        let order = rank(&m, 0);
        assert!(matches!(order, Order::Ranked(_)), "el anillo no cuelga el árbol");
        assert!(tie(&order), "en el ciclohexano todo empata, que es la verdad");
    }

    #[test]
    fn the_heavier_isotope_goes_first_when_it_is_declared() {
        use crate::graph::{Atom, Bond, Policy};
        let plain = examples::drawn(
            &[("C", 1, 0), ("O", 1, 0), ("C", 3, 0), ("C", 3, 0)],
            &[(1, 2, 1), (1, 3, 1), (1, 4, 1)],
        );
        assert!(tie(&rank(&plain, 0)), "sin isótopos, los dos metilos empatan");
        let mut atoms = plain.atoms().to_vec();
        atoms[2].isotope = Some(13);
        let bonds: Vec<Bond> = plain.bonds().to_vec();
        let m = Molecule::new(atoms, bonds, Policy::Covalent);
        let _ = Atom::new(0, "C");
        let Order::Ranked(branches) = rank(&m, 0) else { panic!("se puede ordenar") };
        let atoms: Vec<Option<usize>> = branches.iter().map(|b| b.atom).collect();
        assert_eq!(atoms, [Some(1), Some(2), Some(3), None], "el carbono 13 va delante del 12");
    }
}
