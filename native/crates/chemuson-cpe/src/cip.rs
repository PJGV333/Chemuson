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
//! - En un **anillo aromático** (P-92.1.4.4) no hay un doble enlace en un sitio y no en
//!   otro: el duplicado de cada átomo lleva la **media** de los números atómicos de
//!   los vecinos con los que podría formarlo. Así la forma de Kekulé dibujada no
//!   decide nada. En un ciclopentadienuro o un tropilio aislados la media incluye el
//!   cero del átomo que lleva la carga; en un sistema cargado fusionado el motor se
//!   abstiene.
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
//! | 3 (P-92.4) | *Z* antes que *E* | en [`judge`] |
//! | 4a, 4b, 4c (P-92.5) | Quiral, pseudoasimétrica, nada; semejantes; *r* antes que *s* | en [`judge`] |
//! | 5 (P-92.6) | *R* antes que *S* | en [`judge`] |
//!
//! Las tres últimas sólo hacen falta cuando dos ramas son iguales hasta en la constitución
//! y en los isótopos. Necesitan la geometría de las demás unidades, así que [`rank`], que no
//! la recibe, contesta con un empate que [`tie`] denuncia; [`judge`] la recibe y sigue. Cómo,
//! está en [`auxiliary`].
//!
//! # Lo que no se puede ver
//!
//! El árbol se despliega por esferas enteras y hasta un presupuesto de nodos.
//! Si dos ramas siguen iguales donde se acabó, **no** se pasa a la regla siguiente:
//! una diferencia de número atómico más allá mandaría sobre cualquier isótopo de la
//! primera esfera. La respuesta es [`Order::Undecided`]. Lo mismo pasa al
//! llegar a un resto (`R`), que no tiene número atómico, o a una marca aromática sin
//! interpretar. No hay recursión: la profundidad de la molécula no gasta pila.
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
use std::sync::Arc;

use crate::graph::Molecule;
use crate::stereo::{Layout, Ligand};

pub mod auxiliary;

/// Cuántos nodos se despliegan como mucho por centro. Un árbol jerárquico crece
/// deprisa, y una molécula grande puede dar millones de nodos; pasado este tope
/// se dice que no se pudo, en vez de quedarse pensando.
const BUDGET: usize = 20_000;

/// Los números atómicos se guardan multiplicados por esto, para que las medias de
/// P-92.1.4.4 sean enteros exactos: 420 es divisible por 2, 3, 5 y 7.
const SCALE: i64 = 420;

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
    tree: Arc<Tree>,
    root: u32,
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
    /// P-92.4: *Z*, *E* y lo demás.
    DoubleBonds,
    /// P-92.5.1: quiral, pseudoasimétrica, no estereogénica.
    Classes,
    /// P-92.5.2: el par semejante, delante del desemejante.
    Pairs,
    /// P-92.5.3: *r* antes que *s*.
    Pseudoasymmetric,
    /// P-92.6: *R* antes que *S*.
    Enantiomorphs,
    /// P-93.5.3.2: iguales por todas las reglas, y uno más cerca del ligando elegido.
    Reference,
}

impl Rule {
    /// Las que no miran la configuración, en el orden en que hay que agotarlas.
    pub const CONSTITUTION: [Rule; 3] = [Rule::AtomicNumber, Rule::DuplicateDistance, Rule::MassNumber];

    /// Cómo se llama en la norma.
    pub fn name(self) -> &'static str {
        match self {
            Rule::AtomicNumber => "1a",
            Rule::DuplicateDistance => "1b",
            Rule::MassNumber => "2",
            Rule::DoubleBonds => "3",
            Rule::Classes => "4a",
            Rule::Pairs => "4b",
            Rule::Pseudoasymmetric => "4c",
            Rule::Enantiomorphs => "5",
            Rule::Reference => "P-93.5.3.2",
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
    /// regla 1a —en milésimas y negativo si es una media de P-92.1.4.4—, distancia a la raíz del duplicado —en negativo— para la 1b,
    /// y masa en milésimas para la 2. En las demás, lo que vale cada marca: más es delante;
    /// en la 4b, negativo si lo que decidió fue cuántas referencias tiene cada rama.
    pub found: (i64, i64),
    /// Los átomos en los que apareció la diferencia. `None` es un hidrógeno implícito, un
    /// fantasma o la media de un anillo aromático.
    pub atoms: (Option<u32>, Option<u32>),
    /// Si esos nodos eran duplicados, de un enlace múltiple o de un cierre de anillo.
    pub copies: (bool, bool),
    /// Si la comparación se quedó sin árbol. Entonces el empate es del
    /// motor, no de la molécula.
    pub limit: bool,
    /// Si se llegó a algo sin prioridad definida: un resto, o una marca aromática
    /// sin interpretar.
    pub unknown: bool,
    /// Verdadero si falta la configuración de otra unidad, o la norma admite dos lecturas.
    pub pending: bool,
}

impl Reason {
    fn tied() -> Reason {
        Reason {
            rule: None,
            sphere: 0,
            found: (0, 0),
            atoms: (None, None),
            copies: (false, false),
            limit: false,
            unknown: false,
            pending: false,
        }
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
                self.sphere,
                atomic(self.found.0),
                atomic(self.found.1)
            ),
            Some(Rule::DoubleBonds) => {
                let name = |v: i64| ["sin Z ni E", "E", "Z"][v.clamp(0, 2) as usize];
                format!(
                    "regla 3, esfera {}: {} contra {}",
                    self.sphere,
                    name(self.found.0),
                    name(self.found.1)
                )
            }
            Some(Rule::Classes) => {
                let name =
                    |v: i64| ["no estereogénica", "pseudoasimétrica o Z/E", "quiral"][v.clamp(0, 2) as usize];
                format!(
                    "regla 4a, esfera {}: {} contra {}",
                    self.sphere,
                    name(self.found.0),
                    name(self.found.1)
                )
            }
            Some(Rule::Pairs) if self.found.0 < 0 => {
                format!("regla 4b: {} referencia contra {}", -self.found.0, -self.found.1)
            }
            Some(Rule::Pairs) => {
                let name = |v: i64| ["desemejante", "semejante"][v.clamp(0, 1) as usize];
                format!(
                    "regla 4b, esfera {}: par {} contra {}",
                    self.sphere,
                    name(self.found.0),
                    name(self.found.1)
                )
            }
            Some(Rule::Pseudoasymmetric) => {
                let name = |v: i64| ["ninguna", "s", "r"][v.clamp(0, 2) as usize];
                format!(
                    "regla 4c, esfera {}: {} contra {}",
                    self.sphere,
                    name(self.found.0),
                    name(self.found.1)
                )
            }
            Some(Rule::Enantiomorphs) => {
                let name = |v: i64| ["S", "R"][v.clamp(0, 1) as usize];
                format!(
                    "regla 5, esfera {}: {} contra {}",
                    self.sphere,
                    name(self.found.0),
                    name(self.found.1)
                )
            }
            Some(Rule::Reference) => {
                format!(
                    "iguales por las cinco reglas; más cerca del ligando elegido, en la esfera {}",
                    self.sphere
                )
            }
            None if self.pending => {
                "no se decidió: falta saber la configuración de otra unidad, o hay dos lecturas de la norma"
                    .to_owned()
            }
            None if self.unknown => "no se decidió: hay un sustituyente sin prioridad definida".to_owned(),
            None if self.limit => {
                "no se decidió: se agotó el recorrido antes de encontrar diferencia".to_owned()
            }
            None => "iguales por las reglas consultadas; sin la geometría de sus ramas, harían falta las \
                     reglas 3 a 5"
                .to_owned(),
        }
    }
}

/// Un número atómico de [`Reason::found`], escrito.
fn atomic(found: i64) -> String {
    if found < 0 {
        format!("{:.3} (media)", -found as f64 / 1000.0)
    } else {
        found.to_string()
    }
}

/// El átomo de un nodo que no es de ninguno.
const NOBODY: u32 = u32::MAX;

/// Un nodo del árbol jerárquico.
#[derive(Clone, Debug, PartialEq)]
struct Node {
    /// El átomo, si hay que seguir por él. `None` en un duplicado y en un
    /// hidrógeno implícito, que no llevan nada.
    atom: Option<u32>,
    parent: u32,
    /// Distancia al centro.
    depth: u32,
    /// Orden del enlace por el que se llega.
    order: i32,
    /// Número atómico por [`SCALE`]. Un duplicado lleva el del átomo que duplica.
    z: i64,
    /// Masa con la que entra en la regla 2, en milésimas de unidad: el
    /// número másico si el documento lo declara, y si no el peso atómico
    /// estándar del elemento. `None` cuando no se sabe.
    mass: Option<i64>,
    /// A qué distancia de la raíz está el átomo que este nodo duplica, para
    /// la regla 1b. `None` si el nodo no es un duplicado.
    duplicates_at: Option<u32>,
    /// De qué átomo es, también si es un duplicado. [`NOBODY`] en un hidrógeno implícito y
    /// en la media de un anillo aromático.
    is: u32,
    /// Si es el duplicado con el que se cierra un anillo: ahí hay un vecino de verdad, y no
    /// el segundo enlace de un doble.
    closes: bool,
    /// Sin prioridad definida: un resto, o lo que hay tras una marca sin leer.
    unknown: bool,
    /// Sus hijos: `first..first + len`, en `nodes` y, ya ordenados, en `sorted`.
    first: u32,
    len: u32,
}

/// El árbol de un centro, entero en una lista: ni desplegarlo, ni compararlo, ni
/// soltarlo usa recursión.
#[derive(Clone, Debug, PartialEq)]
struct Tree {
    nodes: Vec<Node>,
    sorted: Vec<u32>,
    /// Hasta qué distancia del centro están todos los hijos desplegados.
    depth: u32,
    /// Si no queda nada por desplegar.
    complete: bool,
}

/// En qué queda una comparación.
enum Verdict {
    Decided(Ordering, Reason),
    Equal,
    /// Iguales hasta donde llega el árbol, y el árbol sigue.
    Cut(usize),
    /// Se llegó a algo sin prioridad definida.
    Unknown(usize),
}

/// Lo que P-92.1.4.4 dice de cada átomo de un anillo aromático. Se calcula una vez
/// por foto.
#[derive(Clone, Debug, Default)]
pub(crate) struct Mancude {
    /// Enlaces cuyo orden no cuenta: los sustituye la media.
    pub(crate) soft: Vec<bool>,
    /// Número atómico —por [`SCALE`]— y masa del duplicado de cada átomo.
    mean: Vec<Option<(i64, Option<i64>)>>,
    /// Átomos de los que no se sabe qué duplicado llevan.
    unknown: Vec<bool>,
}

impl Mancude {
    pub(crate) fn new(m: &Molecule) -> Mancude {
        use crate::chemistry::Aromatic;
        let n = m.atom_count();
        let mut out =
            Mancude { soft: vec![false; m.bond_count()], mean: vec![None; n], unknown: vec![false; n] };
        for (bond, lost) in m.kekule().unresolved.iter().enumerate() {
            if *lost {
                let (a, b) = m.ends(bond);
                out.unknown[a] = true;
                out.unknown[b] = true;
            }
        }
        if !(0..m.bond_count()).any(|bond| m.order(bond) == 2) {
            return out;
        }
        let rings = m.rings();
        let judged = crate::chemistry::aromaticity(m, rings);
        let yes: Vec<usize> = (0..judged.len()).filter(|ring| judged[*ring].0 == Aromatic::Yes).collect();
        for ring in &yes {
            for bond in &rings.rings[*ring].bonds {
                out.soft[*bond] = true;
            }
        }
        around_the_edge(m, &mut out.soft);
        let carries: Vec<bool> = (0..n)
            .map(|atom| m.neighbors(atom).iter().any(|o| out.soft[o.bond] && m.order(o.bond) == 2))
            .collect();
        for atom in (0..n).filter(|atom| carries[*atom]) {
            let partners: Vec<usize> = m
                .neighbors(atom)
                .iter()
                .filter(|o| out.soft[o.bond] && carries[o.atom])
                .map(|o| o.atom)
                .collect();
            let count = partners.len() as i64;
            let z = partners.iter().map(|a| i64::from(m.atom(*a).z)).sum::<i64>() * SCALE / count;
            let masses: Option<i64> =
                partners.iter().map(|a| mass_of(m.atom(*a).z, m.atom(*a).isotope)).sum();
            out.mean[atom] = Some((z, masses.map(|sum| sum / count)));
        }
        // La carga de un carbociclo está repartida: cualquiera de sus átomos puede ser
        // el que no lleva doble enlace.
        for index in yes {
            let ring = &rings.rings[index];
            let odd = |atom: &&usize| {
                !carries[**atom]
                    && m.atom(**atom).z == 6
                    && m.atom(**atom).charge != 0
                    && m.neighbors(**atom).iter().all(|o| m.order(o.bond) == 1)
            };
            if !ring.atoms.iter().any(|atom| odd(&atom)) {
                continue;
            }
            let alone = rings.systems.iter().all(|s| !s.rings.contains(&index) || s.rings.len() == 1);
            let size = ring.size() as i64;
            let plain = ring.atoms.iter().all(|atom| m.atom(*atom).z == 6 && m.atom(*atom).isotope.is_none());
            for atom in &ring.atoms {
                if alone && plain && SCALE % size == 0 {
                    out.mean[*atom] =
                        Some((6 * SCALE * (size - 1) / size, weight(6).map(|w| w * (size - 1) / size)));
                } else {
                    out.unknown[*atom] = true;
                }
            }
        }
        out
    }
}

/// Los perímetros conjugados que ningún anillo pequeño delata: un anuleno puenteado tiene dos
/// formas de Kekulé aunque ninguno de sus anillos sea aromático por sí solo. Cambiar de
/// forma es recorrer un ciclo en el que alternan dobles y sencillos; si lo hay de 4n+2
/// enlaces, sus dobles no tienen sitio fijo (P-92.1.4.4). Con 4n, como en un
/// ciclooctatetraeno, las dos formas son moléculas distintas y se respeta la dibujada.
fn around_the_edge(m: &Molecule, soft: &mut [bool]) {
    let ring = &m.rings().bond_in_ring;
    let double = |atom: usize| m.neighbors(atom).iter().find(|o| m.order(o.bond) == 2);
    let mut left = BUDGET * 50;
    for start in 0..m.bond_count() {
        if soft[start] || !ring[start] || m.order(start) != 2 {
            continue;
        }
        let (goal, first) = m.ends(start);
        // De cada átomo alcanzado, por qué enlace doble y desde cuál se llegó.
        let mut from: std::collections::HashMap<usize, (usize, usize, usize)> = Default::default();
        let mut queue = std::collections::VecDeque::from([first]);
        'search: while let Some(at) = queue.pop_front() {
            for step in m.neighbors(at) {
                left = left.saturating_sub(1);
                if left == 0 {
                    return;
                }
                if !ring[step.bond] || m.order(step.bond) != 1 {
                    continue;
                }
                if step.atom == goal {
                    let mut bonds = vec![start, step.bond];
                    let mut atoms = vec![goal, first];
                    let mut here = at;
                    while here != first {
                        let (before, single, pair) = from[&here];
                        bonds.extend([single, pair]);
                        atoms.extend([here, {
                            let (a, b) = m.ends(pair);
                            if a == here {
                                b
                            } else {
                                a
                            }
                        }]);
                        here = before;
                    }
                    let length = atoms.len();
                    atoms.sort_unstable();
                    atoms.dedup();
                    if atoms.len() == length && length % 4 == 2 {
                        bonds.iter().for_each(|bond| soft[*bond] = true);
                    }
                    break 'search;
                }
                let Some(next) = double(step.atom).filter(|next| ring[next.bond]) else { continue };
                if step.atom != first && next.atom != first && !from.contains_key(&next.atom) {
                    from.insert(next.atom, (at, step.bond, next.bond));
                    queue.push_back(next.atom);
                }
            }
        }
    }
}

/// Ordena los sustituyentes de `center`, de mayor a menor prioridad.
///
/// Los hidrógenos del átomo entran como sustituyentes, que es lo que son. Un empate
/// entre dos ramas es una respuesta legítima —dos metilos de un isopropilo
/// empatan—, y quien pregunte lo sabrá por [`tie`]. Si dos ramas no se separaron
/// porque se acabó el árbol o por un sustituyente sin prioridad, la respuesta es
/// [`Order::Undecided`].
pub fn rank(m: &Molecule, center: usize) -> Order {
    rank_without(m, center, None)
}

/// Lo mismo, sin contar uno de los vecinos: en un doble enlace sólo se comparan los
/// otros dos.
pub(crate) fn rank_without(m: &Molecule, center: usize, skip: Option<usize>) -> Order {
    match branches_of(m, center, skip) {
        Ok(branches) => {
            for pair in branches.windows(2) {
                let (_, reason) = tell_apart(&pair[0], &pair[1]);
                if reason.unknown {
                    return Order::Undecided("un sustituyente no tiene prioridad definida");
                }
                if reason.limit {
                    return Order::Undecided("el árbol jerárquico se hizo demasiado grande");
                }
            }
            Order::Ranked(branches)
        }
        Err(why) => Order::Undecided(why),
    }
}

/// Lo mismo que [`rank`], y además por qué cada rama fue antes que la
/// siguiente. Para auditar, enseñar y depurar: el motor tiene que poder
/// explicarse.
///
/// Con *n* ramas hay *n-1* razones, la de cada par consecutivo. También las hay
/// cuando la respuesta es que no se sabe: dicen cuál es el par que falla.
pub fn explain(m: &Molecule, center: usize) -> (Order, Vec<Reason>) {
    let reasons = match branches_of(m, center, None) {
        Ok(branches) => branches.windows(2).map(|pair| tell_apart(&pair[0], &pair[1]).1).collect(),
        Err(_) => Vec::new(),
    };
    (rank(m, center), reasons)
}

/// Si en el orden hay dos sustituyentes que no se pueden separar.
pub fn tie(order: &Order) -> bool {
    let Order::Ranked(branches) = order else { return true };
    branches.windows(2).any(|pair| compare_branches(&pair[0], &pair[1]) == Ordering::Equal)
}

/// Compara dos sustituyentes del mismo átomo. Mayor es «va delante».
pub fn compare_branches(a: &Branch, b: &Branch) -> Ordering {
    tell_apart(a, b).0
}

/// Compara dos sustituyentes **del mismo centro** y dice por qué.
///
/// Cada regla se agota sobre el árbol entero antes de pasar a la siguiente,
/// que es lo que pide P-92.1.3. Si una no se pudo agotar, no se pasa.
pub fn tell_apart(a: &Branch, b: &Branch) -> (Ordering, Reason) {
    apart(&a.tree, a.root, b.root)
}

fn apart(tree: &Tree, a: u32, b: u32) -> (Ordering, Reason) {
    for rule in Rule::CONSTITUTION {
        match tree.walk(a, b, rule, false) {
            Verdict::Decided(order, reason) => return (order, reason),
            Verdict::Equal => {}
            Verdict::Cut(sphere) => {
                return (Ordering::Equal, Reason { limit: true, sphere, ..Reason::tied() });
            }
            Verdict::Unknown(sphere) => {
                return (Ordering::Equal, Reason { unknown: true, sphere, ..Reason::tied() });
            }
        }
    }
    (Ordering::Equal, Reason::tied())
}

/// Las ramas de un centro, ya ordenadas.
fn branches_of(m: &Molecule, center: usize, skip: Option<usize>) -> Result<Vec<Branch>, &'static str> {
    let (tree, ranked) = grown(m, center, skip)?;
    let tree = Arc::new(tree);
    Ok(ranked
        .into_iter()
        .map(|root| {
            let atom = tree.nodes[root as usize].atom.map(|atom| atom as usize);
            let bond = atom.and_then(|atom| m.bond_between(center, atom));
            Branch { atom, bond, tree: tree.clone(), root }
        })
        .collect())
}

/// El árbol de un centro, desplegado hasta donde hace falta, y las raíces de sus ramas
/// ordenadas por las reglas 1 y 2.
fn grown(m: &Molecule, center: usize, skip: Option<usize>) -> Result<(Tree, Vec<u32>), &'static str> {
    let mut tree = Tree::rooted(m, center);
    // Las raíces: los hijos del centro, sin los duplicados que dejaría un enlace
    // múltiple suyo, que no son sustituyentes.
    let roots: Vec<u32> = tree
        .kids(0)
        .iter()
        .copied()
        .filter(|kid| {
            let node = &tree.nodes[*kid as usize];
            node.duplicates_at.is_none() && (skip.is_none() || node.atom != skip.map(|atom| atom as u32))
        })
        .collect();
    if roots.is_empty() {
        return Err("el átomo no tiene sustituyentes");
    }
    // Se mira cada vez el doble de lejos, y sólo mientras haga falta.
    let mut depth = 4;
    let mut ranked = roots;
    loop {
        tree.grow(m, depth);
        tree.settle();
        ranked.sort_by(|a, b| tree.order(*b, *a));
        let open = ranked.windows(2).any(|pair| {
            matches!(tree.walk(pair[0], pair[1], Rule::AtomicNumber, false), Verdict::Cut(_) | Verdict::Equal)
        });
        if tree.complete || !open || tree.depth < depth {
            break;
        }
        depth *= 2;
    }
    Ok((tree, ranked))
}

/// Los motivos que son un límite de este programa y no de la molécula ni de la norma.
pub(crate) const NOT_DECLARED: &str = "depende de otra unidad cuya configuración no está declarada";
pub(crate) const TOO_BIG: &str = "el árbol jerárquico se hizo demasiado grande";
pub(crate) const TOO_MUCH: &str = "comparar las ramas pedía demasiado trabajo";

/// En qué queda ordenar los ligandos de un centro con todas las reglas.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Outcome {
    /// Todos distintos. `swaps`: al reflejar la molécula el orden cambia en una
    /// permutación impar, y por eso el descriptor no cambia: es *r* o *s*.
    Distinct { swaps: bool },
    /// Hay ligandos iguales por todas las reglas: no es una unidad estereogénica.
    Tied,
    /// No se sabe, y por qué. `depends_on` es el átomo de la unidad de la que depende.
    Undecided { why: &'static str, depends_on: Option<usize> },
}

/// La respuesta de [`judge`], con las decisiones que la dieron.
#[derive(Clone, Debug, PartialEq)]
pub struct Judged {
    /// De mayor a menor. Sin el par libre, que siempre va el último.
    pub order: Vec<Ligand>,
    pub outcome: Outcome,
    /// Por qué va cada uno delante del siguiente.
    pub reasons: Vec<Reason>,
    /// Los descriptores auxiliares que había a la vista, si se pidieron.
    pub marks: Vec<auxiliary::Seen>,
    /// Cuántos había, aunque no se den todos.
    pub marks_found: usize,
    /// Nodos del árbol, esferas desplegadas y nodos visitados por las reglas 3 a 5.
    pub nodes: usize,
    pub spheres: usize,
    pub work: usize,
}

/// Ordena los ligandos de `center` con todas las reglas. `skip` es el otro extremo si lo que
/// se mira es un doble enlace. `marks` es cuántos descriptores auxiliares se quieren ver:
/// pedirlos no cambia nada de lo demás.
pub fn judge(m: &Molecule, layout: &Layout, center: usize, skip: Option<usize>, marks: usize) -> Judged {
    judge_within(m, layout, center, skip, marks, auxiliary::WORK).0
}

/// Lo mismo, con un tope de trabajo para las reglas 3 a 5, y si con él bastó. Con tope cero no
/// se empiezan: `false` es que hacen falta.
pub(crate) fn judge_within(
    m: &Molecule,
    layout: &Layout,
    center: usize,
    skip: Option<usize>,
    marks: usize,
    work: usize,
) -> (Judged, bool) {
    let undecided = |why, depends_on| Outcome::Undecided { why, depends_on };
    let mut out = Judged {
        order: Vec::new(),
        outcome: Outcome::Tied,
        reasons: Vec::new(),
        marks: Vec::new(),
        marks_found: 0,
        nodes: 0,
        spheres: 0,
        work: 0,
    };
    let (tree, roots) = match grown(m, center, skip) {
        Ok(found) => found,
        Err(why) => {
            out.outcome = undecided(why, None);
            return (out, true);
        }
    };
    (out.nodes, out.spheres) = (tree.nodes.len(), tree.depth as usize);
    let ligands = |order: &[u32]| {
        let is = |root: &u32| match tree.nodes[*root as usize].is {
            NOBODY => Ligand::Hydrogen,
            atom => Ligand::Atom(atom as usize),
        };
        order.iter().map(is).collect()
    };
    out.order = ligands(&roots);
    out.reasons = roots.windows(2).map(|pair| apart(&tree, pair[0], pair[1]).1).collect();
    if out.reasons.iter().any(|reason| reason.unknown) {
        out.outcome = undecided("un sustituyente no tiene prioridad definida", None);
        return (out, true);
    }
    if out.reasons.iter().any(|reason| reason.limit) {
        out.outcome = undecided(TOO_BIG, None);
        return (out, true);
    }
    if out.reasons.iter().all(|reason| reason.rule.is_some()) {
        out.outcome = Outcome::Distinct { swaps: false };
        return (out, true);
    }
    if work == 0 {
        out.outcome = undecided(TOO_MUCH, None);
        return (out, false);
    }
    let mut ranker = auxiliary::Ranker::new(m, layout, &tree, work);
    let (order, reasons, outcome) = match ranker.rank(&roots) {
        auxiliary::Ranking::Distinct { order, reasons, swaps } => {
            (order, reasons, Outcome::Distinct { swaps })
        }
        auxiliary::Ranking::Tied { order, reasons } => (order, reasons, Outcome::Tied),
        auxiliary::Ranking::Open { order, reasons, atom, undeclared } => {
            let why =
                if undeclared { NOT_DECLARED } else { "depende de otra unidad que no se sabe interpretar" };
            (order, reasons, undecided(why, atom))
        }
        auxiliary::Ranking::Split { order, reasons } => {
            (order, reasons, undecided("la norma admite dos lecturas y dan descriptores distintos", None))
        }
        auxiliary::Ranking::Beyond { order, reasons } => {
            let why =
                "sus ligandos son iguales por las cinco reglas y la norma no dice cómo elegir entre ellos";
            (order, reasons, undecided(why, None))
        }
        auxiliary::Ranking::Out => (roots, out.reasons, undecided(TOO_MUCH, None)),
    };
    (out.order, out.reasons, out.outcome) = (ligands(&order), reasons, outcome);
    out.work = ranker.work_done();
    if marks > 0 {
        (out.marks, out.marks_found) = ranker.seen(marks);
    }
    let done = !matches!(out.outcome, Outcome::Undecided { why, .. } if why == TOO_MUCH);
    (out, done)
}

impl Tree {
    fn rooted(m: &Molecule, center: usize) -> Tree {
        let mut tree = Tree { nodes: Vec::new(), sorted: vec![0], depth: 0, complete: false };
        tree.nodes.push(real(m, center, 0, 0, 1));
        tree.expand(m, 0);
        tree.depth = 1;
        tree
    }

    fn kids(&self, node: u32) -> &[u32] {
        let seen = &self.nodes[node as usize];
        &self.sorted[seen.first as usize..(seen.first + seen.len) as usize]
    }

    /// Despliega esferas enteras hasta `depth`, o hasta donde llegue el presupuesto.
    fn grow(&mut self, m: &Molecule, depth: u32) {
        while self.depth < depth && !self.complete {
            // Los de la última esfera son los últimos de la lista.
            let end = self.nodes.len();
            let start = self.nodes.partition_point(|node| node.depth < self.depth);
            for index in start..end {
                self.expand(m, index as u32);
                if self.nodes.len() > BUDGET {
                    // Una esfera a medias no se puede comparar: se deshace.
                    self.nodes.truncate(end);
                    self.sorted.truncate(end);
                    for node in &mut self.nodes[start..] {
                        (node.first, node.len) = (0, 0);
                    }
                    return;
                }
            }
            if self.nodes.len() == end {
                self.complete = true;
            } else {
                self.depth += 1;
            }
        }
    }

    /// Cuelga de un nodo sus hijos.
    fn expand(&mut self, m: &Molecule, index: u32) {
        let Node { atom: Some(atom), parent, depth, order, .. } = self.nodes[index as usize] else { return };
        let atom = atom as usize;
        let first = self.nodes.len() as u32;
        let from = (index != 0).then(|| self.nodes[parent as usize].atom).flatten().map(|a| a as usize);
        let mancude = m.mancude();
        // El enlace por el que se llega duplica el átomo del que se viene: un
        // enlace doble, una vez; uno triple, dos.
        if let Some(previous) = from {
            for _ in 1..order {
                self.nodes.push(duplicate(m, previous, index, depth + 1, depth - 1));
            }
        }
        let in_ring = &m.rings().bond_in_ring;
        for neighbor in m.neighbors(atom) {
            if Some(neighbor.atom) == from {
                continue;
            }
            // En el centro cada enlace cuenta uno: un S=O o un P=O de un tetraedro no
            // duplican nada (P-93.2.4), y en un doble enlace el otro extremo no entra.
            let single = index == 0 || mancude.soft[neighbor.bond];
            let bond = if single { 1 } else { m.order(neighbor.bond).max(1) };
            // Volver a un átomo del camino sólo puede pasar por un enlace de anillo.
            let seen = if in_ring[neighbor.bond] { self.on_path(index, neighbor.atom) } else { None };
            if let Some(at) = seen {
                // Cierre de anillo: un duplicado del átomo al que se vuelve, sin
                // nada colgando. Su distancia a la raíz es la de aquel átomo.
                for copy in 0..bond {
                    let closes = copy == 0;
                    self.nodes.push(Node { closes, ..duplicate(m, neighbor.atom, index, depth + 1, at) });
                }
                continue;
            }
            // El enlace múltiple duplica también hacia delante: el duplicado
            // corresponde al vecino, que está una esfera más allá.
            for _ in 1..bond {
                self.nodes.push(duplicate(m, neighbor.atom, index, depth + 1, depth + 1));
            }
            self.nodes.push(real(m, neighbor.atom, index, depth + 1, bond));
        }
        if let Some((z, mass)) = mancude.mean[atom] {
            self.nodes.push(Node { z, mass, is: NOBODY, ..duplicate(m, atom, index, depth + 1, depth) });
        }
        if mancude.unknown[atom] {
            self.nodes.push(Node {
                unknown: true,
                is: NOBODY,
                ..duplicate(m, atom, index, depth + 1, depth)
            });
        }
        for _ in 0..m.atom(atom).hydrogens.max(0) {
            self.nodes.push(Node {
                atom: None,
                parent: index,
                depth: depth + 1,
                order: 1,
                z: SCALE,
                mass: weight(1),
                duplicates_at: None,
                is: NOBODY,
                closes: false,
                unknown: false,
                first: 0,
                len: 0,
            });
        }
        let end = self.nodes.len() as u32;
        self.sorted.extend(first..end);
        let node = &mut self.nodes[index as usize];
        (node.first, node.len) = (first, end - first);
    }

    /// A qué distancia del centro está `atom` en el camino que lleva a `index`.
    fn on_path(&self, index: u32, atom: usize) -> Option<u32> {
        let mut at = index;
        loop {
            let node = &self.nodes[at as usize];
            if node.atom == Some(atom as u32) {
                return Some(node.depth);
            }
            if at == 0 {
                return None;
            }
            at = node.parent;
        }
    }

    /// Ordena los hijos de cada nodo, de mayor a menor, de abajo arriba: así el
    /// orden de exploración es el mismo para todas las reglas (P-92.1.5).
    fn settle(&mut self) {
        for index in (0..self.nodes.len()).rev() {
            let (first, len) = (self.nodes[index].first as usize, self.nodes[index].len as usize);
            if len < 2 {
                continue;
            }
            let mut kids = self.sorted[first..first + len].to_vec();
            kids.sort_by(|a, b| self.order(*b, *a));
            self.sorted[first..first + len].copy_from_slice(&kids);
        }
    }

    /// Un orden **total** para colocar nodos. No es una respuesta: lo que no se sabe
    /// se coloca siempre igual, y quien compara de verdad lo ve y se abstiene. Las
    /// reglas inferiores sólo entran con el árbol entero.
    fn order(&self, a: u32, b: u32) -> Ordering {
        let rules = if self.complete { &Rule::CONSTITUTION[..] } else { &Rule::CONSTITUTION[..1] };
        for rule in rules {
            if let Verdict::Decided(order, _) = self.walk(a, b, *rule, true) {
                return order;
            }
        }
        Ordering::Equal
    }

    /// Recorre los dos árboles esfera a esfera mirando **una sola** regla. Los
    /// conjuntos se comparan padre con padre, y lo que falta en uno es un fantasma:
    /// una rama corta no descoloca a las que van detrás.
    fn walk(&self, a: u32, b: u32, rule: Rule, placing: bool) -> Verdict {
        let mut pairs = vec![(a, b)];
        let mut next: Vec<(Option<u32>, Option<u32>)> = vec![(Some(a), Some(b))];
        for sphere in 0.. {
            let blind = |node: &Option<u32>| node.is_some_and(|node| self.nodes[node as usize].unknown);
            if !placing && next.iter().any(|(one, two)| blind(one) || blind(two)) {
                return Verdict::Unknown(sphere);
            }
            for (one, two) in &next {
                match self.decide(*one, *two, rule, placing) {
                    None => return Verdict::Unknown(sphere),
                    Some((Ordering::Equal, _)) => {}
                    Some((order, found)) => {
                        let is = |node: &Option<u32>| {
                            node.map(|node| self.nodes[node as usize].is).filter(|atom| *atom != NOBODY)
                        };
                        let atoms = (is(one), is(two));
                        let copy = |node: &Option<u32>| {
                            node.is_some_and(|node| self.nodes[node as usize].duplicates_at.is_some())
                        };
                        let copies = (copy(one), copy(two));
                        let reason =
                            Reason { rule: Some(rule), sphere, found, atoms, copies, ..Reason::tied() };
                        return Verdict::Decided(order, reason);
                    }
                }
            }
            pairs.clear();
            pairs.extend(next.iter().filter_map(|(one, two)| Some(((*one)?, (*two)?))));
            next.clear();
            for (one, two) in &pairs {
                let open = |node: u32| {
                    let node = &self.nodes[node as usize];
                    !self.complete && node.depth == self.depth && node.atom.is_some()
                };
                if open(*one) || open(*two) {
                    return Verdict::Cut(sphere);
                }
                let (here, there) = (self.kids(*one), self.kids(*two));
                next.extend(
                    (0..here.len().max(there.len())).map(|i| (here.get(i).copied(), there.get(i).copied())),
                );
            }
            if next.is_empty() {
                break;
            }
        }
        Verdict::Equal
    }

    /// Compara dos nodos por una regla. `None` si no se puede saber.
    fn decide(
        &self,
        one: Option<u32>,
        two: Option<u32>,
        rule: Rule,
        placing: bool,
    ) -> Option<(Ordering, (i64, i64))> {
        let node = |index: Option<u32>| index.map(|index| &self.nodes[index as usize]);
        let (one, two) = (node(one), node(two));
        match rule {
            Rule::AtomicNumber => {
                // Un fantasma es cero; lo desconocido, sólo para colocarlo, menos uno.
                let z = |node: Option<&Node>| node.map_or(0, |node| if node.unknown { -1 } else { node.z });
                let shown = |z: i64| if z % SCALE == 0 { z / SCALE } else { -(z * 1000 / SCALE) };
                Some((z(one).cmp(&z(two)), (shown(z(one)), shown(z(two)))))
            }
            Rule::DuplicateDistance => {
                // Más cerca de la raíz, más prioridad: se compara el negativo. La regla
                // habla de dos duplicados; con un átomo de verdad no dice nada.
                let at = |node: Option<&Node>| node.and_then(|node| node.duplicates_at).map(i64::from);
                let (x, y) = match (at(one), at(two)) {
                    (Some(x), Some(y)) => (-x, -y),
                    (x, y) if placing => (x.map_or(1, |x| -x), y.map_or(1, |y| -y)),
                    _ => (0, 0),
                };
                Some((x.cmp(&y), (x, y)))
            }
            Rule::MassNumber => {
                let mass = |node: Option<&Node>| node.and_then(|node| node.mass);
                let (x, y) = match (mass(one), mass(two)) {
                    (Some(x), Some(y)) => (x, y),
                    (None, None) => (0, 0),
                    (x, y) if placing => (x.unwrap_or(0), y.unwrap_or(0)),
                    // Un isótopo declarado contra un elemento sin peso tabulado.
                    _ => return None,
                };
                // La regla 2 no separa un elemento de su isótopo dominante.
                let close = (x - y).abs() < (SAME_MASS * 1000.0) as i64;
                Some((if close { Ordering::Equal } else { x.cmp(&y) }, (x, y)))
            }
            // Las demás miran marcas, que no están en el árbol: van en `auxiliary`.
            _ => Some((Ordering::Equal, (0, 0))),
        }
    }
}

fn real(m: &Molecule, atom: usize, parent: u32, depth: u32, order: i32) -> Node {
    let data = m.atom(atom);
    Node {
        atom: Some(atom as u32),
        parent,
        depth,
        order,
        z: i64::from(data.z) * SCALE,
        mass: mass_of(data.z, data.isotope),
        duplicates_at: None,
        is: atom as u32,
        closes: false,
        unknown: data.z == 0,
        first: 0,
        len: 0,
    }
}

fn duplicate(m: &Molecule, atom: usize, parent: u32, depth: u32, at: u32) -> Node {
    Node { atom: None, duplicates_at: Some(at), ..real(m, atom, parent, depth, 1) }
}

/// La masa con la que un átomo entra en la regla 2, en milésimas: su número
/// másico si está declarado, y si no el peso atómico estándar del elemento.
fn mass_of(z: u8, isotope: Option<i32>) -> Option<i64> {
    match isotope {
        Some(number) => Some(i64::from(number) * 1000),
        None => weight(z),
    }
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
        let Ok(branches) = branches_of(&m, 0, None) else { panic!("se puede desplegar") };
        let tree = &branches[0].tree;
        assert!(tree.complete);
        // Los cierres que cuelgan de esta rama, y no de la otra.
        let mut inside = vec![false; tree.nodes.len()];
        inside[branches[0].root as usize] = true;
        let mut closures = Vec::new();
        for index in 1..tree.nodes.len() {
            let node = &tree.nodes[index];
            inside[index] |= inside[node.parent as usize];
            if inside[index] {
                closures.extend(node.duplicates_at);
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
        let Ok(branches) = branches_of(&m, 0, None) else { panic!("se puede desplegar") };
        let carbonyl = branches[0].tree.kids(branches[0].root);
        let copies: Vec<Option<u32>> =
            carbonyl.iter().map(|kid| branches[0].tree.nodes[*kid as usize].duplicates_at).collect();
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

    /// Un centro con dos cadenas de `length` carbonos: la primera lleva ¹³C en la raíz y
    /// acaba en flúor; la segunda acaba en cloro.
    fn far_apart(length: usize) -> Molecule {
        let mut atoms = vec![("C", 1, 0), ("O", 1, 0)];
        let mut bonds = vec![(1, 2, 1)];
        for end in ["F", "Cl"] {
            let mut last = 1;
            for _ in 0..length {
                atoms.push(("C", 2, 0));
                bonds.push((last, atoms.len() as i64, 1));
                last = atoms.len() as i64;
            }
            atoms.push((end, 0, 0));
            bonds.push((last, atoms.len() as i64, 1));
        }
        labelled(&examples::drawn(&atoms, &bonds), 2, 13)
    }

    /// CIP-01: el cloro manda sobre el isótopo esté a la distancia que esté, y donde
    /// no se llega a verlo la respuesta es que no se sabe.
    #[test]
    fn a_far_constitutional_difference_is_never_beaten_by_a_near_isotope() {
        for length in [1, 2, 62, 63, 64, 65, 66, 100, 500, 3_000] {
            let m = far_apart(length);
            assert_eq!(
                ranked(&m, 0),
                [Some(1), Some(2 + length + 1), Some(2), None],
                "a {length} enlaces decide la regla 1a"
            );
            let (_, reasons) = explain(&m, 0);
            assert_eq!((reasons[1].rule, reasons[1].sphere), (Some(Rule::AtomicNumber), length));
        }
        // Más allá del presupuesto: ni aborta ni contesta con el isótopo.
        for length in [4_000, 9_500, 30_000] {
            let (order, reasons) = explain(&far_apart(length), 0);
            assert!(matches!(order, Order::Undecided(_)), "{length}");
            assert!(reasons[1].limit && reasons[1].rule.is_none(), "{length}: {:?}", reasons[1]);
        }
    }

    /// Con la pila de un hilo pequeño, porque la profundidad no debe gastar pila.
    #[test]
    fn a_deep_molecule_does_not_use_the_stack() {
        let run = || matches!(rank(&far_apart(50_000), 0), Order::Undecided(_));
        let small = std::thread::Builder::new().stack_size(128 * 1024).spawn(run).expect("hay hilos");
        assert!(small.join().expect("no se desborda"));
    }

    /// Un conjunto corto no descoloca a los que van detrás: se comparan por padres.
    #[test]
    fn the_sets_are_compared_parent_by_parent() {
        // Rama A: CH(O–CH₃)(SH). Rama B: CH(OH)(S–CH₃).
        let m = examples::drawn(
            &[
                ("C", 1, 0),
                ("F", 0, 0),
                ("C", 1, 0),
                ("O", 0, 0),
                ("C", 3, 0),
                ("S", 1, 0),
                ("C", 1, 0),
                ("O", 1, 0),
                ("S", 0, 0),
                ("C", 3, 0),
            ],
            &[
                (1, 2, 1),
                (1, 3, 1),
                (3, 4, 1),
                (4, 5, 1),
                (3, 6, 1),
                (1, 7, 1),
                (7, 8, 1),
                (7, 9, 1),
                (9, 10, 1),
            ],
        );
        // En la esfera 2, el S va delante del O. {H} contra {C} bajo el azufre
        // decide antes que {C} contra {H} bajo el oxígeno.
        assert_eq!(ranked(&m, 0), [Some(1), Some(6), Some(2), None]);
    }

    /// P-92.1.4.4: la forma de Kekulé no decide. Piridin-2-ilo contra fenilo, y los dos
    /// repartos de un anillo con el centro colgando.
    #[test]
    fn a_kekule_form_does_not_rank_the_ring() {
        let ring = |shift: usize| {
            let mut bonds = vec![(1, 2, 1), (1, 3, 1), (1, 4, 1)];
            for start in [4i64, 10] {
                for i in 0..6i64 {
                    let double = (i as usize + shift).is_multiple_of(2);
                    bonds.push((start + i, start + (i + 1) % 6, if double { 2 } else { 1 }));
                }
            }
            bonds.push((1, 10, 1));
            bonds.retain(|b| *b != (1, 3, 1));
            let mut atoms = vec![("C", 1, 0), ("O", 1, 0), ("He", 0, 0)];
            for ring in 0..2 {
                for i in 0..6 {
                    atoms.push(match (ring, i) {
                        (0, 1) => ("N", 0, 0),
                        (_, 0) => ("C", 0, 0),
                        _ => ("C", 1, 0),
                    });
                }
            }
            examples::drawn(&atoms, &bonds)
        };
        for shift in [0, 1] {
            let m = ring(shift);
            assert_eq!(ranked(&m, 0), [Some(1), Some(3), Some(9), None], "piridilo delante de fenilo");
            let (_, reasons) = explain(&m, 0);
            // {N, C½N, C} contra {C, C, C}: el nitrógeno de verdad ya decide.
            assert_eq!(reasons[1].found, (7, 6));
        }
    }

    /// Un resto no tiene número atómico: ni gana, ni pierde, ni empata.
    #[test]
    fn a_rest_has_no_priority_unless_it_is_not_needed() {
        let near = examples::drawn(
            &[("C", 1, 0), ("Br", 0, 0), ("Cl", 0, 0), ("R1", 0, 0)],
            &[(1, 2, 1), (1, 3, 1), (1, 4, 1)],
        );
        assert!(matches!(rank(&near, 0), Order::Undecided(_)));
        // Lejos, y decidido antes de llegar: no estorba.
        let far = examples::drawn(
            &[("C", 1, 0), ("Br", 0, 0), ("Cl", 0, 0), ("C", 2, 0), ("R1", 0, 0)],
            &[(1, 2, 1), (1, 3, 1), (1, 4, 1), (4, 5, 1)],
        );
        assert_eq!(ranked(&far, 0), [Some(1), Some(2), Some(3), None]);
    }

    /// El ejemplo de P-92.2.2 para la regla 1b: en el C-5 del biciclo[3.1.0]hex-2-eno,
    /// `C-1 > C-6 > C-4 > H`.
    #[test]
    fn the_example_of_the_norm_for_rule_one_b() {
        let m = examples::drawn(
            &[("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 2, 0), ("C", 1, 0), ("C", 2, 0)],
            &[(1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 5, 1), (5, 6, 1), (6, 1, 1), (1, 5, 1)],
        );
        assert_eq!(ranked(&m, 4), [Some(0), Some(5), Some(3), None]);
        let (_, reasons) = explain(&m, 4);
        println!("{}", reasons.iter().map(Reason::told).collect::<Vec<_>>().join("; "));
    }
}
