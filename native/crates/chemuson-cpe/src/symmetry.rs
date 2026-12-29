//! Equivalencia de átomos por refinamiento de colores.
//!
//! Dos átomos están en la misma clase si no hay forma de distinguirlos
//! mirando lo que tienen alrededor, por lejos que se mire. Es lo que hace
//! que en el tolueno haya un orto, un meta y un para, y que en el
//! adamantano sólo haya dos clases de carbono.
//!
//! **Lo que esto es y lo que no.** Es refinamiento iterativo de colores
//! —Morgan, o 1-WL—: dos átomos de la misma clase *pueden* ser
//! equivalentes, pero no está demostrado que lo sean. En grafos muy
//! regulares el método los junta sin que haya automorfismo que los lleve el
//! uno al otro. Para contar hidrógenos equivalentes en un espectro o para
//! numerar un anillo es lo que se usa; para afirmar que dos átomos son
//! idénticos hace falta un automorfismo, y eso es otra cosa.

use std::collections::BTreeMap;

use crate::graph::Molecule;

/// El reparto de los átomos en clases.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Classes {
    /// Clase de cada átomo, por índice de la foto.
    pub of_atom: Vec<usize>,
    /// Cuántas vueltas de refinamiento hicieron falta.
    pub rounds: u32,
    /// Cuántas clases distintas han salido.
    pub count: usize,
}

impl Classes {
    /// Los átomos de cada clase, en orden.
    pub fn orbits(&self) -> Vec<Vec<usize>> {
        let mut orbits = vec![Vec::new(); self.count];
        for (atom, class) in self.of_atom.iter().enumerate() {
            orbits[*class].push(atom);
        }
        orbits
    }

    pub fn same(&self, a: usize, b: usize) -> bool {
        self.of_atom[a] == self.of_atom[b]
    }

    /// Cuántos átomos hay en la clase de este átomo.
    pub fn size_of(&self, atom: usize) -> usize {
        let class = self.of_atom[atom];
        self.of_atom.iter().filter(|other| **other == class).count()
    }
}

/// Lo que distingue a un átomo antes de mirar a sus vecinos.
fn first_colour(m: &Molecule, atom: usize) -> (u8, i32, i32, i32, usize, bool) {
    let seen = &m.atoms()[atom];
    (seen.z, seen.isotope.unwrap_or(0), seen.charge, seen.hydrogens, m.degree(atom), seen.radical)
}

/// Enlaces que hay que tratar como aromáticos: los marcados en el
/// documento y los de un anillo que cumple Hückel.
///
/// Importa para la equivalencia: en un benceno escrito en forma de Kekulé
/// los órdenes alternan, y si se miran como están, los seis carbonos salen
/// en seis clases distintas. No lo son: las dos formas de Kekulé describen
/// la misma molécula.
fn aromatic_bonds(m: &Molecule) -> Vec<bool> {
    let mut aromatic: Vec<bool> = m.bonds().iter().map(|bond| bond.aromatic).collect();
    let rings = crate::cycles::perceive(m);
    for (index, answer) in crate::chemistry::aromaticity(m, &rings).into_iter().enumerate() {
        if answer.0 == crate::chemistry::Aromatic::Yes {
            for bond in &rings.rings[index].bonds {
                aromatic[*bond] = true;
            }
        }
    }
    aromatic
}

/// Clases de equivalencia de los átomos de la foto.
pub fn classes(m: &Molecule) -> Classes {
    let n = m.atom_count();
    if n == 0 {
        return Classes { of_atom: Vec::new(), rounds: 0, count: 0 };
    }
    // Primer reparto: lo que se ve del átomo mismo.
    let mut keys: BTreeMap<(u8, i32, i32, i32, usize, bool), usize> = BTreeMap::new();
    for atom in 0..n {
        let next = keys.len();
        keys.entry(first_colour(m, atom)).or_insert(next);
    }
    let mut colour: Vec<usize> = (0..n).map(|atom| keys[&first_colour(m, atom)]).collect();
    let aromatic = aromatic_bonds(m);
    let mut count = keys.len();
    let mut rounds = 0;
    // Y a partir de ahí, lo que se ve de los vecinos, hasta que deje de
    // partir clases. Cada vuelta mira un enlace más lejos.
    loop {
        let mut table: BTreeMap<(usize, Vec<(i32, usize)>), usize> = BTreeMap::new();
        let mut next_colour = vec![0; n];
        for atom in 0..n {
            let mut around: Vec<(i32, usize)> = m
                .neighbors(atom)
                .iter()
                .map(|neighbor| {
                    // Un enlace aromático no es ni sencillo ni doble: la
                    // forma de Kekulé no puede partir clases.
                    let order = if aromatic[neighbor.bond] { 0 } else { m.bonds()[neighbor.bond].order };
                    (order, colour[neighbor.atom])
                })
                .collect();
            around.sort_unstable();
            let size = table.len();
            let key = (colour[atom], around);
            next_colour[atom] = *table.entry(key).or_insert(size);
        }
        rounds += 1;
        if table.len() == count {
            // Ya no se parte más: las clases son éstas.
            return Classes { of_atom: colour, rounds, count };
        }
        count = table.len();
        colour = next_colour;
    }
}

/// Dos enlaces son equivalentes si lo son sus extremos, en algún orden.
pub fn equivalent_bonds(m: &Molecule, classes: &Classes) -> Vec<usize> {
    let mut table: BTreeMap<(usize, usize, i32, bool), usize> = BTreeMap::new();
    (0..m.bond_count())
        .map(|bond| {
            let (a, b) = m.ends(bond);
            let (low, high) =
                (classes.of_atom[a].min(classes.of_atom[b]), classes.of_atom[a].max(classes.of_atom[b]));
            let seen = &m.bonds()[bond];
            let size = table.len();
            *table.entry((low, high, seen.order, seen.aromatic)).or_insert(size)
        })
        .collect()
}

/// Cuántos pasos de búsqueda se gastan como mucho en demostrar o descartar
/// un automorfismo. Una estructura muy simétrica —un calixareno, un éter
/// corona, un macrociclo repetitivo— puede pedir mucho, y es preferible
/// decir «no lo sé» a quedarse pensando.
const SEARCH: usize = 200_000;

/// Lo que se puede decir de dos átomos cuando se les exige ser el mismo.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Same {
    /// Hay un automorfismo del grafo etiquetado que lleva uno al otro.
    Proven,
    /// No lo hay: son distinguibles, aunque el refinamiento los junte.
    No,
    /// No se pudo decidir con el presupuesto de búsqueda.
    Unknown,
}

/// Órbitas de verdad: dos átomos están en la misma órbita si **hay un
/// automorfismo** del grafo etiquetado que lleva el uno al otro.
///
/// Las clases de [`classes`] son una cota superior —dos átomos de clases
/// distintas no son equivalentes, seguro—, pero no una demostración: el
/// refinamiento junta átomos que ningún automorfismo relaciona. El caso más
/// claro no necesita grafos raros: en una hoja con un ciclopropano y un
/// ciclohexano, todos los carbonos tienen grado dos, dos hidrógenos y el
/// mismo entorno por muchas vueltas que se den, así que el refinamiento los
/// mete en una sola clase. No son equivalentes, y sus espectros no se
/// parecen.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Orbits {
    /// Órbita de cada átomo, por índice de la foto.
    pub of_atom: Vec<usize>,
    pub count: usize,
    /// Pares que el refinamiento juntó y la búsqueda no pudo decidir dentro
    /// del presupuesto. Mientras esto no esté vacío, las órbitas son lo
    /// mejor que se sabe, no lo que es.
    pub undecided: Vec<(usize, usize)>,
}

impl Orbits {
    pub fn same(&self, a: usize, b: usize) -> bool {
        self.of_atom[a] == self.of_atom[b]
    }

    /// Los átomos de cada órbita, en orden.
    pub fn groups(&self) -> Vec<Vec<usize>> {
        let mut out = vec![Vec::new(); self.count];
        for (atom, orbit) in self.of_atom.iter().enumerate() {
            out[*orbit].push(atom);
        }
        out
    }

    /// Si todo lo que dice está demostrado.
    pub fn complete(&self) -> bool {
        self.undecided.is_empty()
    }
}

/// Si hay un automorfismo que lleve `a` a `b`.
///
/// Primero el refinamiento, que es barato y descarta la mayoría: átomos de
/// clases distintas no son equivalentes. Lo que el refinamiento junta se
/// comprueba buscando la biyección, con vuelta atrás y con presupuesto.
pub fn maps_onto(m: &Molecule, a: usize, b: usize) -> Same {
    let colour = classes(m);
    let aromatic = aromatic_bonds(m);
    let mut spent = 0;
    search(m, &colour, &aromatic, a, b, &mut spent)
}

fn search(m: &Molecule, colour: &Classes, aromatic: &[bool], a: usize, b: usize, spent: &mut usize) -> Same {
    if a == b {
        return Same::Proven;
    }
    if colour.of_atom[a] != colour.of_atom[b] {
        return Same::No;
    }
    let n = m.atom_count();
    // El orden de asignación: desde `a` hacia fuera, y lo que quede detrás.
    // Empezar por el entorno del átomo que se quiere demostrar es lo que hace
    // que la vuelta atrás se corte pronto.
    let mut order = Vec::with_capacity(n);
    let mut queued = vec![false; n];
    order.push(a);
    queued[a] = true;
    let mut head = 0;
    while head < order.len() {
        let atom = order[head];
        head += 1;
        for neighbor in m.neighbors(atom) {
            if !queued[neighbor.atom] {
                queued[neighbor.atom] = true;
                order.push(neighbor.atom);
            }
        }
        if head == order.len() {
            // Otro componente: se sigue por el primero que quede.
            if let Some(next) = (0..n).find(|atom| !queued[*atom]) {
                queued[next] = true;
                order.push(next);
            }
        }
    }
    let mut mapping = vec![usize::MAX; n];
    let mut taken = vec![false; n];
    mapping[a] = b;
    taken[b] = true;
    match assign(m, colour, aromatic, &order, 1, &mut mapping, &mut taken, spent) {
        Some(true) => Same::Proven,
        Some(false) => Same::No,
        None => Same::Unknown,
    }
}

/// Asigna el átomo `order[step]`. `Some(true)` si se completó una biyección,
/// `Some(false)` si no hay ninguna, `None` si se acabó el presupuesto.
#[allow(clippy::too_many_arguments)]
fn assign(
    m: &Molecule,
    colour: &Classes,
    aromatic: &[bool],
    order: &[usize],
    step: usize,
    mapping: &mut Vec<usize>,
    taken: &mut Vec<bool>,
    spent: &mut usize,
) -> Option<bool> {
    if step == order.len() {
        return Some(true);
    }
    let atom = order[step];
    let mut exhausted = true;
    for candidate in 0..m.atom_count() {
        if taken[candidate] || colour.of_atom[candidate] != colour.of_atom[atom] {
            continue;
        }
        *spent += 1;
        if *spent > SEARCH {
            return None;
        }
        if !consistent(m, aromatic, mapping, atom, candidate) {
            continue;
        }
        mapping[atom] = candidate;
        taken[candidate] = true;
        match assign(m, colour, aromatic, order, step + 1, mapping, taken, spent) {
            Some(true) => return Some(true),
            None => exhausted = false,
            Some(false) => {}
        }
        mapping[atom] = usize::MAX;
        taken[candidate] = false;
    }
    if exhausted {
        Some(false)
    } else {
        None
    }
}

/// Si poner `candidate` donde va `atom` respeta todo lo ya asignado: mismos
/// enlaces con los mismos vecinos, con el mismo orden, y ninguno de más.
fn consistent(m: &Molecule, aromatic: &[bool], mapping: &[usize], atom: usize, candidate: usize) -> bool {
    if m.degree(atom) != m.degree(candidate) {
        return false;
    }
    let link = |from: usize, to: usize| -> Option<i32> {
        m.neighbors(from).iter().find(|n| n.atom == to).map(|n| {
            // Un enlace aromático no es ni sencillo ni doble: la forma de
            // Kekulé no puede romper una simetría que la molécula tiene.
            if aromatic[n.bond] {
                0
            } else {
                m.bonds()[n.bond].order
            }
        })
    };
    for (other, image) in mapping.iter().enumerate() {
        if *image == usize::MAX {
            continue;
        }
        if link(atom, other) != link(candidate, *image) {
            return false;
        }
    }
    true
}

/// Las órbitas de todos los átomos.
pub fn orbits(m: &Molecule) -> Orbits {
    let colour = classes(m);
    let aromatic = aromatic_bonds(m);
    let n = m.atom_count();
    let mut of_atom = vec![usize::MAX; n];
    let mut undecided = Vec::new();
    let mut spent = 0;
    let mut count = 0;
    // Representantes por órbita, para no comparar todos contra todos: basta
    // comparar cada átomo con el primero de cada órbita de su misma clase.
    let mut leaders: Vec<usize> = Vec::new();
    for atom in 0..n {
        let mut found = None;
        for leader in &leaders {
            if colour.of_atom[*leader] != colour.of_atom[atom] {
                continue;
            }
            match search(m, &colour, &aromatic, *leader, atom, &mut spent) {
                Same::Proven => {
                    found = Some(of_atom[*leader]);
                    break;
                }
                Same::No => {}
                Same::Unknown => {
                    // No se pudo demostrar ni descartar: se deja en su propia
                    // órbita y se dice. Juntarlos sería afirmar lo que no se
                    // sabe; separarlos, negarlo: lo único honesto es anotarlo.
                    undecided.push((*leader, atom));
                }
            }
        }
        match found {
            Some(orbit) => of_atom[atom] = orbit,
            None => {
                of_atom[atom] = count;
                leaders.push(atom);
                count += 1;
            }
        }
    }
    Orbits { of_atom, count, undecided }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::examples::drawn;
    use crate::examples::*;
    use crate::graph::{Atom, Bond, Molecule, Policy};

    fn how_many_classes(m: &Molecule) -> usize {
        classes(m).count
    }

    /// Los tamaños de las clases, de menor a mayor.
    fn sizes(m: &Molecule) -> Vec<usize> {
        let mut sizes: Vec<usize> = classes(m).orbits().iter().map(Vec::len).collect();
        sizes.sort_unstable();
        sizes
    }

    #[test]
    fn a_symmetric_ring_has_a_single_class() {
        assert_eq!(how_many_classes(&benzene()), 1, "los seis carbonos del benceno");
        assert_eq!(how_many_classes(&cubane()), 1, "los ocho del cubano");
        assert_eq!(how_many_classes(&ring(5)), 1);
    }

    #[test]
    fn the_classes_are_the_ones_a_chemist_counts() {
        // Naftaleno: alfa, beta y los dos de la fusión.
        assert_eq!(sizes(&naphthalene()), vec![2, 4, 4]);
        // Antraceno: alfa, beta, los dos meso y los cuatro de fusión.
        assert_eq!(sizes(&anthracene()), vec![2, 4, 4, 4]);
        // Adamantano: cuatro CH y seis CH₂.
        assert_eq!(sizes(&adamantane()), vec![4, 6]);
        // Norbornano: el puente, los dos cabeza de puente y los cuatro del
        // resto.
        assert_eq!(sizes(&norbornane()), vec![1, 2, 4]);
        // Bifenilo: dos ipso, dos para, cuatro orto y cuatro meta.
        assert_eq!(sizes(&biphenyl()), vec![2, 2, 4, 4]);
        // Fenantreno, que no es tan simétrico: siete parejas.
        assert_eq!(sizes(&phenanthrene()), vec![2; 7]);
        // Pireno y coroneno, por lo grandes.
        assert_eq!(sizes(&pyrene()), vec![2, 2, 4, 4, 4]);
        assert_eq!(sizes(&coronene()), vec![6, 6, 12]);
    }

    #[test]
    fn a_substituent_breaks_the_ring_into_ortho_meta_and_para() {
        // Tolueno, sin hidrógenos: el metilo, el ipso, dos orto, dos meta y
        // el para.
        let m = skeleton(7, &[(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 1), (1, 7)]);
        let classes = classes(&m);
        assert_eq!(classes.count, 5, "metilo, ipso, orto, meta, para");
        let ipso = m.index_of(1).expect("el ipso");
        let methyl = m.index_of(7).expect("el metilo");
        let para = m.index_of(4).expect("el para");
        assert!(!classes.same(ipso, methyl));
        assert_eq!(classes.size_of(para), 1, "sólo hay un para");
        assert_eq!(classes.size_of(m.index_of(2).expect("un orto")), 2);
        assert_eq!(classes.size_of(m.index_of(3).expect("un meta")), 2);
    }

    #[test]
    fn the_element_and_the_charge_tell_atoms_apart() {
        // Piridina: el nitrógeno, los dos alfa, los dos beta y el gamma.
        let atoms: Vec<Atom> =
            (1..=6).map(|i| Atom::new(i, if i == 1 { "N" } else { "C" }.to_owned())).collect();
        let bonds: Vec<Bond> = (0..6).map(|i| Bond::new(100 + i, i + 1, (i + 1) % 6 + 1, 1)).collect();
        let m = Molecule::new(atoms, bonds, Policy::Covalent);
        assert_eq!(sizes(&m), vec![1, 1, 2, 2]);
    }

    #[test]
    fn the_bond_orders_count_too() {
        // Ciclohexeno: el doble enlace parte el anillo en tres clases.
        let atoms: Vec<Atom> = (1..=6).map(|i| Atom::new(i, "C".to_owned())).collect();
        let bonds: Vec<Bond> =
            (0..6).map(|i| Bond::new(100 + i, i + 1, (i + 1) % 6 + 1, if i == 0 { 2 } else { 1 })).collect();
        let m = Molecule::new(atoms, bonds, Policy::Covalent);
        assert_eq!(sizes(&m), vec![2, 2, 2]);
        let classes = classes(&m);
        let kinds = equivalent_bonds(&m, &classes);
        let mut distinct = kinds.clone();
        distinct.sort_unstable();
        distinct.dedup();
        // El doble, los dos contiguos, los dos siguientes y el de enfrente:
        // cuatro clases de enlace, no tres.
        assert_eq!(distinct.len(), 4, "el doble, los contiguos, los siguientes y el de enfrente");
    }

    #[test]
    fn the_kekule_form_does_not_break_the_symmetry() {
        // Benceno escrito con dobles alternados: una sola clase, no seis.
        let benzene =
            drawn(&[("C", 1, 0); 6], &[(1, 2, 2), (2, 3, 1), (3, 4, 2), (4, 5, 1), (5, 6, 2), (6, 1, 1)]);
        assert_eq!(how_many_classes(&benzene), 1, "los seis carbonos son el mismo carbono");
        // Fenol: ipso, orto, meta, para y el oxígeno.
        let phenol = drawn(
            &[("C", 0, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("O", 1, 0)],
            &[(1, 2, 2), (2, 3, 1), (3, 4, 2), (4, 5, 1), (5, 6, 2), (6, 1, 1), (1, 7, 1)],
        );
        assert_eq!(sizes(&phenol), vec![1, 1, 1, 2, 2], "ipso, para, oxígeno, orto y meta");
    }

    #[test]
    fn two_pieces_do_not_mix() {
        let m = two_pieces();
        let classes = classes(&m);
        assert!(classes.count >= 2, "cada pieza tiene lo suyo");
        assert_eq!(classes.of_atom.len(), m.atom_count());
    }
}

#[cfg(test)]
mod exact {
    use super::*;
    use crate::examples::{self, drawn};

    /// Lo que el refinamiento dice y lo que se demuestra, lado a lado.
    fn both(m: &Molecule) -> (usize, usize, bool) {
        let refined = classes(m).count;
        let proven = orbits(m);
        (refined, proven.count, proven.complete())
    }

    /// En las moléculas de siempre, el refinamiento acierta: lo que junta se
    /// demuestra. Esto no es una formalidad —es lo que convierte «pueden ser
    /// equivalentes» en «lo son»—.
    #[test]
    fn on_ordinary_molecules_refinement_is_right_and_now_it_is_proven() {
        let cases: Vec<(&str, Molecule, usize)> = vec![
            ("metano", examples::chain(&["C"]), 1),
            ("etano", examples::chain(&["C", "C"]), 1),
            ("propano", examples::chain(&["C", "C", "C"]), 2),
            ("butano", examples::chain(&["C", "C", "C", "C"]), 2),
            (
                "neopentano",
                drawn(
                    &[("C", 0, 0), ("C", 3, 0), ("C", 3, 0), ("C", 3, 0), ("C", 3, 0)],
                    &[(1, 2, 1), (1, 3, 1), (1, 4, 1), (1, 5, 1)],
                ),
                2,
            ),
            ("ciclohexano", examples::ring(6), 1),
            ("benceno", examples::benzene(), 1),
            (
                "tolueno",
                drawn(
                    &[
                        ("C", 3, 0),
                        ("C", 0, 0),
                        ("C", 1, 0),
                        ("C", 1, 0),
                        ("C", 1, 0),
                        ("C", 1, 0),
                        ("C", 1, 0),
                    ],
                    &[(1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 5, 2), (5, 6, 1), (6, 7, 2), (7, 2, 1)],
                ),
                5,
            ),
            ("naftaleno", examples::fused(&[(0, 0), (1, 0)]), 3),
        ];
        for (name, m, expected) in cases {
            let (refined, proven, complete) = both(&m);
            assert_eq!(refined, expected, "{name}: clases por refinamiento");
            assert_eq!(proven, expected, "{name}: órbitas demostradas");
            assert!(complete, "{name}: quedó algo sin demostrar");
        }
    }

    /// Y aquí el refinamiento se equivoca, sin necesidad de grafos raros: una
    /// hoja con un ciclopropano y un ciclohexano. Todos los carbonos tienen
    /// grado dos, dos hidrógenos y el mismo entorno por muchas vueltas que se
    /// den, así que el refinamiento los mete en **una** clase. No son
    /// equivalentes —sus espectros no se parecen— y la búsqueda lo demuestra:
    /// dos órbitas.
    #[test]
    fn refinement_merges_what_no_automorphism_relates() {
        let m = drawn(
            &[
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0), // ciclopropano
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0), // ciclohexano
            ],
            &[
                (1, 2, 1),
                (2, 3, 1),
                (3, 1, 1),
                (4, 5, 1),
                (5, 6, 1),
                (6, 7, 1),
                (7, 8, 1),
                (8, 9, 1),
                (9, 4, 1),
            ],
        );
        assert_eq!(classes(&m).count, 1, "el refinamiento los junta todos");
        let proven = orbits(&m);
        assert_eq!(proven.count, 2, "y no son lo mismo: {:?}", proven.groups());
        assert!(proven.complete(), "está demostrado, no supuesto");
        assert_eq!(maps_onto(&m, 0, 1), Same::Proven, "dos carbonos del ciclopropano, sí");
        assert_eq!(maps_onto(&m, 0, 3), Same::No, "uno de cada anillo, no");
    }

    /// Un isótopo rompe la simetría, y eso tiene que notarse: el carbono
    /// marcado de un etano ya no es el otro.
    #[test]
    fn an_isotope_breaks_the_symmetry() {
        let plain = examples::chain(&["C", "C"]);
        assert_eq!(orbits(&plain).count, 1);
        let mut atoms = plain.atoms().to_vec();
        atoms[0].isotope = Some(13);
        let m = Molecule::new(atoms, plain.bonds().to_vec(), crate::graph::Policy::Covalent);
        assert_eq!(orbits(&m).count, 2, "el 13C no es el 12C");
        assert_eq!(maps_onto(&m, 0, 1), Same::No);
    }

    /// Las dos formas de Kekulé del benceno describen la misma molécula: los
    /// seis carbonos son equivalentes aunque los órdenes alternen.
    #[test]
    fn a_kekule_drawing_does_not_break_a_symmetry_the_molecule_has() {
        let m = examples::benzene();
        let proven = orbits(&m);
        assert_eq!(proven.count, 1, "los seis son el mismo carbono");
        assert!(proven.complete());
    }

    /// Estructuras muy simétricas: cubano y adamantano. Son las que ponen a
    /// prueba la búsqueda, y tienen que salir sin agotar el presupuesto.
    #[test]
    fn cages_are_decided_without_running_out_of_budget() {
        // Cubano: ocho carbonos, todos equivalentes.
        let cube = drawn(
            &[
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0),
            ],
            &[
                (1, 2, 1),
                (2, 3, 1),
                (3, 4, 1),
                (4, 1, 1),
                (5, 6, 1),
                (6, 7, 1),
                (7, 8, 1),
                (8, 5, 1),
                (1, 5, 1),
                (2, 6, 1),
                (3, 7, 1),
                (4, 8, 1),
            ],
        );
        let proven = orbits(&cube);
        assert_eq!(proven.count, 1, "los ocho carbonos del cubano son el mismo");
        assert!(proven.complete());

        // Adamantano: cuatro CH de cabeza de puente y seis CH2, cada uno
        // puente entre dos cabezas. Las seis parejas posibles, una por CH2.
        let adamantane = drawn(
            &[
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 1, 0), // cabezas de puente
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0), // puentes
            ],
            &[
                (5, 1, 1),
                (5, 2, 1),
                (6, 1, 1),
                (6, 3, 1),
                (7, 1, 1),
                (7, 4, 1),
                (8, 2, 1),
                (8, 3, 1),
                (9, 2, 1),
                (9, 4, 1),
                (10, 3, 1),
                (10, 4, 1),
            ],
        );
        let proven = orbits(&adamantane);
        assert!(proven.complete(), "el adamantano se decide");
        assert_eq!(proven.count, 2, "cuatro CH y seis CH2: {:?}", proven.groups());
    }

    /// Un macrociclo repetitivo y un espiro: lo que de verdad pone a prueba la
    /// búsqueda. Tienen que decidirse, y sin agotar el presupuesto.
    #[test]
    fn a_crown_ether_and_a_spiro_are_decided() {
        let crown = drawn(
            &[
                ("O", 0, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("O", 0, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("O", 0, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("O", 0, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("O", 0, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("O", 0, 0),
                ("C", 2, 0),
                ("C", 2, 0),
            ],
            &[
                (1, 2, 1),
                (2, 3, 1),
                (3, 4, 1),
                (4, 5, 1),
                (5, 6, 1),
                (6, 7, 1),
                (7, 8, 1),
                (8, 9, 1),
                (9, 10, 1),
                (10, 11, 1),
                (11, 12, 1),
                (12, 13, 1),
                (13, 14, 1),
                (14, 15, 1),
                (15, 16, 1),
                (16, 17, 1),
                (17, 18, 1),
                (18, 1, 1),
            ],
        );
        let proven = orbits(&crown);
        assert!(proven.complete(), "la 18-corona-6 se decide");
        assert_eq!(proven.count, 2, "un oxígeno y un CH2: {:?}", proven.groups().len());

        let spiro = drawn(
            &[
                ("C", 0, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
                ("C", 2, 0),
            ],
            &[
                (1, 2, 1),
                (2, 3, 1),
                (3, 4, 1),
                (4, 5, 1),
                (5, 1, 1),
                (1, 6, 1),
                (6, 7, 1),
                (7, 8, 1),
                (8, 9, 1),
                (9, 10, 1),
                (10, 1, 1),
            ],
        );
        let proven = orbits(&spiro);
        assert!(proven.complete(), "el espiro se decide");
        // El carbono espiránico; en el anillo de cinco, la pareja α y la
        // pareja β; en el de seis, la pareja α, la pareja β y el γ, que está
        // solo. Seis clases.
        assert_eq!(proven.count, 6, "{:?}", proven.groups());
    }
}
