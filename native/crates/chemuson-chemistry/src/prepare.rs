//! Preparación de un grafo antes de pedir un cálculo.
//!
//! Todo se hace sobre copias: el documento no cambia por exportarlo.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use chemuson_document::stereo::atoms_with_own_wedge;
use chemuson_document::{Atom, AtomId, Bond, BondId, BondStereo, BondStyle, MolGraph};
use chemuson_geometry::{count_crossings, segments_cross, CrossingRule};
use serde_json::{json, Value};

/// Petición con el grafo. RDKit usa la Y hacia arriba y el lienzo hacia abajo.
pub fn payload(graph: &MolGraph, mode: &str) -> Value {
    // Una proyección dice la configuración con su convenio de dibujo, no con
    // cuñas. Si la hay, va con profundidad para que el motor la lea de la
    // geometría; si no, el dibujo es plano, como siempre.
    let lifted = chemuson_document::haworth::spatial(graph);
    let atoms: Vec<Value> = graph
        .atoms()
        .map(|atom| {
            let (x, y, z) = lifted.get(&atom.id).copied().unwrap_or((atom.x, atom.y, 0.0));
            json!({
                "id": atom.id,
                "element": atom.element,
                "x": x,
                "y": flipped(y),
                "z": z,
                "formal_charge": atom.charge,
                "isotope": atom.isotope,
                "radical_electrons": atom.radical_electrons,
                "stereo_cip": atom.stereo_cip,
                "stereo_axial": atom.stereo_axial,
                "stereo_helical": atom.stereo_helical,
                "stereo_si_re": atom.stereo_si_re,
                // Un heteroátomo de un anillo marcado aromático es ambiguo
                // para RDKit: un nitrógeno de pirrol aporta dos electrones y
                // lleva un hidrógeno, y uno de piridina ni lo uno ni lo otro.
                // Sin ese dato no puede kekulizar el anillo y se queda sin
                // molécula. El documento sí lo sabe, así que se lo decimos.
                "hydrogens": declared_hydrogens(graph, atom).or_else(|| ambiguous_hydrogens(graph, atom)),
            })
        })
        .collect();
    // El brazo horizontal de una Fischer viene hacia quien mira: es una cuña que sale del centro.
    let fischer = chemuson_document::fischer::centres(graph);
    let spelled = spelled(graph);
    let bonds: Vec<Value> = graph
        .bonds()
        .map(|bond| spelled.get(&bond.id).unwrap_or(bond))
        .filter(|bond| bond.style.is_structural() || !is_weak(graph, bond))
        .map(|bond| {
            let arm =
                |from: AtomId| fischer.get(&from).is_some_and(|chain| !chain.contains(&bond.other(from)));
            let mut bond = bond.clone();
            if !bond.style.is_structural() {
                // Une, pero no es covalente: ni el ligando ni el metal pierden un hidrógeno por él.
                bond.style = BondStyle::Coordination;
                bond.order = 1;
                let giver = if is_metal(graph, bond.a1_id) { bond.a2_id } else { bond.a1_id };
                bond.donor_atom_id = Some(giver);
            }
            if halide(graph, &bond) {
                (bond.style, bond.donor_atom_id) = (BondStyle::Plain, None);
            }
            if let Some(from) = [bond.a1_id, bond.a2_id].into_iter().find(|end| arm(*end)) {
                crate::redraw::set_wedge(&mut bond, Some((from, BondStereo::Up)));
            }
            json!({
                "id": bond.id,
                "a1_id": bond.a1_id,
                "a2_id": bond.a2_id,
                "order": bond.order,
                "is_aromatic": bond.is_aromatic,
                "style": bond.style,
                "stereo": bond.stereo,
                "donor_atom_id": bond.donor_atom_id,
                "stereo_ez": bond.stereo_ez,
                "ez_from_drawing": bond.ez_from_drawing,
                "stereo_axial": bond.stereo_axial,
                "stereo_endo_exo": bond.stereo_endo_exo,
                "stereo_helical": bond.stereo_helical,
            })
        })
        .collect();
    json!({"mode": mode, "chain": [], "atoms": atoms, "bonds": bonds})
}

/// Los enlaces marcados como aromáticos, con el orden que les encuentra la percepción. RDKit también sabe
/// repartirlos, pero no ve el triple de un arino ni la valencia de una λ⁵-fosfinina: lo que se le pide tiene
/// que ser la misma molécula que se nombra. Los que no tienen reparto van marcados, y él dirá.
fn spelled(graph: &MolGraph) -> BTreeMap<BondId, Bond> {
    if !graph.bonds().any(|bond| bond.is_aromatic && bond.order == 1) {
        return BTreeMap::new();
    }
    let m = chemuson_document::perception::structural(graph);
    let read = (0..m.bond_count()).filter_map(|at| {
        let bond = graph.bond(m.bond_id(at)).filter(|bond| bond.is_aromatic && bond.order == 1)?;
        let known = m.kekule().derived[at];
        known.then(|| (bond.id, Bond { order: m.order(at), is_aromatic: false, ..bond.clone() }))
    });
    read.collect()
}

/// Una interacción entre no metales es un puente de hidrógeno y no une nada: contándola, dos aguas
/// con el suyo eran agua oxigenada. Tampoco une el ion alcalino que aloja un éter corona. Hacia los demás
/// metales, en cambio, la línea de puntos es la manera de siempre de dibujar un ligando, y sin ella un
/// complejo guardado se deshacía en sus piezas.
fn is_weak(graph: &MolGraph, bond: &Bond) -> bool {
    const HOSTED: [&str; 12] = ["Li", "Na", "K", "Rb", "Cs", "Fr", "Be", "Mg", "Ca", "Sr", "Ba", "Ra"];
    let ends = [bond.a1_id, bond.a2_id];
    let hosted = |id: AtomId| graph.atom(id).is_some_and(|atom| HOSTED.contains(&&*atom.element));
    ends.into_iter().any(hosted) || !ends.into_iter().any(|id| is_metal(graph, id))
}

/// Un «Cl» solo unido a un metal, con puntos o con flecha, es un cloruro: la hoja no le pone hidrógeno, y como
/// donante neutro RDKit lo leería como cloruro de hidrógeno. Si une dos metales, cuenta así con el primero.
fn halide(graph: &MolGraph, bond: &Bond) -> bool {
    let joins = |bond: &Bond, id: AtomId| {
        is_metal(graph, bond.other(id)) && (bond.style.is_structural() || !is_weak(graph, bond))
    };
    bond.style == BondStyle::Coordination
        && [bond.a1_id, bond.a2_id].into_iter().any(|id| {
            let alone = graph.atom(id).is_some_and(|atom| {
                chemuson_document::elements::is_halogen(&atom.element) && atom.charge == 0
            });
            let first = graph.bonds_of(id).filter(|one| joins(one, id)).map(|one| one.id).min();
            alone
                && graph.bond_order_sum(id) == 0.0
                && graph.total_hydrogens(id) == 0
                && first == Some(bond.id)
        })
}

fn is_metal(graph: &MolGraph, id: AtomId) -> bool {
    const NONMETALS: [&str; 24] = [
        "H", "B", "C", "N", "O", "F", "Si", "P", "S", "Cl", "Ge", "As", "Se", "Br", "Sb", "Te", "I", "At",
        "He", "Ne", "Ar", "Kr", "Xe", "Rn",
    ];
    let element = graph.atom(id).map_or("", |atom| &*atom.element);
    chemuson_document::elements::is_element(element) && !NONMETALS.contains(&element)
}

/// Los hidrógenos que alguien ha fijado —el archivo de entrada, o la ficha del átomo—, o nada
/// si los deduce cada cual. Hay que decírselos a RDKit: sus reglas de valencia le pondrían dos
/// a un `[Cl+]` y ninguno a un `C[PH2]=O`.
///
/// Las etiquetas de grupo (`OH`, `NH2`) no cuentan: dicen cuántos caben como mucho. Un radical
/// declarado sí: lo que le falta para la valencia son electrones sueltos, y no hidrógenos.
pub(crate) fn declared_hydrogens(graph: &MolGraph, atom: &Atom) -> Option<i32> {
    let stated = atom.group_h_cap.is_none()
        && (atom.explicit_h.is_some() || atom.no_implicit || atom.radical_electrons > 0);
    stated.then(|| graph.total_hydrogens(atom.id))
}

/// Hidrógenos de un heteroátomo aromático, o nada si no hace falta decirlo.
fn ambiguous_hydrogens(graph: &MolGraph, atom: &Atom) -> Option<i32> {
    const AMBIGUOUS: [&str; 8] = ["N", "P", "As", "O", "S", "Se", "Te", "B"];
    let aromatic = graph.bonds_of(atom.id).any(|bond| bond.is_aromatic && bond.style.affects_valence());
    // Y también los que llevan carga: un carbono de tropilio tiene su
    // hidrógeno aunque la valencia aromática diga que no le cabe.
    if !aromatic || !(AMBIGUOUS.contains(&&*atom.element) || atom.charge != 0) {
        return None;
    }
    Some(graph.implicit_hydrogens(atom.id) + graph.assigned_hydrogens(atom.id))
}

pub(crate) fn flipped(y: f64) -> f64 {
    if y == 0.0 {
        0.0
    } else {
        -y
    }
}

fn priority(bond: &Bond) -> i32 {
    if bond.is_aromatic {
        return 50;
    }
    let style = if bond.style == BondStyle::Coordination { 5 } else { 0 };
    bond.order * 10 + style + bond.display_order.unwrap_or(0)
}

/// Un enlace por pareja de átomos: el más informativo si hay varios.
pub(crate) fn unique_bonds(graph: &MolGraph) -> Vec<&Bond> {
    let mut order: Vec<(AtomId, AtomId)> = Vec::new();
    let mut unique: HashMap<(AtomId, AtomId), &Bond> = HashMap::new();
    for bond in graph.bonds().filter(|bond| bond.style.is_structural()) {
        let pair = (bond.a1_id.min(bond.a2_id), bond.a1_id.max(bond.a2_id));
        match unique.get(&pair) {
            None => {
                order.push(pair);
                unique.insert(pair, bond);
            }
            Some(existing) if priority(bond) > priority(existing) => {
                unique.insert(pair, bond);
            }
            Some(_) => {}
        }
    }
    order.iter().map(|pair| unique[pair]).collect()
}

pub(crate) fn has_repeated_bonds(graph: &MolGraph) -> bool {
    graph.bonds().filter(|bond| bond.style.is_structural()).count() != unique_bonds(graph).len()
}

pub(crate) fn median_bond_length(graph: &MolGraph) -> Option<f64> {
    let mut lengths: Vec<f64> = graph
        .bonds()
        .filter(|bond| bond.style.is_structural())
        .filter_map(|bond| {
            let (a, b) = (graph.atom(bond.a1_id)?, graph.atom(bond.a2_id)?);
            Some((b.x - a.x).hypot(b.y - a.y))
        })
        .filter(|length| *length > 1e-6)
        .collect();
    if lengths.is_empty() {
        return None;
    }
    lengths.sort_by(f64::total_cmp);
    let middle = lengths.len() / 2;
    Some(if lengths.len() % 2 == 1 { lengths[middle] } else { (lengths[middle - 1] + lengths[middle]) * 0.5 })
}

pub(crate) fn moved(graph: &MolGraph, place: impl Fn(&Atom) -> (f64, f64)) -> MolGraph {
    let mut result = graph.clone();
    for atom in graph.atoms() {
        let (x, y) = place(atom);
        result.put_atom(Atom { x, y, ..atom.clone() });
    }
    result
}

/// Copia con la longitud de enlace habitual de los archivos MOL.
pub(crate) fn scaled_for_mol(graph: &MolGraph) -> MolGraph {
    match median_bond_length(graph) {
        Some(median) => {
            let scale = 1.5 / median;
            moved(graph, |atom| (atom.x * scale, atom.y * scale))
        }
        None => graph.clone(),
    }
}

/// Lleva la longitud media de enlace a `target`.
pub fn scale_to(graph: &MolGraph, target: f64) -> MolGraph {
    let lengths = bond_lengths(graph);
    let mean = lengths.iter().sum::<f64>() / lengths.len().max(1) as f64;
    if mean <= 0.0 {
        return graph.clone();
    }
    scaled(graph, target / mean)
}

pub fn bond_lengths(graph: &MolGraph) -> Vec<f64> {
    let length = |bond: &Bond| {
        let (a, b) = (graph.atom(bond.a1_id)?, graph.atom(bond.a2_id)?);
        Some((b.x - a.x).hypot(b.y - a.y))
    };
    graph.bonds().filter_map(length).collect()
}

pub fn scaled(graph: &MolGraph, factor: f64) -> MolGraph {
    moved(graph, |atom| (atom.x * factor, atom.y * factor))
}

/// Grafo para SMILES e InChI: sin átomos superpuestos ni abreviaturas.
pub fn for_line_notation(graph: &MolGraph) -> MolGraph {
    let mut graph = crate::abbreviations::expand(&merge_overlapping(graph));
    adducts(&mut graph);
    graph
}

/// Los aductos del grupo del boro, con las cargas separadas: `[NH3+][BH3-]`, `CC[O+](CC)[B-](F)(F)F`.
/// Es la misma molécula que N→B, y la única manera de escribirla que RDKit admite: con la flecha,
/// o le quita un hidrógeno al boro o no la lee.
fn adducts(graph: &mut MolGraph) {
    let donor = |bond: &Bond| bond.donor_atom_id.unwrap_or(bond.a1_id);
    let given: Vec<Bond> = graph.bonds().filter(|b| b.style == BondStyle::Coordination).cloned().collect();
    let accepts = |id: AtomId| given.iter().filter(|b| b.touches(id) && donor(b) != id).count() == 1;
    for bond in &given {
        let (from, to) = (donor(bond), bond.other(donor(bond)));
        let (Some(one), Some(two)) = (graph.atom(from).cloned(), graph.atom(to).cloned()) else { continue };
        if two.charge != 0 || !accepts(to) || !matches!(&*two.element, "B" | "Al" | "Ga" | "In") {
            continue;
        }
        // Los hidrógenos que enseña la hoja, antes de que las cargas los cambien.
        let (few, many) = (graph.total_hydrogens(from), graph.total_hydrogens(to));
        graph.put_atom(Atom { charge: one.charge + 1, explicit_h: Some(few), ..one });
        graph.put_atom(Atom { charge: -1, explicit_h: Some(many), ..two });
        graph.put_bond(Bond { style: BondStyle::Plain, order: 1, donor_atom_id: None, ..bond.clone() });
    }
}

// --- Átomos superpuestos ----------------------------------------------------

/// Si al escribir la estructura se fundirían átomos por estar uno encima de otro.
pub(crate) fn stacks(graph: &MolGraph) -> bool {
    merge_overlapping(graph).atoms().len() < graph.atoms().len()
}

/// Separa los átomos que un programa ha dibujado en el mismo punto, girando el extremo de cadena
/// alrededor de su vecino lo justo. Sólo para dibujos hechos aquí: si el dibujo es de una persona,
/// ponerlos juntos puede ser su manera de unirlos.
pub(crate) fn unstacked(graph: MolGraph) -> MolGraph {
    let mut graph = graph;
    let all = graph.atoms().len();
    for _ in 0..all {
        let merged = merge_overlapping(&graph);
        let kept: BTreeSet<AtomId> = merged.atoms().map(|atom| atom.id).collect();
        let Some(gone) = graph.atoms().find(|atom| !kept.contains(&atom.id)).cloned() else { break };
        let near = |id: AtomId| graph.atom(id).map(|atom| (atom.x - gone.x).hypot(atom.y - gone.y));
        let twin = graph
            .atoms()
            .filter(|atom| atom.id != gone.id && compatible(atom, &gone))
            .min_by(|a, b| near(a.id).unwrap_or(f64::MAX).total_cmp(&near(b.id).unwrap_or(f64::MAX)))
            .map(|atom| atom.id);
        let ends: Vec<AtomId> =
            [Some(gone.id), twin].into_iter().flatten().filter(|id| graph.degree(*id) == 1).collect();
        let turned = ends.into_iter().find_map(|id| {
            let (_, hub) = graph.neighbors(id).next()?;
            let atom = graph.atom(id)?;
            let (dx, dy) = (atom.x - hub.x, atom.y - hub.y);
            [12.0, -12.0, 24.0, -24.0, 36.0, -36.0].into_iter().find_map(|angle: f64| {
                let (sin, cos) = angle.to_radians().sin_cos();
                let mut trial = graph.clone();
                let (x, y) = (hub.x + dx * cos - dy * sin, hub.y + dx * sin + dy * cos);
                trial.put_atom(Atom { x, y, ..atom.clone() });
                let better = merge_overlapping(&trial).atoms().len() > kept.len();
                better.then_some(trial)
            })
        });
        let Some(turned) = turned else { break };
        graph = turned;
    }
    graph
}

fn compatible(a: &Atom, b: &Atom) -> bool {
    a.element == b.element
        && a.element != "H"
        && a.charge == b.charge
        && a.isotope == b.isotope
        && a.radical_electrons == b.radical_electrons
        && !a.is_coordination_center
        && !b.is_coordination_center
}

/// Valencia de un nodo fusionado; si no se conoce el elemento, no se fusiona.
fn valence_is_possible(atom: &Atom, bonds: &[&Bond]) -> bool {
    let limit = match (atom.element.as_str(), atom.charge) {
        ("B", 0) => 3,
        ("C" | "Si", 0) => 4,
        ("N", 0) => 3,
        ("O", 0) => 2,
        ("P", 0) => 5,
        ("S" | "Se", 0) => 6,
        ("F" | "Cl" | "Br" | "I", 0) => 1,
        ("N" | "P", 1) | ("B", -1) => 4,
        ("N", -1) => 2,
        ("O", 1) | ("C", 1 | -1) => 3,
        ("O" | "S", -1) => 1,
        ("S", 1) => 5,
        _ => return false,
    };
    let aromatic = bonds.iter().filter(|bond| bond.is_aromatic).count() as i32;
    let mut used =
        aromatic + bonds.iter().filter(|bond| !bond.is_aromatic).map(|bond| bond.order).sum::<i32>();
    if aromatic > 0 && atom.element == "C" {
        used += 1;
    }
    used + atom.radical_electrons <= limit
}

type Adjacency = BTreeMap<AtomId, BTreeSet<AtomId>>;
type Pair = (AtomId, AtomId);

/// Átomos del camino más corto entre dos, extremos incluidos.
fn path_length(adjacency: &Adjacency, start: AtomId, goal: AtomId) -> usize {
    let mut distance = BTreeMap::from([(start, 1usize)]);
    let mut queue = std::collections::VecDeque::from([start]);
    while let Some(node) = queue.pop_front() {
        if node == goal {
            return distance[&node];
        }
        for next in &adjacency[&node] {
            if !distance.contains_key(next) {
                distance.insert(*next, distance[&node] + 1);
                queue.push_back(*next);
            }
        }
    }
    0
}

/// ¿Es el dibujo la proyección de un esqueleto no plano? Lo indican enlaces que
/// se cruzan o anillos que comparten dos o más enlaces. Ahí la proximidad en el
/// papel no significa que los átomos coincidan.
fn is_projected(members: &[AtomId], points: &BTreeMap<AtomId, (f64, f64)>, adjacency: &Adjacency) -> bool {
    let index: HashMap<AtomId, usize> = members.iter().enumerate().map(|(i, id)| (*id, i)).collect();
    let mut edges: Vec<Pair> = Vec::new();
    for a in members {
        edges.extend(adjacency[a].iter().filter(|b| a < b).map(|b| (*a, *b)));
    }
    let places: Vec<_> = members.iter().map(|id| points[id]).collect();
    let segments: Vec<_> = edges.iter().map(|(a, b)| (index[a], index[b])).collect();
    if count_crossings(&places, &segments, CrossingRule::StrictSides, 1) > 0 {
        return true;
    }
    let neighbors: Vec<_> =
        members.iter().map(|id| (*id, adjacency[id].iter().copied().collect::<Vec<_>>())).collect();
    let mut rings: BTreeSet<BTreeSet<Pair>> = BTreeSet::new();
    for path in
        chemuson_core::Graph::from_neighbors(&neighbors).cycles_for_edges(&edges).into_iter().flatten()
    {
        if let Some(first) = path.first() {
            let next = path.iter().skip(1).chain([first]);
            rings.insert(path.iter().zip(next).map(|(a, b)| (*a.min(b), *a.max(b))).collect());
        }
    }
    let rings: Vec<_> = rings.into_iter().collect();
    rings
        .iter()
        .enumerate()
        .any(|(i, first)| rings[i + 1..].iter().any(|second| first.intersection(second).nth(1).is_some()))
}

fn root(parent: &BTreeMap<AtomId, AtomId>, mut atom: AtomId) -> AtomId {
    while parent[&atom] != atom {
        atom = parent[&atom];
    }
    atom
}

struct Merge<'a> {
    graph: &'a MolGraph,
    bonds: Vec<&'a Bond>,
    points: BTreeMap<AtomId, (f64, f64)>,
    adjacency: Adjacency,
    component: BTreeMap<AtomId, AtomId>,
    members: BTreeMap<AtomId, Vec<AtomId>>,
    parent: BTreeMap<AtomId, AtomId>,
    touched: BTreeSet<AtomId>,
}

impl<'a> Merge<'a> {
    /// Enlaces que quedan tras las fusiones de `mapping`, uno por pareja.
    fn collapsed(&self, mapping: &BTreeMap<AtomId, AtomId>) -> BTreeMap<Pair, &'a Bond> {
        let mut unique: BTreeMap<Pair, &'a Bond> = BTreeMap::new();
        for bond in &self.bonds {
            let (a, b) = (root(mapping, bond.a1_id), root(mapping, bond.a2_id));
            if a == b {
                continue;
            }
            let pair = (a.min(b), a.max(b));
            if unique.get(&pair).is_none_or(|existing| priority(bond) > priority(existing)) {
                unique.insert(pair, bond);
            }
        }
        unique
    }

    /// Contacto que no es una unión dibujada: copia superpuesta o cruces.
    fn overlaps_badly(&self, key: Pair, pairs: &[Pair]) -> bool {
        let partner: BTreeMap<AtomId, AtomId> =
            pairs.iter().flat_map(|(a, b)| [(*a, *b), (*b, *a)]).collect();
        let (first, second) = (&self.members[&key.0], &self.members[&key.1]);
        for one in [first, second] {
            if one.iter().all(|a| partner.contains_key(a))
                && one.iter().all(|a| {
                    self.adjacency[a].iter().all(|b| self.adjacency[&partner[a]].contains(&partner[b]))
                })
            {
                return true;
            }
        }
        let edges = |atoms: &[AtomId]| -> Vec<Pair> {
            atoms
                .iter()
                .flat_map(|a| self.adjacency[a].iter().filter(move |b| a <= b).map(move |b| (*a, *b)))
                .collect()
        };
        let others = edges(second);
        edges(first).iter().any(|(a, b)| {
            others.iter().any(|(c, d)| {
                // Los átomos emparejados comparten posición: sus enlaces no se cruzan.
                let shared = [partner.get(a), partner.get(b)].into_iter().flatten().any(|p| p == c || p == d);
                !shared
                    && segments_cross(
                        self.points[a],
                        self.points[b],
                        self.points[c],
                        self.points[d],
                        CrossingRule::StrictSides,
                    )
            })
        })
    }

    fn try_merge(&mut self, pairs: &[Pair]) {
        let mut trial = self.parent.clone();
        for (first, second) in pairs {
            let (keep, drop) = (root(&trial, *first), root(&trial, *second));
            if keep != drop {
                trial.insert(drop, keep);
            }
        }
        let roots: BTreeSet<AtomId> =
            pairs.iter().flat_map(|(a, b)| [root(&trial, *a), root(&trial, *b)]).collect();
        if pairs.first().is_some_and(|(a, b)| self.component[a] != self.component[b]) {
            // Un tercer fragmento no puede unir dos átomos próximos de otro.
            let mut origins = BTreeSet::new();
            for atom in self.points.keys() {
                let place = root(&trial, *atom);
                if roots.contains(&place) && !origins.insert((place, self.component[atom])) {
                    return;
                }
            }
        }
        let mut incident: BTreeMap<AtomId, Vec<&Bond>> = roots.iter().map(|id| (*id, Vec::new())).collect();
        for ((a, b), bond) in self.collapsed(&trial) {
            for id in [a, b] {
                if let Some(list) = incident.get_mut(&id) {
                    list.push(bond);
                }
            }
        }
        let possible = |(id, bonds): (&AtomId, &Vec<&Bond>)| {
            self.graph.atom(*id).is_some_and(|atom| valence_is_possible(atom, bonds))
        };
        if incident.iter().all(possible) {
            self.parent = trial;
            self.touched.extend(pairs.iter().flat_map(|(a, b)| [*a, *b]));
        }
    }
}

/// Une los átomos que se dibujaron uno encima de otro.
///
/// Un anillo o una unión de fragmentos puede verse cerrado aunque dos átomos
/// distintos ocupen el mismo punto. Cada fusión elimina un átomo, así que ante
/// la duda no se fusiona:
/// - dentro de una molécula, uno debe ser un extremo de cadena y el dibujo no
///   puede ser la proyección de un esqueleto puenteado;
/// - entre fragmentos, el contacto se acepta o rechaza en bloque;
/// - ningún nodo puede superar su valencia ni perder un R/S sin cuña propia.
pub fn merge_overlapping(graph: &MolGraph) -> MolGraph {
    if graph.atoms().len() < 2 {
        return graph.clone();
    }
    let threshold = (median_bond_length(graph).unwrap_or(40.0) * 0.15).min(6.0);
    let points: BTreeMap<AtomId, (f64, f64)> =
        graph.atoms().map(|atom| (atom.id, (atom.x, atom.y))).collect();
    let distance = |a: AtomId, b: AtomId| (points[&a].0 - points[&b].0).hypot(points[&a].1 - points[&b].1);
    let mut cells: HashMap<(i64, i64), Vec<AtomId>> = HashMap::new();
    let mut close: Vec<(f64, AtomId, AtomId)> = Vec::new();
    for atom in graph.atoms() {
        let cell = ((atom.x / threshold).floor() as i64, (atom.y / threshold).floor() as i64);
        for (dx, dy) in (-1..=1).flat_map(|dx| (-1..=1).map(move |dy| (dx, dy))) {
            for other in cells.get(&(cell.0 + dx, cell.1 + dy)).into_iter().flatten() {
                let gap = distance(*other, atom.id);
                if gap <= threshold && graph.atom(*other).is_some_and(|other| compatible(other, atom)) {
                    close.push((gap, *other, atom.id));
                }
            }
        }
        cells.entry(cell).or_default().push(atom.id);
    }
    if close.is_empty() {
        return graph.clone();
    }
    close.sort_by(|a, b| a.0.total_cmp(&b.0).then((a.1, a.2).cmp(&(b.1, b.2))));
    let bonds = unique_bonds(graph);
    let mut adjacency: Adjacency = points.keys().map(|id| (*id, BTreeSet::new())).collect();
    // Las abreviaturas ya expandidas apilan sus átomos en un punto: no son un
    // dibujo y su cercanía no significa nada.
    let mut excluded: BTreeSet<AtomId> = BTreeSet::new();
    for bond in &bonds {
        for (a, b) in [(bond.a1_id, bond.a2_id), (bond.a2_id, bond.a1_id)] {
            adjacency.entry(a).or_default().insert(b);
        }
        if distance(bond.a1_id, bond.a2_id) <= threshold {
            excluded.extend([bond.a1_id, bond.a2_id]);
        }
    }
    // Un R/S sin cuña propia no sobrevive a un cambio de sustituyentes.
    let owners = atoms_with_own_wedge(graph);
    excluded
        .extend(graph.atoms().filter(|a| a.stereo_cip.is_some() && !owners.contains(&a.id)).map(|a| a.id));
    let mut component: BTreeMap<AtomId, AtomId> = BTreeMap::new();
    let mut members: BTreeMap<AtomId, Vec<AtomId>> = BTreeMap::new();
    for start in points.keys() {
        if component.contains_key(start) {
            continue;
        }
        component.insert(*start, *start);
        let mut queue = vec![*start];
        let mut next = 0;
        while next < queue.len() {
            for neighbor in &adjacency[&queue[next]] {
                if !component.contains_key(neighbor) {
                    component.insert(*neighbor, *start);
                    queue.push(*neighbor);
                }
            }
            next += 1;
        }
        members.insert(*start, queue);
    }
    // Primero las uniones entre fragmentos y después los cierres de anillo.
    let mut groups: BTreeMap<(bool, Pair), Vec<Pair>> = BTreeMap::new();
    for (_, first, second) in close {
        if excluded.contains(&first) || excluded.contains(&second) {
            continue;
        }
        let (a, b) = (component[&first], component[&second]);
        let pairs = groups.entry((a == b, (a.min(b), a.max(b)))).or_default();
        let used = |atom: AtomId| pairs.iter().any(|(x, y)| *x == atom || *y == atom);
        // Entre fragmentos cada átomo se empareja sólo con el más cercano.
        if a == b || !(used(first) || used(second)) {
            pairs.push((first, second));
        }
    }
    let parent = points.keys().map(|id| (*id, *id)).collect();
    let mut merge =
        Merge { graph, bonds, points, adjacency, component, members, parent, touched: BTreeSet::new() };
    for ((same, key), pairs) in &groups {
        if !same {
            if !merge.overlaps_badly(*key, pairs) {
                merge.try_merge(pairs);
            }
            continue;
        }
        let projected = is_projected(&merge.members[&key.0], &merge.points, &merge.adjacency);
        for (first, second) in pairs {
            let ends = merge.adjacency[first].len().min(merge.adjacency[second].len()) == 1;
            if projected || !ends || merge.touched.contains(first) || merge.touched.contains(second) {
                continue;
            }
            // Tres enlaces entre ambos como mínimo: con menos no hay anillo.
            if path_length(&merge.adjacency, *first, *second) >= 4 {
                merge.try_merge(&[(*first, *second)]);
            }
        }
    }
    let mut kept: BTreeMap<AtomId, Vec<&Atom>> = BTreeMap::new();
    for atom in graph.atoms() {
        kept.entry(root(&merge.parent, atom.id)).or_default().push(atom);
    }
    if kept.len() == graph.atoms().len() {
        return graph.clone();
    }
    let mut result = MolGraph::new();
    let mut names: BTreeMap<AtomId, AtomId> = BTreeMap::new();
    for atoms in kept.values() {
        let rank = |atom: &&&Atom| {
            let informative = [atom.is_explicit, atom.explicit_h.is_some(), atom.group_h_cap.is_some()];
            (graph.degree(atom.id), informative, -atom.id)
        };
        if let Some(keep) = atoms.iter().max_by_key(rank) {
            names.extend(atoms.iter().map(|atom| (atom.id, keep.id)));
            result.put_atom((*keep).clone());
        }
    }
    let mut bonds: Vec<&Bond> = merge.collapsed(&merge.parent).into_values().collect();
    bonds.sort_by_key(|bond| bond.id);
    for bond in bonds {
        result.put_bond(Bond { a1_id: names[&bond.a1_id], a2_id: names[&bond.a2_id], ..bond.clone() });
    }
    result
}
