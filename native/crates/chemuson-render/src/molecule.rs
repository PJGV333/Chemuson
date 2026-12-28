//! Dibujo de la parte molecular: relaciona etiquetas, enlaces y anillos.

use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};

use chemuson_document::{Atom, AtomId, Bond, BondId, BondStereo, BondStyle, Document, MolGraph, Point};
use kurbo::{Affine, Shape};

use crate::bond::{self, Context, Neighbor};
use crate::junction;
use crate::label::{self, direction, Label};
use crate::scene::{Color, Node, ObjectRef, Paint, Prim};
use crate::style::DrawingStyle;

/// Datos derivados del documento, compartidos por todos los enlaces.
pub struct Layout<'a> {
    document: &'a Document,
    graph: &'a MolGraph,
    style: &'a DrawingStyle,
    labels: HashMap<AtomId, Label>,
    ring_bonds: HashSet<BondId>,
    centers: HashMap<BondId, Point>,
    circles: Vec<Vec<AtomId>>,
    circled: HashSet<BondId>,
    /// La caja de tinta de cada rótulo, ya colocada y calculada una sola vez.
    label_boxes: Vec<(AtomId, kurbo::Rect)>,
}

impl<'a> Layout<'a> {
    pub(crate) fn parts(&self) -> (&Document, &DrawingStyle, &HashMap<AtomId, Label>) {
        (self.document, self.style, &self.labels)
    }

    pub fn new(document: &'a Document, style: &'a DrawingStyle) -> Self {
        let graph = document.graph();
        let ring_bonds = graph.ring_bonds();
        let mut layout = Layout {
            document,
            graph,
            style,
            labels: HashMap::new(),
            centers: HashMap::new(),
            circles: Vec::new(),
            circled: HashSet::new(),
            ring_bonds,
            label_boxes: Vec::new(),
        };
        for atom in graph.atoms() {
            if let Some(label) = label::build(document, atom, style) {
                if let Some(box_of) = label.ink_box() {
                    layout.label_boxes.push((atom.id, box_of));
                }
                layout.labels.insert(atom.id, label);
            }
        }
        let mut by_ring: BTreeMap<i64, HashSet<AtomId>> = BTreeMap::new();
        for bond in graph.bonds() {
            if let Some(ring) = bond.ring_id {
                by_ring.entry(ring).or_default().extend([bond.a1_id, bond.a2_id]);
            }
        }
        for bond in graph.bonds() {
            if bond::drawn_order(bond) != 2 && bond.style != BondStyle::Flex {
                continue;
            }
            let cycle = layout.smallest_ring(bond);
            let atoms: Option<Vec<AtomId>> = cycle.or_else(|| {
                bond.ring_id.and_then(|ring| Some(by_ring.get(&ring)?.iter().copied().collect()))
            });
            if let Some(center) = atoms.and_then(|atoms| center_of(graph, &atoms)) {
                layout.centers.insert(bond.id, center);
            }
        }
        if document.settings().use_aromatic_circles {
            layout.find_circles();
        }
        layout
    }

    /// Anillo hacia el que mira un enlace; en un sistema fusionado se prefiere
    /// el de seis, y en un aromático sólo cuentan los aromáticos.
    fn smallest_ring(&self, bond: &Bond) -> Option<Vec<AtomId>> {
        if !self.ring_bonds.contains(&bond.id) {
            return None;
        }
        let mut path = vec![bond.a1_id];
        if self.path_of(&mut path, bond, 6) {
            return Some(path);
        }
        self.shortest_cycle(bond, 8)
    }

    fn usable(&self, bond: &Bond, other: &Bond) -> bool {
        other.id != bond.id && other.style.is_structural() && (!bond.is_aromatic || other.is_aromatic)
    }

    /// Completa un camino de `size` átomos desde el último hasta `a2`.
    fn path_of(&self, path: &mut Vec<AtomId>, bond: &Bond, size: usize) -> bool {
        let last = *path.last().expect("tiene inicio");
        for other in self.graph.bonds_of(last).filter(|other| self.usable(bond, other)) {
            let next = other.other(last);
            if next == bond.a2_id {
                if path.len() + 1 == size {
                    path.push(next);
                    return true;
                }
                continue;
            }
            if path.len() + 1 < size && !path.contains(&next) {
                path.push(next);
                if self.path_of(path, bond, size) {
                    return true;
                }
                path.pop();
            }
        }
        false
    }

    fn shortest_cycle(&self, bond: &Bond, limit: usize) -> Option<Vec<AtomId>> {
        let mut parent: HashMap<AtomId, AtomId> = HashMap::from([(bond.a1_id, bond.a1_id)]);
        let mut queue = VecDeque::from([(bond.a1_id, 1)]);
        while let Some((atom, size)) = queue.pop_front() {
            if size >= limit {
                break;
            }
            for other in self.graph.bonds_of(atom).filter(|other| self.usable(bond, other)) {
                let next = other.other(atom);
                if parent.contains_key(&next) {
                    continue;
                }
                parent.insert(next, atom);
                if next == bond.a2_id {
                    let mut ring = vec![next];
                    let mut at = next;
                    while at != bond.a1_id {
                        at = parent[&at];
                        ring.push(at);
                    }
                    return Some(ring);
                }
                queue.push_back((next, size + 1));
            }
        }
        None
    }

    /// Anillos aromáticos completos que se dibujan con un círculo. Se admiten
    /// hasta dos enlaces con cuña o trazo grueso de una proyección.
    fn find_circles(&mut self) {
        // Los anillos los da el motor de percepción. Antes se pedían con un
        // tope de ocho átomos, y un macrociclo aromático —un [18]anuleno, el
        // anillo de una porfirina— se quedaba sin círculo por tamaño.
        let photo = chemuson_document::perception::topology(self.graph);
        let mut seen: HashSet<Vec<AtomId>> = HashSet::new();
        let rings: Vec<Vec<AtomId>> = chemuson_cpe::cycles::smallest_per_bond(&photo)
            .into_iter()
            .flatten()
            .map(|ring| ring.atoms.iter().map(|atom| photo.atom_id(*atom)).collect::<Vec<AtomId>>())
            .filter(|ring| ring.len() >= 3)
            .filter(|ring| {
                let mut key = ring.clone();
                key.sort_unstable();
                seen.insert(key)
            })
            .collect();
        for ring in rings {
            let bonds: Option<Vec<&Bond>> = (0..ring.len())
                .map(|i| self.graph.bond_between(ring[i], ring[(i + 1) % ring.len()]))
                .collect();
            let Some(bonds) = bonds.filter(|bonds| bonds.len() >= 3) else { continue };
            let others: Vec<&&Bond> = bonds.iter().filter(|bond| !bond.is_aromatic).collect();
            let stylized =
                |bond: &&&Bond| matches!(bond.style, BondStyle::Wedge | BondStyle::Hashed | BondStyle::Bold);
            if others.len() <= 2 && others.len() < bonds.len() && others.iter().all(stylized) {
                self.circled.extend(bonds.iter().map(|bond| bond.id));
                self.circles.push(ring);
            }
        }
    }

    pub fn atom_opacity(&self, atom: &Atom) -> f64 {
        atom.opacity.unwrap_or(self.document.settings().canvas_opacity)
    }

    /// Nodos de un átomo: su esfera, su etiqueta y los H dibujados.
    pub fn atom_node(&self, atom: &Atom) -> Option<Node> {
        let mut prims = Vec::new();
        if atom.is_coordination_center && !atom.sphere_transparent {
            sphere(atom, self.style, &mut prims);
        }
        if self.document.settings().show_hydrogens {
            self.drawn_hydrogens(atom, &mut prims);
        }
        if let Some(label) = self.labels.get(&atom.id) {
            prims.extend(label.prims.iter().cloned());
        }
        (!prims.is_empty()).then(|| Node::new(ObjectRef::Atom(atom.id), 0.0, self.atom_opacity(atom), prims))
    }

    fn drawn_hydrogens(&self, atom: &Atom, prims: &mut Vec<Prim>) {
        if atom.element == "H" {
            return;
        }
        let count = self.graph.implicit_hydrogens(atom.id);
        if count <= 0 {
            return;
        }
        let lengths: Vec<f64> = self
            .graph
            .neighbors(atom.id)
            .map(|(_, other)| (other.x - atom.x).hypot(other.y - atom.y))
            .collect();
        let length = if lengths.is_empty() {
            self.document.settings().bond_length
        } else {
            lengths.iter().sum::<f64>() / lengths.len() as f64
        };
        let font = label::label_font(self.document, atom);
        let origin = Point::new(atom.x, atom.y);
        for angle in hydrogen_angles(self.graph, atom, count as usize) {
            let u = Point::new(angle.cos(), angle.sin());
            let center = Point::new(origin.x + u.x * length, origin.y + u.y * length);
            let ink = font.ink("H");
            let place = Affine::translate((center.x - ink.center().x, center.y - ink.center().y));
            prims.push(Prim::fill(place * font.outline("H"), Color::BLACK));
            let half = self.style.stroke / 2.0;
            let from = self.reach(atom.id, u, -half, half).map_or(0.0, |r| r + self.style.label_gap + half);
            let half_text =
                (ink.width() / 2.0 / u.x.abs().max(1e-6)).min(ink.height() / 2.0 / u.y.abs().max(1e-6));
            let to = (length - half_text - self.style.label_gap - half).max(from);
            let at = |t: f64| Point::new(origin.x + u.x * t, origin.y + u.y * t);
            prims.push(Prim::line(at(from), at(to), self.style.stroke, Color::BLACK));
        }
    }

    fn reach(&self, atom: AtomId, u: Point, low: f64, high: f64) -> Option<f64> {
        let node = self.graph.atom(atom)?;
        if node.is_coordination_center && !node.sphere_transparent {
            return Some(node.sphere_radius.unwrap_or(16.0).max(4.0));
        }
        self.labels.get(&atom)?.reach(Point::new(node.x, node.y), u, low, high)
    }

    /// Recorte por etiqueta de un trazo con extremo redondo.
    fn shrink(&self, bond: &Bond, atom: AtomId, u: Point, band: (f64, f64)) -> f64 {
        let gap = self.style.label_gap;
        let rounded = match bond.style {
            // Ni la cuña ni los trazos rectos tienen tope redondo que
            // compensar: terminan justo donde dice su geometría.
            BondStyle::Wedge | BondStyle::Plain | BondStyle::Bold => 0.0,
            _ => (band.1 - band.0).min(self.style.bond_width(bond)) / 2.0,
        };
        // El extremo ancho de una cuña no necesita dejar libre toda su banda.
        let ease = if bond.style == BondStyle::Wedge { 0.6 } else { 1.0 };
        self.reach(atom, u, band.0 * ease - gap * 0.5, band.1 * ease + gap * 0.5)
            .map_or(0.0, |reach| reach + gap + rounded)
    }

    fn bond_trim(&self, bond: &Bond, atom: AtomId) -> f64 {
        if matches!(bond.style, BondStyle::Wedge | BondStyle::Hashed | BondStyle::Coordination) {
            return 0.0;
        }
        let widest = self
            .graph
            .bonds_of(atom)
            .filter(|other| other.id != bond.id)
            .map(|other| self.style.bond_width(other))
            .fold(0.0, f64::max);
        let width = self.style.bond_width(bond);
        if widest <= 0.0 {
            0.0
        } else {
            ((width - widest) * 0.5).max(0.0)
        }
    }

    fn neighbors(&self, bond: &Bond, atom: AtomId, simple_only: bool) -> Vec<Neighbor> {
        let Some(anchor) = self.graph.atom(atom) else {
            return Vec::new();
        };
        self.graph
            .neighbors(atom)
            .filter(|(other, _)| other.id != bond.id)
            .filter(|(other, _)| !simple_only || matches!(other.style, BondStyle::Plain | BondStyle::Bold))
            .filter_map(|(other, far)| {
                let u = direction(anchor, far)?;
                let width = self.style.bond_width(other);
                let half = width / 2.0;
                let advance = self.shrink(other, atom, u, (-half, half)) + self.bond_trim(other, atom);
                let back = advance - half;
                Some(Neighbor { u, width, edge: Point::new(anchor.x + u.x * back, anchor.y + u.y * back) })
            })
            .collect()
    }

    /// Dobles enlaces a los que puede unirse la marca final de un rayado.
    fn hash_joins(&self, bond: &Bond, u: Point) -> (bool, bool) {
        let dots = |atom: AtomId| -> Vec<f64> {
            let Some(anchor) = self.graph.atom(atom) else {
                return Vec::new();
            };
            self.graph
                .neighbors(atom)
                .filter(|(other, _)| other.id != bond.id && other.shown_order() >= 2)
                .filter_map(|(_, far)| direction(anchor, far))
                .map(|v| v.x * u.x + v.y * u.y)
                .collect()
        };
        let (start, end) = (dots(bond.a1_id), dots(bond.a2_id));
        (
            !start.is_empty() && start.iter().all(|d| *d <= 0.5),
            !end.is_empty() && end.iter().all(|d| *d >= -0.5),
        )
    }

    /// Lado con más sustituyentes cuando no hay anillo que decida.
    fn offset_sign(&self, bond: &Bond, u: Point, middle: Point) -> f64 {
        let n = Point::new(-u.y, u.x);
        let score: f64 = [bond.a1_id, bond.a2_id]
            .into_iter()
            .flat_map(|atom| self.graph.neighbors(atom))
            .filter(|(other, _)| other.id != bond.id && (!bond.is_aromatic || other.is_aromatic))
            .map(|(_, far)| n.x * (far.x - middle.x) + n.y * (far.y - middle.y))
            .sum();
        let toward = if bond.is_aromatic { score >= 0.0 } else { score <= 0.0 };
        if toward {
            1.0
        } else {
            -1.0
        }
    }

    fn heavy_bonds(&self, atom: AtomId, except: BondId) -> impl Iterator<Item = &Bond> {
        self.graph
            .neighbors(atom)
            .filter(move |(bond, other)| {
                bond.id != except && bond.style != BondStyle::Coordination && other.element != "H"
            })
            .map(|(bond, _)| bond)
    }

    /// Un C=O o C=CH₂ con dos sustituyentes se dibuja centrado.
    fn is_centered(&self, bond: &Bond) -> bool {
        [(bond.a1_id, bond.a2_id), (bond.a2_id, bond.a1_id)].into_iter().any(|(center, terminal)| {
            let around: Vec<&Bond> = self.heavy_bonds(center, bond.id).collect();
            around.len() == 2
                && around.iter().all(|b| b.shown_order() == 1)
                && self.heavy_bonds(terminal, bond.id).next().is_none()
        })
    }

    pub fn context(&self, bond: &Bond) -> Option<Context> {
        let (a, b) = (self.graph.atom(bond.a1_id)?, self.graph.atom(bond.a2_id)?);
        let (from, to, u) = bond::endpoints(bond, a, b)?;
        let middle = Point::new((from.x + to.x) / 2.0, (from.y + to.y) / 2.0);
        let plain_double = bond.style == BondStyle::Plain && bond.shown_order() == 2 && !bond.is_aromatic;
        let mut context = Context {
            ring_center: self.centers.get(&bond.id).copied(),
            in_ring: self.ring_bonds.contains(&bond.id),
            offset_sign: self.offset_sign(bond, u, middle),
            aromatic_circle: self.circled.contains(&bond.id),
            // Con rótulo en los dos extremos no queda sitio para acortar la
            // segunda línea; con rótulo en uno solo, sí, y el acortamiento
            // de ese lado lo descuenta `bond::draw` con el recorte. Antes
            // bastaba un heteroátomo para dibujarla entera, y en un C=N de
            // un heterociclo salía casi tan larga como la principal.
            full_length: self.document.settings().show_carbons && self.document.settings().show_hydrogens,
            symmetric: plain_double && self.is_centered(bond),
            trim: (self.bond_trim(bond, bond.a1_id), self.bond_trim(bond, bond.a2_id)),
            ..Context::default()
        };
        let side = bond
            .pi_offset_sign
            .map(f64::from)
            .unwrap_or_else(|| bond::automatic_side(u, middle, &context, bond.is_aromatic));
        let (low, high) = if context.aromatic_circle {
            let half = self.style.bond_width(bond) / 2.0;
            (-half, half)
        } else {
            bond::band(bond, self.style, side, context.symmetric)
        };
        let back = Point::new(-u.x, -u.y);
        let (at_start, at_end) = ((low, high), (-high, -low));
        // Con longitud propia, los extremos no coinciden con los átomos.
        let slack = (from.x - a.x) * u.x + (from.y - a.y) * u.y;
        match bond.style {
            BondStyle::Coordination => {
                let half = self.style.stroke / 2.0;
                let trim = |atom: AtomId, u: Point| {
                    let sphere = self
                        .graph
                        .atom(atom)
                        .is_some_and(|a| a.is_coordination_center && !a.sphere_transparent);
                    if sphere {
                        0.0
                    } else {
                        (self.shrink(bond, atom, u, (-half, half)) - slack).max(0.0)
                    }
                };
                context.shrink = (trim(bond.a1_id, u), trim(bond.a2_id, back));
            }
            BondStyle::Hashed => {
                let length = from.distance(to);
                let narrow = self.style.hash_min;
                let reach = (
                    self.reach(bond.a1_id, u, -narrow, narrow).map(|r| r - slack),
                    self.reach(bond.a2_id, back, -self.style.hash_max / 2.0, self.style.hash_max / 2.0)
                        .map(|r| r - slack),
                );
                let stroke = self.style.bond_width(bond);
                context.shrink = bond::hashed_shrink(
                    length,
                    context.trim,
                    reach,
                    stroke,
                    self.style.hash_count,
                    self.style.label_gap,
                );
                context.hash_joins = self.hash_joins(bond, u);
            }
            BondStyle::Wedge => {
                let tip = (-1.0, 1.0);
                context.shrink = (
                    (self.shrink(bond, bond.a1_id, u, tip) - slack).max(0.0),
                    (self.shrink(bond, bond.a2_id, back, at_end) - slack).max(0.0),
                );
                context.start = self.neighbors(bond, bond.a1_id, false);
                context.end = self.neighbors(bond, bond.a2_id, true);
                let ring: Vec<&Bond> = self
                    .graph
                    .bonds_of(bond.a2_id)
                    .filter(|other| other.id != bond.id && self.ring_bonds.contains(&other.id))
                    .collect();
                context.end_is_bold_ring = ring.len() >= 2 && ring.iter().any(|b| b.style == BondStyle::Bold);
            }
            _ => {
                context.shrink = (
                    (self.shrink(bond, bond.a1_id, u, at_start) - slack).max(0.0),
                    (self.shrink(bond, bond.a2_id, back, at_end) - slack).max(0.0),
                );
            }
        }
        Some(context)
    }

    /// Cierra el vértice donde se encuentran varios enlaces. Los trazos se
    /// cortan a escuadra en el átomo, así que el hueco entre dos de ellos hay
    /// que rellenarlo con el inglete de sus bordes. Es geometría de dibujo y
    /// no toca el grafo: ningún átomo se mueve para disimular una muesca.
    pub fn junction_node(&self, atom: &Atom) -> Option<Node> {
        let center = Point::new(atom.x, atom.y);
        // Con etiqueta a la vista los enlaces no llegan a tocarse, y una
        // esfera de coordinación los aparta igual: no hay unión que cerrar.
        if self.labels.contains_key(&atom.id) || (atom.is_coordination_center && !atom.sphere_transparent) {
            return None;
        }
        let mut arms: Vec<junction::Arm> = Vec::new();
        let mut ink: Option<(Option<String>, f64)> = None;
        for (bond, far) in self.graph.neighbors(atom.id) {
            let u = direction(self.graph.atom(atom.id)?, far)?;
            let half = self.style.bond_width(bond) / 2.0;
            // Lo que de verdad se corta a escuadra es el trazo recto de un
            // enlace liso o grueso. Los demás estilos cuentan para el orden
            // angular, pero no llegan al vértice: así el relleno de sus
            // vecinos no cruza por encima de ellos.
            let joins = matches!(bond.style, BondStyle::Plain | BondStyle::Bold);
            let cut = if joins { self.bond_trim(bond, atom.id) } else { 0.0 };
            if joins {
                let opacity = bond.opacity.unwrap_or(self.document.settings().canvas_opacity);
                match &ink {
                    // Enlaces de distinto color o transparencia no forman una
                    // pieza: cada uno es suyo y el vértice se deja como está.
                    Some(seen) if *seen != (bond.color.clone(), opacity) => return None,
                    Some(_) => {}
                    None => ink = Some((bond.color.clone(), opacity)),
                }
            }
            arms.push(junction::Arm { u, half, cut, joins });
        }
        let (color, opacity) = ink?;
        // Si todos los trazos que llegan son finos, sus topes redondos ya
        // cierran el vértice y lo cierran mejor: el relleno sólo haría la
        // punta que el propietario no quiere. El inglete se reserva para
        // cuando hay un trazo grueso, que termina a escuadra.
        let square = !self.style.round_ends();
        if !square && !arms.iter().any(|arm| arm.joins && arm.half > self.style.stroke / 2.0 + 1e-6) {
            return None;
        }
        // Con tinta opaca el relleno se mete media pluma bajo los trazos para
        // que no quede un pelo claro entre figuras; con transparencia, no,
        // porque se vería más oscuro ahí.
        let bleed = if opacity < 1.0 { 0.0 } else { 0.6 };
        let fill = junction::patch(center, &arms, bleed);
        if fill.len() < 3 {
            return None;
        }
        let prims = vec![Prim::fill(crate::scene::polygon(&fill), Color::or(color.as_deref(), Color::BLACK))];
        Some(Node::new(ObjectRef::Atom(atom.id), -5.0, opacity, prims))
    }

    /// Corta los trazos de un enlace allí donde cruzan el rótulo de un átomo
    /// que no es suyo. Sin esto, la línea atraviesa la palabra y ninguna de
    /// las dos se lee; es lo que hace cualquier editor químico, y no cambia
    /// la química: sólo deja de pintar lo que tapaba una letra.
    fn cut_at_labels(&self, bond: &Bond, prims: Vec<Prim>) -> Vec<Prim> {
        if self.label_boxes.is_empty() {
            return prims;
        }
        let gap = self.style.label_gap * 0.8;
        let pieces = |from: Point, to: Point| -> Vec<(Point, Point)> {
            // La caja del segmento, para descartar de un vistazo los rótulos
            // que no andan cerca: en un dibujo grande son casi todos.
            let (x0, x1) = (from.x.min(to.x) - gap, from.x.max(to.x) + gap);
            let (y0, y1) = (from.y.min(to.y) - gap, from.y.max(to.y) + gap);
            let mut cuts: Vec<(f64, f64)> = self
                .label_boxes
                .iter()
                .filter(|(id, _)| *id != bond.a1_id && *id != bond.a2_id)
                .filter(|(_, box_of)| {
                    box_of.x1 >= x0 && box_of.x0 <= x1 && box_of.y1 >= y0 && box_of.y0 <= y1
                })
                .filter_map(|(_, box_of)| crate::label::blocks_box(*box_of, from, to, gap))
                .map(|(a, b)| (a.max(0.0), b.min(1.0)))
                .filter(|(a, b)| b > a)
                .collect();
            if cuts.is_empty() {
                return vec![(from, to)];
            }
            cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
            let at = |t: f64| Point::new(from.x + (to.x - from.x) * t, from.y + (to.y - from.y) * t);
            let mut out = Vec::new();
            let mut start = 0.0;
            for (a, b) in cuts {
                if a > start {
                    out.push((at(start), at(a)));
                }
                start = start.max(b);
            }
            if start < 1.0 {
                out.push((at(start), at(1.0)));
            }
            out
        };
        prims
            .into_iter()
            .map(|prim| match prim {
                Prim::Stroke { path, width, color, cap, join, dash } => {
                    let elements: Vec<kurbo::PathEl> = path.iter().collect();
                    // Las curvas y los cierres se dejan como están.
                    let straight = elements
                        .iter()
                        .all(|el| matches!(el, kurbo::PathEl::MoveTo(_) | kurbo::PathEl::LineTo(_)));
                    if !straight {
                        return Prim::Stroke { path, width, color, cap, join, dash };
                    }
                    let mut cut = kurbo::BezPath::new();
                    let mut current: Option<Point> = None;
                    let mut whole = true;
                    for element in elements {
                        match element {
                            kurbo::PathEl::MoveTo(to) => current = Some(Point::new(to.x, to.y)),
                            kurbo::PathEl::LineTo(to) => {
                                let next = Point::new(to.x, to.y);
                                if let Some(from) = current {
                                    let parts = pieces(from, next);
                                    whole &= parts.len() == 1 && parts[0] == (from, next);
                                    for (a, b) in parts {
                                        cut.move_to((a.x, a.y));
                                        cut.line_to((b.x, b.y));
                                    }
                                }
                                current = Some(next);
                            }
                            _ => {}
                        }
                    }
                    if whole {
                        return Prim::Stroke { path, width, color, cap, join, dash };
                    }
                    Prim::Stroke { path: cut, width, color, cap, join, dash }
                }
                other => other,
            })
            .collect()
    }

    pub fn bond_node(&self, bond: &Bond) -> Option<Node> {
        let (a, b) = (self.graph.atom(bond.a1_id)?, self.graph.atom(bond.a2_id)?);
        let mut prims = bond::draw(bond, a, b, &self.context(bond)?, self.style);
        prims = self.cut_at_labels(bond, prims);
        // Una cuña de tipo desconocido se guarda como `either` sobre un enlace liso.
        if bond.stereo == BondStereo::Either && bond.style == BondStyle::Plain && bond.order == 1 {
            let mut wavy = bond.clone();
            wavy.style = BondStyle::Wavy;
            prims = bond::draw(&wavy, a, b, &self.context(&wavy)?, self.style);
        }
        let z = match bond.style {
            BondStyle::Wedge => -4.0,
            BondStyle::Hashed => -6.0,
            _ => -5.0,
        };
        let opacity = bond.opacity.unwrap_or(self.document.settings().canvas_opacity);
        (!prims.is_empty()).then(|| Node::new(ObjectRef::Bond(bond.id), z, opacity, prims))
    }

    /// Círculos de los anillos aromáticos, como elipses si el anillo está inclinado.
    pub fn ring_nodes(&self) -> Vec<Node> {
        self.circles.iter().filter_map(|ring| self.ring_node(ring)).collect()
    }

    fn ring_node(&self, ring: &[AtomId]) -> Option<Node> {
        let atoms: Vec<&Atom> = ring.iter().filter_map(|id| self.graph.atom(*id)).collect();
        let center = center_of(self.graph, ring)?;
        let count = atoms.len() as f64;
        let (mut xx, mut yy, mut xy, mut mean) = (0.0, 0.0, 0.0, 0.0);
        for atom in &atoms {
            let (dx, dy) = (atom.x - center.x, atom.y - center.y);
            xx += dx * dx / count;
            yy += dy * dy / count;
            xy += dx * dy / count;
            mean += dx.hypot(dy) / count;
        }
        let root = ((xx - yy).powi(2) + 4.0 * xy * xy).sqrt();
        let (major, minor) = ((xx + yy + root) / 2.0, ((xx + yy - root) / 2.0).max(0.0));
        let (rx, ry, angle) = if major - minor <= major * 1e-4 {
            (mean * 0.65, mean * 0.65, 0.0)
        } else {
            let scale = 0.65 * std::f64::consts::SQRT_2;
            (major.sqrt() * scale, minor.sqrt() * scale, 0.5 * (2.0 * xy).atan2(xx - yy))
        };
        let ellipse = kurbo::Ellipse::new((center.x, center.y), (rx.max(2.0), ry.max(2.0)), angle);
        let opacity = atoms.iter().map(|atom| self.atom_opacity(atom)).fold(1.0, f64::min);
        Some(Node::new(
            ObjectRef::Ring(*ring.iter().min()?),
            -5.0,
            opacity,
            vec![Prim::stroke(ellipse.to_path(0.01), self.style.stroke * 0.8, Color::BLACK)],
        ))
    }
}

fn center_of(graph: &MolGraph, atoms: &[AtomId]) -> Option<Point> {
    let points: Vec<&Atom> = atoms.iter().filter_map(|id| graph.atom(*id)).collect();
    let count = points.len() as f64;
    (!points.is_empty()).then(|| {
        Point::new(
            points.iter().map(|a| a.x).sum::<f64>() / count,
            points.iter().map(|a| a.y).sum::<f64>() / count,
        )
    })
}

/// Ángulos de pantalla, en radianes, para dibujar los hidrógenos implícitos.
fn hydrogen_angles(graph: &MolGraph, atom: &Atom, count: usize) -> Vec<f64> {
    let mut used: Vec<f64> = graph
        .neighbors(atom.id)
        .filter(|(_, other)| other.element != "H")
        .map(|(_, other)| (other.y - atom.y).atan2(other.x - atom.x).to_degrees().rem_euclid(360.0))
        .collect();
    let degrees: Vec<f64> = if used.is_empty() {
        [0.0, -120.0, -240.0, -300.0].into_iter().take(count).collect()
    } else {
        used.sort_by(f64::total_cmp);
        let (mut gap, mut middle) = (0.0, 0.0);
        for (i, start) in used.iter().enumerate() {
            let end = used.get(i + 1).copied().unwrap_or(used[0] + 360.0);
            if end - start > gap {
                gap = end - start;
                middle = start + gap / 2.0;
            }
        }
        match count {
            1 => vec![middle],
            2 => {
                let spread = if gap < 60.0 { gap / 3.0 } else { 30.0 };
                vec![middle - spread, middle + spread]
            }
            _ => (0..count).map(|i| middle + (i as f64 - (count as f64 - 1.0) / 2.0) * 60.0).collect(),
        }
    };
    degrees.into_iter().map(f64::to_radians).collect()
}

fn sphere(atom: &Atom, style: &DrawingStyle, prims: &mut Vec<Prim>) {
    let base = Color::or(atom.sphere_color.as_deref(), Color::rgb(0xd9, 0xdd, 0xe3));
    let radius = atom.sphere_radius.unwrap_or(16.0).max(4.0);
    let circle = kurbo::Circle::new((atom.x, atom.y), radius).to_path(0.01);
    if atom.sphere_filled {
        prims.push(Prim::Fill {
            path: circle.clone(),
            paint: Paint::Radial {
                place: Affine::translate((atom.x - radius * 0.35, atom.y - radius * 0.35))
                    * Affine::scale(radius * 1.35),
                stops: vec![
                    (0.0, base.mix(Color::WHITE, 0.6)),
                    (0.55, base),
                    (1.0, base.mix(Color::BLACK, 0.35)),
                ],
            },
        });
    }
    let border = if atom.sphere_filled { base.mix(Color::BLACK, 0.45) } else { base };
    prims.push(Prim::stroke(circle, (style.stroke * 0.7).max(0.8), border));
}

#[cfg(test)]
mod tests {
    use chemuson_document::{Atom, Bond, Document};

    /// Un anillo aromático de `size` átomos, en círculo.
    fn annulene(size: usize) -> Document {
        let mut document = Document::new();
        document.edit_settings(|settings| settings.use_aromatic_circles = true);
        let radius = 30.0 * size as f64 / 6.0;
        let ids: Vec<_> = (0..size)
            .map(|i| {
                let angle = std::f64::consts::TAU * i as f64 / size as f64;
                document.add_atom(Atom::new("C", 200.0 + radius * angle.cos(), 200.0 + radius * angle.sin()))
            })
            .collect();
        for i in 0..size {
            let mut bond = Bond::new(ids[i], ids[(i + 1) % size]);
            bond.order = if i % 2 == 0 { 2 } else { 1 };
            bond.is_aromatic = true;
            document.add_bond(bond);
        }
        document
    }

    /// Cuántos círculos aromáticos tiene el dibujo.
    fn circles(document: &Document) -> usize {
        let style = crate::style::current();
        super::Layout::new(document, &style).circles.len()
    }

    #[test]
    fn an_aromatic_macrocycle_gets_its_circle() {
        assert_eq!(circles(&annulene(6)), 1, "el benceno, como siempre");
        // Y los grandes, que antes se quedaban fuera por el tope de ocho
        // átomos con el que se pedían los anillos.
        assert_eq!(circles(&annulene(10)), 1, "[10]anuleno");
        assert_eq!(circles(&annulene(18)), 1, "[18]anuleno");
    }

    #[test]
    fn a_ring_that_is_not_aromatic_gets_no_circle() {
        let mut document = annulene(6);
        let ids: Vec<_> = document.graph().bonds().map(|bond| bond.id).collect();
        for id in ids {
            document.edit_bond(id, |bond| bond.is_aromatic = false);
        }
        assert_eq!(circles(&document), 0);
    }
}
