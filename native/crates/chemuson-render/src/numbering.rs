//! Números de átomos y estructuras junto al dibujo.

use std::collections::BTreeMap;

use chemuson_document::numbering::level_color;
use chemuson_document::{Atom, AtomId, Document, MolGraph, Point};
use kurbo::{Affine, BezPath, Rect, Shape};

use crate::font::Font;
use crate::label::{direction, segment_hits};
use crate::molecule::Layout;
use crate::refine::Tag;
use crate::scene::{Color, Node, ObjectRef, Prim};

const INK: Color = Color::rgb(0x1f, 0x29, 0x33);
const LEVEL: f64 = 35.0;

/// Hueco entre dos enlaces consecutivos de un átomo.
#[derive(Clone, Copy)]
struct Gap {
    toward: Point,
    half: f64,
    /// Una de sus paredes es un enlace doble, que ocupa más.
    double: bool,
    inside_ring: bool,
}

/// Si dos vecinos de `atom` están también unidos por otro camino corto.
fn share_ring(graph: &MolGraph, atom: AtomId, a: AtomId, b: AtomId) -> bool {
    let mut seen = vec![atom, a];
    let mut edge = vec![a];
    for _ in 0..6 {
        let mut next = Vec::new();
        for (_, other) in edge.iter().flat_map(|id| graph.neighbors(*id)) {
            if other.id == b {
                return true;
            }
            if !seen.contains(&other.id) {
                seen.push(other.id);
                next.push(other.id);
            }
        }
        edge = next;
    }
    false
}

/// Mejor hueco para el número: ancho, fuera de los anillos y sin dobles enlaces.
fn best_gap(graph: &MolGraph, atom: &Atom) -> Gap {
    let turn = std::f64::consts::TAU;
    let gap = |from: f64, width: f64| {
        let middle = from + width / 2.0;
        Gap {
            toward: Point::new(middle.cos(), middle.sin()),
            half: width / 2.0,
            double: false,
            inside_ring: false,
        }
    };
    let mut around: Vec<(f64, AtomId, bool)> = graph
        .neighbors(atom.id)
        .filter_map(|(bond, other)| {
            let u = direction(atom, other)?;
            Some((u.y.atan2(u.x), other.id, bond.shown_order() > 1))
        })
        .collect();
    around.sort_by(|a, b| a.0.total_cmp(&b.0));
    let gaps: Vec<Gap> = (0..around.len())
        .map(|i| {
            let (from, a, first) = around[i];
            let (to, b, second) =
                around.get(i + 1).copied().unwrap_or((around[0].0 + turn, around[0].1, around[0].2));
            let double = first || second;
            let inside_ring = a != b && share_ring(graph, atom.id, a, b);
            Gap { double, inside_ring, ..gap(from, to - from) }
        })
        .collect();
    let widest = gaps.iter().map(|g| g.half).fold(0.0, f64::max);
    // Entre huecos parecidos se prefiere el despejado; a igualdad, arriba a la derecha.
    let score = |g: &Gap| {
        let clear = f64::from(u8::from(!g.inside_ring)) * 4.0 + f64::from(u8::from(!g.double)) * 2.0;
        clear + (g.toward.x - g.toward.y) * 0.5
    };
    let similar = gaps.into_iter().filter(|g| g.half > widest - 0.3);
    similar.max_by(|a, b| score(a).total_cmp(&score(b))).unwrap_or_else(|| gap(-turn * 5.0 / 8.0, turn))
}

/// El contorno de un número. Lo que va entre `^{` y `}` es un superíndice, como en «10a^{1}»: así escribe
/// la norma los átomos interiores de un sistema fusionado, y así los escribe el motor de nombres.
fn outline(font: Font, value: &str) -> BezPath {
    let mut path = BezPath::new();
    let (mut x, mut rest) = (0.0, value);
    let small = Font { size: font.size * 0.68, ..font };
    while !rest.is_empty() {
        let (plain, after) = rest.split_once("^{").unwrap_or((rest, ""));
        let (raised, next) = after.split_once('}').unwrap_or((after, ""));
        for (run, font, up) in [(plain, font, 0.0), (raised, small, font.size * 0.33)] {
            path.extend((Affine::translate((x, -up)) * font.outline(run)).iter());
            x += font.advance(run);
        }
        rest = next;
    }
    path
}

fn text(font: Font, value: &str, center: Point, color: Color) -> Prim {
    let path = outline(font, value);
    let ink = path.bounding_box();
    let place = Affine::translate((center.x - ink.center().x, center.y - ink.center().y));
    Prim::fill(place * path, color)
}

/// Dónde ha quedado: el centro de su tinta.
#[derive(Clone, Copy)]
struct Spot {
    atom: AtomId,
    center: Point,
}

/// Los números que se digan, que no están en el documento, dibujados con el mismo criterio que los que
/// sí.
pub fn nodes(document: &Document, tags: &[(AtomId, String, Color)], size: f64, gap: f64) -> Vec<Node> {
    let pen = crate::style::current();
    Layout::new(document, &pen).numbered(tags, size, gap)
}

/// Un tramo de lo que está dibujado, y la mitad de su grueso.
#[derive(Clone, Copy)]
struct Stroke {
    from: Point,
    to: Point,
    half: f64,
}

/// Lo que ya está en la hoja y un número no debe tapar.
#[derive(Default)]
struct Drawn {
    lines: Vec<Stroke>,
    /// Las figuras rellenas: dentro de una cuña negra no se toca su contorno y tampoco se lee nada.
    fills: Vec<(Rect, BezPath)>,
    /// Los rótulos, enteros: entre sus letras tampoco cabe un número.
    labels: Vec<Rect>,
}

impl Drawn {
    /// Los tramos de una figura, con las curvas hechas de rectas.
    fn add(&mut self, prim: &Prim) {
        let (path, half) = match prim {
            Prim::Stroke { path, width, .. } => (path, width / 2.0),
            Prim::Fill { path, .. } => {
                self.fills.push((path.bounding_box(), path.clone()));
                (path, 0.0)
            }
            Prim::Image { .. } => return,
        };
        let (mut start, mut last) = (Point::new(0.0, 0.0), Point::new(0.0, 0.0));
        let lines = &mut self.lines;
        kurbo::flatten(path.iter(), 0.2, |element| match element {
            kurbo::PathEl::MoveTo(to) => (start, last) = (Point::new(to.x, to.y), Point::new(to.x, to.y)),
            kurbo::PathEl::LineTo(to) => {
                let to = Point::new(to.x, to.y);
                lines.push(Stroke { from: last, to, half });
                last = to;
            }
            kurbo::PathEl::ClosePath => lines.push(Stroke { from: last, to: start, half }),
            _ => {}
        });
    }

    /// Lo que puede llegar a tocar un número a menos de `reach` de `origin`.
    fn near(&self, origin: Point, reach: f64) -> Drawn {
        let around = Rect::from_center_size((origin.x, origin.y), (2.0 * reach, 2.0 * reach));
        let meets =
            |r: &Rect| r.x0 <= around.x1 && r.x1 >= around.x0 && r.y0 <= around.y1 && r.y1 >= around.y0;
        Drawn {
            lines: self
                .lines
                .iter()
                .filter(|l| segment_hits(around.inflate(l.half, l.half), l.from, l.to))
                .copied()
                .collect(),
            fills: self.fills.iter().filter(|(area, _)| meets(area)).cloned().collect(),
            labels: self.labels.iter().filter(|area| meets(area)).copied().collect(),
        }
    }
}

/// Lo que cuesta un sitio, en el orden en que importa: que no se lea como el de otro átomo, que no pise
/// nada, que respire, y quedarse cerca y donde siempre.
const STOLEN: f64 = 1000.0;
const HIT: f64 = 10.0;
const TIGHT: f64 = 0.3;
const FAR: f64 = 0.12;
const MOVED: f64 = 0.05;
/// Lo que se deja entre un número y lo de al lado, cuando cabe.
const AIR: f64 = 0.6;
/// Sitios que se miran como mucho por cada número, contando los de apartar a otros.
const WORK: usize = 600;
/// Lo que se deja al menos entre una raya y la tinta cuando la caja del número no cabe.
const CLOSE: f64 = 0.25;
/// Meterse ahí es lo último antes de pisar.
const SQUEEZED: f64 = 1.5;
/// Por encima, un sitio pisa algo; por debajo, es cuestión de gusto.
const BAD: f64 = HIT / 2.0;

fn overlap(a: Rect, b: Rect) -> f64 {
    let both = (a.x1.min(b.x1) - a.x0.max(b.x0)).max(0.0) * (a.y1.min(b.y1) - a.y0.max(b.y0)).max(0.0);
    (both / a.area().min(b.area()).max(1e-9)).min(1.0)
}

/// Lo que estorba una caja a otra.
fn against(a: Rect, b: Rect) -> f64 {
    let over = overlap(a, b);
    if over > 1e-6 {
        HIT * (1.0 + over)
    } else if overlap(a.inflate(AIR, AIR), b) > 1e-6 {
        TIGHT
    } else {
        0.0
    }
}

/// La tinta de un número en franjas, respecto a su centro: entre la bandera de un 1 y la pata de un 4 cabe
/// una raya que su caja no dejaría pasar.
fn bands(path: &BezPath) -> Vec<Rect> {
    const COUNT: usize = 6;
    let ink = path.bounding_box();
    let high = ink.height() / COUNT as f64;
    let mut out = vec![Rect::new(f64::MAX, 0.0, f64::MIN, 0.0); COUNT];
    let mut drawn = Drawn::default();
    drawn.add(&Prim::fill(path.clone(), INK));
    for line in &drawn.lines {
        for (at, band) in out.iter_mut().enumerate() {
            let (top, bottom) = (ink.y0 + high * at as f64, ink.y0 + high * (at + 1) as f64);
            let (a, b) = if line.from.y <= line.to.y { (line.from, line.to) } else { (line.to, line.from) };
            if b.y < top || a.y > bottom {
                continue;
            }
            let along = |y: f64| {
                let t = if b.y - a.y > 1e-9 { ((y - a.y) / (b.y - a.y)).clamp(0.0, 1.0) } else { 0.0 };
                a.x + (b.x - a.x) * t
            };
            let (from, to) = if b.y - a.y > 1e-9 { (along(top), along(bottom)) } else { (a.x, b.x) };
            band.x0 = band.x0.min(from.min(to));
            band.x1 = band.x1.max(from.max(to));
            (band.y0, band.y1) = (top, bottom);
        }
    }
    let (dx, dy) = (-ink.center().x, -ink.center().y);
    out.into_iter().filter(|b| b.x0 <= b.x1).map(|b| b + kurbo::Vec2::new(dx, dy)).collect()
}

/// Un número que hay que colocar, con lo que tiene alrededor.
struct Piece {
    atom: AtomId,
    origin: Point,
    width: f64,
    height: f64,
    bands: Vec<Rect>,
    usual: Point,
    /// A qué distancia empieza a caber, y hasta dónde puede irse.
    least: f64,
    reach: f64,
    /// Los demás átomos que hay cerca.
    others: Vec<Point>,
    around: Drawn,
    /// Los números que podrían llegar a tocarlo.
    rivals: Vec<usize>,
    /// Los sitios donde podría ir, del mejor al peor sin contar los otros números. Se buscan si hacen falta.
    sites: Option<Vec<(f64, Point)>>,
}

impl Piece {
    fn area(&self, center: Point) -> Rect {
        Rect::from_center_size((center.x, center.y), (self.width, self.height))
    }

    /// Lo que cuesta ese sitio por lo dibujado, sin contar los otros números.
    fn cost(&self, center: Point) -> f64 {
        let area = self.area(center);
        let own = center.distance(self.origin);
        let nearest = self.others.iter().map(|other| other.distance(center)).fold(f64::MAX, f64::min);
        let mut total = if nearest < own {
            STOLEN
        } else {
            // A media distancia de dos átomos no se sabe de cuál es.
            (own / nearest - 0.7).max(0.0)
        };
        for line in &self.around.lines {
            let wide = line.half;
            if segment_hits(area.inflate(wide, wide), line.from, line.to) {
                let at = kurbo::Vec2::new(center.x, center.y);
                let inked = |band: &Rect| {
                    segment_hits((*band + at).inflate(wide + CLOSE, wide + CLOSE), line.from, line.to)
                };
                total += if self.bands.iter().any(inked) { HIT } else { SQUEEZED };
            } else if segment_hits(area.inflate(wide + AIR, wide + AIR), line.from, line.to) {
                total += TIGHT;
            }
        }
        for (bounds, path) in &self.around.fills {
            if overlap(*bounds, area) > 0.0 {
                let inside = |x: f64, y: f64| path.contains(kurbo::Point::new(x, y));
                let (c, dx, dy) = (area.center(), self.width * 0.3, self.height * 0.3);
                let spots = [(0.0, 0.0), (-dx, -dy), (dx, -dy), (-dx, dy), (dx, dy)];
                total += HIT * spots.iter().filter(|(x, y)| inside(c.x + x, c.y + y)).count() as f64;
            }
        }
        total += self.around.labels.iter().map(|label| against(area, *label)).sum::<f64>();
        let size = self.width.hypot(self.height);
        total + FAR * (own - self.least).max(0.0) / size + MOVED * center.distance(self.usual) / size
    }

    /// Los sitios de alrededor, del mejor al peor. Cuanto más lejos, más direcciones se prueban; y si en
    /// ninguno cabe, se vuelve a mirar más fino.
    fn sites(&mut self) -> &[(f64, Point)] {
        if self.sites.is_none() {
            let mut all = vec![(self.cost(self.usual), self.usual)];
            let size = self.width.hypot(self.height);
            self.scan((size / 5.0).max(0.5), &mut all);
            if all.iter().all(|site| site.0 >= BAD) {
                self.scan((size / 24.0).max(0.25), &mut all);
            }
            all.sort_by(|a, b| a.0.total_cmp(&b.0));
            self.sites = Some(all);
        }
        self.sites.as_deref().unwrap_or_default()
    }

    fn scan(&self, step: f64, out: &mut Vec<(f64, Point)>) {
        let rings = ((self.reach - self.least) / step).ceil().max(1.0) as usize;
        for ring in 0..=rings {
            let far = self.least + (self.reach - self.least) * ring as f64 / rings as f64;
            let turns = ((std::f64::consts::TAU * far / step).ceil() as usize).max(32);
            for turn in 0..turns {
                let angle = turn as f64 * std::f64::consts::TAU / turns as f64;
                let center = Point::new(self.origin.x + far * angle.cos(), self.origin.y + far * angle.sin());
                out.push((self.cost(center), center));
            }
        }
    }
}

/// Coloca todos los números. Empieza por el sitio de siempre de cada uno; los que estorban a algo se
/// mueven, empezando por el que menos pierde, y si uno no encuentra hueco se prueba a apartar a los que
/// se lo quitan.
struct Table {
    pieces: Vec<Piece>,
    places: Vec<Point>,
    /// Lo que cuesta cada sitio elegido, sin contar los otros números.
    alone: Vec<f64>,
    /// Cuántos sitios se pueden mirar todavía apartando a otros. En una hoja donde no caben, se acaba.
    work: usize,
}

impl Table {
    fn between(&self, one: usize, place: Point) -> f64 {
        let area = self.pieces[one].area(place);
        self.pieces[one]
            .rivals
            .iter()
            .map(|other| against(area, self.pieces[*other].area(self.places[*other])))
            .sum()
    }

    /// Está casi tan cerca de otro átomo como del suyo: no se sabe de cuál es.
    fn doubtful(&self, one: usize) -> bool {
        let (piece, place) = (&self.pieces[one], self.places[one]);
        let own = piece.origin.distance(place);
        piece.others.iter().any(|other| own > crate::refine::CLEAR * other.distance(place))
    }

    /// Se leería junto con otro, como si fueran un solo número.
    fn merged(&self, one: usize) -> bool {
        let size = |one: usize| kurbo::Vec2::new(self.pieces[one].width, self.pieces[one].height);
        self.pieces[one].rivals.iter().any(|other| {
            crate::refine::merged(self.places[one], size(one), self.places[*other], size(*other))
        })
    }

    fn total(&self, one: usize) -> f64 {
        self.alone[one] + self.between(one, self.places[one])
    }

    fn put(&mut self, one: usize, (alone, place): (f64, Point)) {
        self.alone[one] = alone;
        self.places[one] = place;
    }

    /// El mejor sitio de uno con los demás quietos, y lo que costaría.
    fn best(&mut self, one: usize) -> (f64, (f64, Point)) {
        let mut best = (f64::MAX, (self.alone[one], self.places[one]));
        let count = self.pieces[one].sites().len();
        for index in 0..count {
            let site = self.pieces[one].sites()[index];
            // Los siguientes cuestan más aunque no les estorbe nadie.
            if site.0 >= best.0 {
                break;
            }
            let total = site.0 + self.between(one, site.1);
            self.work = self.work.saturating_sub(1);
            if total < best.0 - 1e-9 {
                best = (total, site);
            }
        }
        best
    }

    /// Pone a `one` en uno de sus sitios buenos y busca otro para los que estaban ahí. Lo deja hecho si
    /// entre todos ganan, y si no, todo como estaba.
    fn push(&mut self, one: usize, held: &mut Vec<usize>, deep: usize) -> bool {
        const TRIES: usize = 48;
        let before = self.total(one);
        let old = (self.alone[one], self.places[one]);
        let sites: Vec<(f64, Point)> = self.pieces[one].sites().iter().take(TRIES * 8).copied().collect();
        let mut tried: Vec<Vec<usize>> = Vec::new();
        for site in sites {
            if site.0 >= before - 1e-9 || tried.len() >= TRIES || self.work == 0 {
                break;
            }
            let area = self.pieces[one].area(site.1);
            let hit: Vec<usize> = self.pieces[one]
                .rivals
                .iter()
                .copied()
                .filter(|other| overlap(area, self.pieces[*other].area(self.places[*other])) > 1e-6)
                .collect();
            // Echar a los mismos desde otro sitio parecido casi nunca cambia nada.
            let same = tried.iter().filter(|set| **set == hit).count();
            if hit.is_empty() || hit.len() > 2 || same >= 6 || hit.iter().any(|other| held.contains(other)) {
                continue;
            }
            let moved: Vec<(usize, (f64, Point))> =
                hit.iter().map(|other| (*other, (self.alone[*other], self.places[*other]))).collect();
            let was = before + hit.iter().map(|other| self.total(*other)).sum::<f64>();
            self.put(one, site);
            held.push(one);
            for other in &hit {
                let (_, place) = self.best(*other);
                self.put(*other, place);
                if deep > 0 && self.total(*other) >= BAD {
                    self.push(*other, held, deep - 1);
                }
            }
            held.pop();
            let now = self.total(one) + hit.iter().map(|other| self.total(*other)).sum::<f64>();
            if now < was - 1e-6 {
                return true;
            }
            moved.into_iter().for_each(|(other, place)| self.put(other, place));
            self.put(one, old);
            tried.push(hit);
        }
        false
    }

    fn settle(&mut self) {
        // Cada vuelta mejora algo o se acaba; el tope es por si dos se empujan con ganancias mínimas.
        for _ in 0..4 * self.pieces.len() + 16 {
            let bad: Vec<usize> = (0..self.pieces.len()).filter(|one| self.total(*one) >= BAD).collect();
            if bad.is_empty() {
                return;
            }
            let mut chosen: Option<(f64, usize, (f64, Point))> = None;
            for one in &bad {
                let now = self.total(*one);
                let (cost, site) = self.best(*one);
                let won = now - cost;
                // De los que se arreglan, el que queda mejor sitio; si no, el que más gana.
                let score = if cost < BAD { 1e6 - cost } else { won };
                if won > 1e-6 && chosen.as_ref().is_none_or(|(best, ..)| score > *best + 1e-9) {
                    chosen = Some((score, *one, site));
                }
            }
            if let Some((_, one, site)) = chosen {
                self.put(one, site);
                continue;
            }
            if !bad.into_iter().any(|one| self.push(one, &mut Vec::new(), 2)) {
                return;
            }
        }
    }
}

impl Layout<'_> {
    fn numbered(&self, tags: &[(AtomId, String, Color)], size: f64, gap: f64) -> Vec<Node> {
        let (document, ..) = self.parts();
        let font = Font::resolve(&document.settings().font_family, size, false, false);
        let said: BTreeMap<AtomId, (&str, Color)> =
            tags.iter().map(|(id, text, color)| (*id, (text.as_str(), *color))).collect();
        let node = |spot: Spot| {
            let (value, color) = said[&spot.atom];
            let opacity = document.graph().atom(spot.atom).map_or(1.0, |atom| self.atom_opacity(atom));
            let prims = vec![text(font, value, spot.center, color)];
            Node::new(ObjectRef::Number(spot.atom), LEVEL, opacity, prims)
        };
        self.place(tags, size, gap).into_iter().map(node).collect()
    }

    fn place(&self, tags: &[(AtomId, String, Color)], size: f64, gap: f64) -> Vec<Spot> {
        let (document, style, labels) = self.parts();
        let graph = document.graph();
        let font = Font::resolve(&document.settings().font_family, size, false, false);
        let atoms: Vec<&Atom> = graph.atoms().collect();
        // Lo que se dibuja de verdad: las dos rayas de un doble, la cuña entera y no su eje.
        let mut drawn = Drawn::default();
        for node in graph.bonds().filter_map(|bond| self.bond_node(bond)).chain(self.ring_nodes()) {
            node.prims.iter().for_each(|prim| drawn.add(prim));
        }
        for atom in
            atoms.iter().filter(|atom| atom.is_coordination_center || document.settings().show_hydrogens)
        {
            self.atom_node(atom).iter().flat_map(|node| &node.prims).for_each(|prim| drawn.add(prim));
        }
        drawn.labels = labels.values().filter_map(|label| label.ink_box()).collect();
        let mut pieces: Vec<Piece> = Vec::new();
        for (id, text, _) in tags {
            let Some(atom) = graph.atom(*id) else { continue };
            let path = outline(font, text);
            let ink = path.bounding_box();
            let origin = Point::new(atom.x, atom.y);
            let radius = ink.width().hypot(ink.height()) / 2.0;
            let usual = self.usual(atom, radius, gap);
            let least = ink.width().min(ink.height()) / 2.0 + style.stroke + gap.max(0.0);
            let reach = (usual.distance(origin) * 1.75).max(least + 3.0 * radius);
            let all = reach + radius + AIR;
            let other = |a: &&&Atom| a.id != atom.id && Point::new(a.x, a.y).distance(origin) < 2.0 * all;
            pieces.push(Piece {
                atom: atom.id,
                origin,
                width: ink.width(),
                height: ink.height(),
                bands: bands(&path),
                usual,
                least,
                reach,
                others: atoms.iter().filter(other).map(|a| Point::new(a.x, a.y)).collect(),
                around: drawn.near(origin, all),
                rivals: Vec::new(),
                sites: None,
            });
        }
        for one in 0..pieces.len() {
            for two in one + 1..pieces.len() {
                let (a, b) = (&pieces[one], &pieces[two]);
                let size = (a.width.hypot(a.height) + b.width.hypot(b.height)) / 2.0;
                if a.origin.distance(b.origin) < a.reach + b.reach + size + AIR {
                    pieces[one].rivals.push(two);
                    pieces[two].rivals.push(one);
                }
            }
        }
        let places: Vec<Point> = pieces.iter().map(|piece| piece.usual).collect();
        let alone = pieces.iter().map(|piece| piece.cost(piece.usual)).collect();
        let work = WORK * pieces.len();
        let mut table = Table { pieces, places, alone, work };
        table.settle();
        let bad: Vec<bool> = (0..table.pieces.len())
            .map(|one| table.total(one) >= BAD || table.doubtful(one) || table.merged(one))
            .collect();
        if bad.contains(&true) {
            let centered = |piece: &Piece| {
                let text = tags.iter().find(|(id, ..)| *id == piece.atom).map_or("", |tag| &tag.1);
                let path = outline(font, text);
                let middle = path.bounding_box().center();
                Affine::translate((-middle.x, -middle.y)) * path
            };
            let refined: Vec<Tag> = (table.pieces.iter().zip(&table.places).zip(bad))
                .map(|((piece, place), bad)| Tag {
                    origin: piece.origin,
                    ink: centered(piece),
                    place: *place,
                    usual: piece.usual,
                    least: piece.least,
                    reach: piece.reach,
                    others: &piece.others,
                    lines: piece.around.lines.iter().map(|line| (line.from, line.to, line.half)).collect(),
                    fills: piece.around.fills.iter().map(|(_, path)| path).collect(),
                    labels: &piece.around.labels,
                    bad,
                })
                .collect();
            if let Some(places) = crate::refine::places(&refined) {
                table.places = places;
            }
        }
        let spot = |(piece, center): (&Piece, &Point)| Spot { atom: piece.atom, center: *center };
        table.pieces.iter().zip(&table.places).map(spot).collect()
    }

    /// El centro del mejor hueco entre los enlaces de un átomo.
    fn usual(&self, atom: &Atom, radius: f64, gap: f64) -> Point {
        let (document, style, labels) = self.parts();
        let Gap { toward: u, half, double, inside_ring } = best_gap(document.graph(), atom);
        // Lo justo para no tocar los enlaces que cierran el hueco.
        let line = if double && half < 1.2 {
            style.stroke * 2.0 + if inside_ring { 2.0 } else { 0.0 }
        } else {
            style.stroke / 2.0
        };
        let room = radius + line + 1.0;
        let mut far = room / half.min(std::f64::consts::FRAC_PI_2).sin().max(0.35);
        let origin = Point::new(atom.x, atom.y);
        if let Some(reach) = labels.get(&atom.id).and_then(|l| l.reach(origin, u, -radius, radius)) {
            far = far.max(reach + radius + 1.0);
        }
        let far = far + gap;
        Point::new(origin.x + u.x * far, origin.y + u.y * far)
    }

    pub fn number_nodes(&self) -> Vec<Node> {
        let (document, ..) = self.parts();
        let mode = document.settings().numbering;
        let mut nodes = Vec::new();
        if mode.is_off() {
            return nodes;
        }
        let (graph, numbers) = (document.graph(), document.numbers());
        let family = &document.settings().font_family;
        if mode.atoms() {
            let settings = document.settings();
            let (written, marks) = (document.atom_numbers(), document.number_marks());
            let stale = document.stale_numbers();
            // El número escrito manda: es el que puso el motor de nombres o el que escribió quien
            // dibuja. Si un átomo no lo tiene, no se le inventa uno por posición: la numeración escrita
            // es de la molécula, no del orden del dibujo. Y el de un nombre que ya no es el de la
            // molécula no se enseña.
            let value = |atom: &Atom| match written.get(&atom.id) {
                Some(_) if stale.contains(&atom.id) => None,
                Some(text) => Some(text.clone()),
                None if !written.is_empty() => None,
                None => Some(numbers.atoms[&atom.id].to_string()),
            };
            let color = |atom: AtomId| {
                let level = usize::from(marks.get(&atom)?.level);
                Color::parse(level_color(&settings.number_colors, level)?)
            };
            let tags: Vec<(AtomId, String, Color)> = graph
                .atoms()
                .filter_map(|atom| Some((atom.id, value(atom)?, color(atom.id).unwrap_or(INK))))
                .collect();
            nodes.extend(self.numbered(&tags, settings.number_size, settings.number_gap));
        }
        if mode.structures() {
            let font = Font::resolve(family, 11.0, true, false);
            for molecule in graph.components() {
                let atoms = || molecule.iter().filter_map(|id| graph.atom(*id));
                let Some(first) = atoms().next() else { continue };
                let (left, right) = atoms().fold((f64::MAX, f64::MIN), |(l, r), a| (l.min(a.x), r.max(a.x)));
                let bottom = atoms().map(|a| a.y).fold(f64::MIN, f64::max);
                let value = numbers.structures[&first.id].to_string();
                let gap = if mode.atoms() { 30.0 } else { 24.0 };
                let prims = vec![text(font, &value, Point::new((left + right) / 2.0, bottom + gap), INK)];
                nodes.push(Node::new(ObjectRef::Number(first.id), LEVEL, self.atom_opacity(first), prims));
            }
        }
        nodes
    }
}
