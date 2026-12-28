//! Geometría de los enlaces y de sus uniones.
//!
//! Las cuñas siguen las reglas editoriales de `BondItem` en la aplicación
//! histórica: el extremo estrecho encaja en los enlaces entrantes y el ancho
//! se corta en bisel contra los enlaces vecinos.

use chemuson_document::{Atom, Bond, BondStyle, Point};
use kurbo::BezPath;

use crate::scene::{polygon, Cap, Color, Join, Prim};
use crate::style::DrawingStyle;

fn add(p: Point, d: Point, t: f64) -> Point {
    Point::new(p.x + d.x * t, p.y + d.y * t)
}
fn sub(a: Point, b: Point) -> Point {
    Point::new(a.x - b.x, a.y - b.y)
}
fn dot(a: Point, b: Point) -> f64 {
    a.x * b.x + a.y * b.y
}
fn cross(a: Point, b: Point) -> f64 {
    a.x * b.y - a.y * b.x
}
fn perp(a: Point) -> Point {
    Point::new(-a.y, a.x)
}
fn lerp(a: Point, b: Point, t: f64) -> Point {
    Point::new(a.x * (1.0 - t) + b.x * t, a.y * (1.0 - t) + b.y * t)
}

/// Otro enlace que llega al mismo átomo, visto desde ese átomo.
#[derive(Clone, Copy, Debug)]
pub struct Neighbor {
    pub u: Point,
    pub width: f64,
    /// Borde exterior de su trazo junto al átomo.
    pub edge: Point,
}

/// Todo lo que el dibujo de un enlace necesita saber de su entorno.
#[derive(Clone, Debug, Default)]
pub struct Context {
    /// Recorte por etiqueta en cada extremo.
    pub shrink: (f64, f64),
    /// Recorte de los enlaces gruesos en su unión con otros más finos.
    pub trim: (f64, f64),
    /// Centro del anillo hacia el que se dibuja la segunda línea.
    pub ring_center: Option<Point>,
    pub in_ring: bool,
    pub offset_sign: f64,
    pub aromatic_circle: bool,
    /// La segunda línea no se acorta.
    pub full_length: bool,
    /// Doble enlace centrado en el eje.
    pub symmetric: bool,
    pub start: Vec<Neighbor>,
    pub end: Vec<Neighbor>,
    pub end_is_bold_ring: bool,
    /// Extremos de un rayado que se unen a un doble enlace.
    pub hash_joins: (bool, bool),
}

/// Orden con el que se dibuja: el de Kekulé sólo existe en los aromáticos.
pub fn drawn_order(bond: &Bond) -> i32 {
    if bond.is_aromatic {
        bond.shown_order()
    } else {
        bond.order
    }
}

/// Lado automático de la segunda línea de un doble enlace, `+1` o `-1`.
pub fn automatic_side(u: Point, center: Point, context: &Context, aromatic: bool) -> f64 {
    let n = perp(u);
    let sign = match context.ring_center {
        Some(ring) => {
            if dot(n, sub(ring, center)) >= 0.0 {
                1.0
            } else {
                -1.0
            }
        }
        None => context.offset_sign,
    };
    if (!context.in_ring || context.ring_center.is_none()) && !aromatic && !context.symmetric {
        // Fuera de un anillo, a la izquierda en pantalla.
        if n.x.abs() > 1e-6 {
            return if n.x > 0.0 { -1.0 } else { 1.0 };
        }
        if n.y.abs() > 1e-6 {
            return if n.y > 0.0 { -1.0 } else { 1.0 };
        }
    }
    sign
}

/// Extremos del enlace en escena, con la longitud propia si la tiene.
pub fn endpoints(bond: &Bond, a: &Atom, b: &Atom) -> Option<(Point, Point, Point)> {
    let (p, q) = (Point::new(a.x, a.y), Point::new(b.x, b.y));
    let length = p.distance(q);
    if length <= 1e-6 {
        return None;
    }
    let u = Point::new((q.x - p.x) / length, (q.y - p.y) / length);
    match bond.length_px.filter(|l| l.is_finite() && *l > 1e-6) {
        Some(custom) => {
            let (middle, half) = (lerp(p, q, 0.5), custom.max(1.0) / 2.0);
            Some((add(middle, u, -half), add(middle, u, half), u))
        }
        None => Some((p, q, u)),
    }
}

/// Banda lateral que ocupa el trazo, para recortarla contra las etiquetas.
pub fn band(bond: &Bond, style: &DrawingStyle, side: f64, symmetric: bool) -> (f64, f64) {
    let base = bond.stroke_px.filter(|w| *w > 0.0).unwrap_or(style.stroke);
    let half = style.bond_width(bond) / 2.0;
    match (bond.style, drawn_order(bond)) {
        (BondStyle::Plain | BondStyle::Bold, 2) if symmetric => {
            (-style.double_offset / 2.0 - half, style.double_offset / 2.0 + half)
        }
        (BondStyle::Plain | BondStyle::Bold, 2) => {
            let offset = if bond.style == BondStyle::Bold {
                style.double_offset.max(half * 1.8)
            } else {
                style.double_offset
            } * side;
            (offset.min(0.0) - half, offset.max(0.0) + half)
        }
        (BondStyle::Plain | BondStyle::Bold, 3) => (-style.double_offset - half, style.double_offset + half),
        (BondStyle::Wavy, _) => (-base * 1.6, base * 1.6),
        _ => (-half, half),
    }
}

/// Dibuja un enlace.
pub fn draw(bond: &Bond, a: &Atom, b: &Atom, context: &Context, style: &DrawingStyle) -> Vec<Prim> {
    let Some((x1, x2, u)) = endpoints(bond, a, b) else {
        return Vec::new();
    };
    let n = perp(u);
    let color = Color::or(bond.color.as_deref(), Color::BLACK);
    let stroke = bond.stroke_px.filter(|w| *w > 0.0).unwrap_or(style.stroke);
    let scale = stroke / style.stroke;
    let length = x1.distance(x2);
    let mut trim = (context.shrink.0 + context.trim.0, context.shrink.1 + context.trim.1);
    let available = (length - style.stroke.max(1.0)).max(0.0);
    if trim.0 + trim.1 > available && available > 0.0 {
        let factor = available / (trim.0 + trim.1);
        trim = (trim.0 * factor, trim.1 * factor);
    }
    let (p, q) = (add(x1, u, trim.0), add(x2, u, -trim.1));
    let order = drawn_order(bond);
    let side = match bond.pi_offset_sign {
        Some(sign) => f64::from(sign),
        None => automatic_side(u, lerp(x1, x2, 0.5), context, bond.is_aromatic),
    };
    // El trazo fino termina redondo, que es como ha dibujado siempre
    // ChemUSON y lo que el propietario prefiere: en un vértice agudo dos
    // topes redondos se funden en una curva limpia, mientras que el inglete
    // saca una punta larga. El trazo grueso, en cambio, termina a escuadra y
    // lo cierra el inglete de `junction`: media pluma de tope redondo en una
    // línea de cinco unidades se nota como un alargamiento del enlace.
    let lines = |width: f64, pairs: &[(Point, Point)]| {
        let mut path = BezPath::new();
        for (from, to) in pairs {
            path.move_to((from.x, from.y));
            path.line_to((to.x, to.y));
        }
        // El trazo grueso termina siempre plano: lo cierra el relleno del
        // vértice, y un tope redondo lo alargaría.
        let cap = if bond.style == BondStyle::Bold { Cap::Butt } else { style.cap };
        Prim::Stroke { path, width, color, cap, join: style.join, dash: Vec::new() }
    };
    let shifted = |offset: f64, inset: (f64, f64)| {
        (add(add(p, n, offset), u, inset.0), add(add(q, n, offset), u, -inset.1))
    };
    // El acortamiento de la segunda línea, extremo por extremo.
    //
    // En un extremo con rótulo el trazo principal ya se ha recortado contra
    // la etiqueta, y ese recorte **es** parte del acortamiento: medirlo otra
    // vez desde donde el rótulo deja el trazo dejaría la segunda línea casi
    // tan larga como la principal en un C=N, que es lo que el propietario
    // vio en la piridina. Así que el acortamiento se mide desde el átomo: si
    // el rótulo se ha comido más que él, por ese lado no se acorta más.
    let inset = |offset: f64| {
        if context.full_length || context.symmetric {
            return (0.0, 0.0);
        }
        // Un enlace muy corto no puede quedarse sin segunda línea.
        let want = style.inner_trim.min((p.distance(q) - offset.abs()).max(0.0) * 0.3);
        ((want - context.shrink.0).max(0.0), (want - context.shrink.1).max(0.0))
    };
    let bold = (stroke * 2.2).max(stroke + 1.0);
    let as_circle = bond.is_aromatic && context.aromatic_circle;
    match bond.style {
        BondStyle::Interaction => vec![Prim::Stroke {
            path: crate::scene::polyline(&[p, q]),
            width: stroke,
            color,
            cap: Cap::Round,
            join: style.join,
            dash: vec![0.0, stroke * 2.2],
        }],
        BondStyle::Plain | BondStyle::Bold => {
            let width = if bond.style == BondStyle::Bold { bold } else { stroke };
            if as_circle || order <= 1 {
                return vec![lines(width, &[(p, q)])];
            }
            let plain = bond.style == BondStyle::Plain;
            // Dos trazos gruesos separados nueve décimas de su propio ancho
            // se tocaban: el doble grueso salía como un escalón y el triple
            // como un ladrillo macizo. La separación tiene que dejar papel
            // entre ellos, así que va medida en anchos de trazo.
            let offset =
                if plain { style.double_offset } else { (style.double_offset * scale).max(bold * 1.6) };
            match order {
                2 if context.symmetric && plain => {
                    vec![lines(
                        width,
                        &[shifted(offset / 2.0, (0.0, 0.0)), shifted(-offset / 2.0, (0.0, 0.0))],
                    )]
                }
                2 if plain => vec![lines(width, &[(p, q), shifted(offset * side, inset(offset))])],
                // En un aromático grueso sólo se engrosa la línea exterior.
                2 if bond.is_aromatic => {
                    let pi = style.double_offset;
                    vec![lines(bold, &[(p, q)]), lines(stroke, &[shifted(pi * side, inset(pi))])]
                }
                // El segundo trazo de un doble grueso va entero: acortarlo
                // como en un doble fino deja un escalón bien visible cuando
                // el trazo es ancho.
                2 => vec![lines(width, &[(p, q), shifted(offset * side, (0.0, 0.0))])],
                _ => vec![lines(width, &[(p, q), shifted(offset, (0.0, 0.0)), shifted(-offset, (0.0, 0.0))])],
            }
        }
        BondStyle::Coordination => coordination(bond, a, b, (p, q), stroke, color),
        BondStyle::Wedge => wedge(context, (x1, x2), length, stroke, scale, color, style),
        BondStyle::Hashed => hashed(context, (p, q), u, stroke, scale, color, style),
        BondStyle::Wavy if order == 2 => {
            // Doble de geometría desconocida: dos trazos cruzados.
            let half = style.double_offset / 2.0;
            let pair = |s: f64| (add(p, n, s), add(q, n, -s));
            vec![lines(stroke, &[pair(half), pair(-half)])]
        }
        BondStyle::Wavy => {
            let wavelength = (stroke * 3.5).max(8.0);
            let amplitude = (stroke * 0.9).max(wavelength * 0.28);
            vec![Prim::stroke(wave(p, q, amplitude, wavelength), stroke, color)]
        }
        BondStyle::Flex => {
            let default = 0.22 * side_of(context, x1, x2, u);
            let first = bond.flex_curve_1.or(bond.flex_curve_2).unwrap_or(default);
            let second = bond.flex_curve_2.or(bond.flex_curve_1).unwrap_or(default);
            let l = p.distance(q);
            let control = |t: f64, curve: f64| add(add(p, u, l * t), n, l * curve);
            let (c1, c2) = (control(0.33, first), control(0.67, second));
            let mut path = BezPath::new();
            path.move_to((p.x, p.y));
            path.curve_to((c1.x, c1.y), (c2.x, c2.y), (q.x, q.y));
            vec![Prim::stroke(path, stroke, color)]
        }
    }
}

fn side_of(context: &Context, a: Point, b: Point, u: Point) -> f64 {
    match context.ring_center {
        Some(ring) if dot(perp(u), sub(ring, lerp(a, b, 0.5))) < 0.0 => -1.0,
        Some(_) => 1.0,
        None => context.offset_sign,
    }
}

/// Onda senoidal entre dos puntos, con curvas suaves.
pub fn wave(from: Point, to: Point, amplitude: f64, wavelength: f64) -> BezPath {
    let mut path = BezPath::new();
    let length = from.distance(to);
    if length <= 1e-6 {
        return path;
    }
    let u = Point::new((to.x - from.x) / length, (to.y - from.y) / length);
    let n = perp(u);
    let cycles = (length / wavelength.max(1e-3)).floor().max(2.0);
    let step = length / cycles / 4.0;
    let amplitude = amplitude.min(step * 1.2);
    path.move_to((from.x, from.y));
    // Cada cuarto de onda es una cúbica con las tangentes del seno.
    let slope = amplitude * std::f64::consts::FRAC_PI_2;
    for quarter in 0..(cycles as usize * 4) {
        let phase = quarter % 4;
        let height = [0.0, 1.0, 0.0, -1.0, 0.0];
        let tangent = [1.0, 0.0, -1.0, 0.0, 1.0];
        let base = quarter as f64 * step;
        let at = |t: f64, h: f64| {
            let p = add(add(from, u, base + t * step), n, h);
            (p.x, p.y)
        };
        let (h0, h1) = (height[phase] * amplitude, height[phase + 1] * amplitude);
        let (s0, s1) = (tangent[phase] * slope / 3.0, tangent[phase + 1] * slope / 3.0);
        path.curve_to(at(1.0 / 3.0, h0 + s0), at(2.0 / 3.0, h1 - s1), at(1.0, h1));
    }
    path
}

fn coordination(
    bond: &Bond,
    a: &Atom,
    b: &Atom,
    ends: (Point, Point),
    stroke: f64,
    color: Color,
) -> Vec<Prim> {
    let from_first = match bond.donor_atom_id {
        Some(donor) => donor == bond.a1_id,
        None => !(a.is_coordination_center && !b.is_coordination_center),
    };
    let ((mut start, mut end), (donor, acceptor)) =
        if from_first { (ends, (a, b)) } else { ((ends.1, ends.0), (b, a)) };
    let radius = |atom: &Atom| {
        if atom.is_coordination_center && !atom.sphere_transparent {
            atom.sphere_radius.unwrap_or(16.0).max(4.0)
        } else {
            0.0
        }
    };
    let length = start.distance(end);
    if length <= 1e-6 {
        return Vec::new();
    }
    let u = Point::new((end.x - start.x) / length, (end.y - start.y) / length);
    start = add(start, u, radius(donor).min(length * 0.45));
    end = add(end, u, -radius(acceptor).min(length * 0.45));
    let length = start.distance(end);
    let width = (stroke * 0.9).max(1.0);
    let mut prims =
        vec![Prim::dashed(crate::scene::polyline(&[start, end]), width, color, &[width * 3.0, width * 3.2])];
    let (long, half) = ((stroke * 3.4).max(7.0), (stroke * 1.7).max(2.8));
    if length > long * 1.35 {
        let (base, n) = (add(end, u, -long), perp(u));
        let head = [add(base, n, half), end, add(base, n, -half)];
        prims.push(Prim::stroke(crate::scene::polyline(&head), width, color));
    }
    prims
}

fn hashed(
    context: &Context,
    (p, q): (Point, Point),
    u: Point,
    stroke: f64,
    scale: f64,
    color: Color,
    style: &DrawingStyle,
) -> Vec<Prim> {
    let steps = style.hash_count.max(1);
    let n = perp(u);
    let length = p.distance(q);
    let shift = length / steps as f64 * 0.25;
    let free = |shrink: f64, trim: f64| shrink <= 1e-6 && trim <= 1e-6;
    let start = context.hash_joins.0 && free(context.shrink.0, context.trim.0);
    let end = context.hash_joins.1 && free(context.shrink.1, context.trim.1);
    let mut path = BezPath::new();
    for index in 0..steps {
        let fraction = (index as f64 + 0.5) / steps as f64;
        let width = (style.hash_min + (style.hash_max - style.hash_min) * fraction) * scale;
        let moved = if index == 0 && start {
            -shift
        } else if index + 1 == steps && end {
            shift
        } else {
            0.0
        };
        let center = add(p, u, length * fraction + moved);
        let (from, to) = (add(center, n, width / 2.0), add(center, n, -width / 2.0));
        path.move_to((from.x, from.y));
        path.line_to((to.x, to.y));
    }
    // Rayas con el extremo a escuadra, como en los libros: con el extremo
    // redondo cada raya mide media pluma más por cada lado, y la primera
    // —que es la corta— parece un punto en vez de una raya.
    vec![Prim::Stroke {
        path,
        width: (style.hash_stroke * scale).max(stroke * 0.85),
        color,
        cap: Cap::Butt,
        join: Join::Round,
        dash: Vec::new(),
    }]
}

/// Recorte de un rayado para que la primera marca visible deje el hueco
/// pedido: las marcas empiezan medio intervalo después del recorte.
pub fn hashed_shrink(
    length: f64,
    fixed: (f64, f64),
    reach: (Option<f64>, Option<f64>),
    stroke: f64,
    count: usize,
    gap: f64,
) -> (f64, f64) {
    let half = 0.5 / count.max(1) as f64;
    let gap = stroke * 0.5 + gap;
    let start = reach.0.map(|r| r + gap);
    let end = reach.1.map(|r| r + gap);
    let (mut total_start, mut total_end) = match (start, end) {
        (Some(start), Some(end)) => {
            let inner = 1.0 - 2.0 * half;
            if inner <= 1e-9 {
                fixed
            } else {
                let interval = (length - start - end) / inner;
                (start - half * interval, end - half * interval)
            }
        }
        (Some(start), None) => ((start - half * (length - fixed.1)) / (1.0 - half), fixed.1),
        (None, Some(end)) => (fixed.0, (end - half * (length - fixed.0)) / (1.0 - half)),
        (None, None) => fixed,
    };
    total_start = total_start.max(fixed.0);
    total_end = total_end.max(fixed.1);
    let available = (length - stroke.max(1.0)).max(0.0);
    if total_start + total_end > available && total_start + total_end > 0.0 {
        let factor = available / (total_start + total_end);
        total_start *= factor;
        total_end *= factor;
    }
    ((total_start - fixed.0).max(0.0), (total_end - fixed.1).max(0.0))
}

fn wedge(
    context: &Context,
    (x1, x2): (Point, Point),
    length: f64,
    stroke: f64,
    scale: f64,
    color: Color,
    style: &DrawingStyle,
) -> Vec<Prim> {
    let (mut trim_start, mut trim_end) = context.shrink;
    if !context.in_ring {
        trim_start += context.trim.0;
        trim_end += context.trim.1;
    }
    let total = trim_start + trim_end;
    if total > length * 0.85 {
        trim_start *= length * 0.85 / total;
        trim_end *= length * 0.85 / total;
    }
    let mut width = (style.wedge_width * (0.72 + 0.28 * scale.max(1e-6).sqrt())).max(stroke * 2.3);
    width = width.min((length - total.min(length * 0.85)) * 0.34);
    let u = Point::new((x2.x - x1.x) / length, (x2.y - x1.y) / length);
    let n = perp(u);
    let (tip, base) = (add(x1, u, trim_start), add(x2, u, -trim_end));
    if tip.distance(base) <= 1e-6 {
        return Vec::new();
    }
    let (mut tip_pos, mut tip_neg) = wedge_tip(tip, u, width, stroke, &context.start);
    if trim_start <= 1e-6 {
        let overlap = (stroke * 0.18).min(width * 0.035);
        tip_pos = add(tip_pos, u, -overlap);
        tip_neg = add(tip_neg, u, -overlap);
    }
    // Con una etiqueta en el extremo ancho no hay unión que ajustar.
    let neighbors: &[Neighbor] =
        if context.end_is_bold_ring || context.shrink.1 > 1e-6 { &[] } else { &context.end };
    let (base_pos, base_neg, fork) = wedge_base(base, u, n, width, stroke, neighbors, (tip_pos, tip_neg));
    let mut points = vec![tip_pos, base_pos];
    points.extend(fork);
    points.extend([base_neg, tip_neg]);
    vec![Prim::fill(polygon(&points), color)]
}

/// Extremo estrecho: una punta, o un borde corto si continúa otro enlace.
fn wedge_tip(tip: Point, u: Point, width: f64, stroke: f64, neighbors: &[Neighbor]) -> (Point, Point) {
    let best = neighbors
        .iter()
        .filter_map(|neighbor| {
            let oppose = -dot(u, neighbor.u);
            (oppose > 0.0).then(|| (oppose + cross(u, neighbor.u).abs() * 0.2, neighbor, oppose))
        })
        .max_by(|a, b| a.0.total_cmp(&b.0));
    let Some((_, neighbor, oppose)) = best else {
        return (tip, tip);
    };
    // El borde corto entra poco a poco según el enlace de enfrente se va
    // echando hacia atrás, en vez de aparecer de golpe al pasar de 93°: un
    // escalón ahí se ve como un parpadeo al arrastrar el átomo. A 90° no hay
    // borde; a 105° ya está entero.
    let fade = (oppose / 0.26).clamp(0.0, 1.0);
    let fade = fade * fade * (3.0 - 2.0 * fade);
    if fade <= 1e-6 {
        return (tip, tip);
    }
    let half = fade * (stroke * 0.42).max((neighbor.width * 0.32).min(width * 0.14));
    let back = fade * (stroke * 0.10).max((stroke * 0.36).min(width * 0.06));
    let (center, n) = (add(tip, u, -back), perp(u));
    (add(center, n, half), add(center, n, -half))
}

/// Inclina una esquina ancha hacia el borde del enlace vecino de su lado.
fn adapt_corner(
    base: Point,
    u: Point,
    n: Point,
    side: f64,
    half: f64,
    neighbors: &[Neighbor],
    stroke: f64,
) -> Point {
    let default = add(base, n, side * half);
    if half <= 1e-6 {
        return default;
    }
    let score =
        |neighbor: &Neighbor, weight: f64| cross(u, neighbor.u).abs() + dot(u, neighbor.u).max(0.0) * weight;
    let same_side = neighbors
        .iter()
        .filter(|neighbor| side * cross(u, neighbor.u) > 0.03)
        .max_by(|a, b| score(a, 15.0).total_cmp(&score(b, 15.0)));
    let chosen = match same_side {
        Some(neighbor) => neighbor,
        None if neighbors.len() <= 1 => return default,
        None => neighbors
            .iter()
            .max_by(|a, b| score(a, 10.0).total_cmp(&score(b, 10.0)))
            .expect("hay al menos dos"),
    };
    let nn = perp(chosen.u);
    let half_neighbor = (chosen.width * 0.5).max(stroke * 0.45);
    let edge =
        if side * dot(nn, n) >= 0.0 { add(base, nn, half_neighbor) } else { add(base, nn, -half_neighbor) };
    let join = (stroke * 1.05).max((half * 1.35).min(chosen.width * 1.10));
    let target = sub(add(edge, chosen.u, join), base);
    let forward = dot(target, u).clamp(-stroke * 0.16, (stroke * 1.70).max(half * 2.10));
    let low = (stroke * 0.45).max(half * 0.42);
    let lateral = (side * dot(target, n)).clamp(low, (half * 1.25).max(low + 0.1));
    let blend = 0.95;
    add(add(base, u, forward * blend), n, side * (half * (1.0 - blend) + lateral * blend))
}

/// Separa las esquinas hasta la anchura mínima del extremo.
fn widen(pos: &mut Point, neg: &mut Point, n: Point, minimum: f64, share: (f64, f64)) {
    let gap = dot(sub(*pos, *neg), n);
    let missing = minimum - gap.abs();
    if missing > 0.0 {
        let sign = if gap >= 0.0 { 1.0 } else { -1.0 };
        *pos = add(*pos, n, missing * share.0 * sign);
        *neg = add(*neg, n, -missing * share.1 * sign);
    }
}

fn wedge_base(
    base: Point,
    u: Point,
    n: Point,
    width: f64,
    stroke: f64,
    neighbors: &[Neighbor],
    tip: (Point, Point),
) -> (Point, Point, Option<Point>) {
    let half = width * 0.5;
    let mut pos = adapt_corner(base, u, n, 1.0, half, neighbors, stroke);
    let mut neg = adapt_corner(base, u, n, -1.0, half, neighbors, stroke);
    if dot(sub(pos, base), n) < dot(sub(neg, base), n) {
        std::mem::swap(&mut pos, &mut neg);
    }
    match neighbors {
        [] => {
            widen(&mut pos, &mut neg, n, width * 0.5, (0.5, 0.5));
            return (pos, neg, None);
        }
        // Un enlace que continúa casi recto no tiene borde en el que apoyarse:
        // la base queda recta.
        [only] if cross(u, only.u).abs() < 0.35 && dot(u, only.u) > 0.0 => {
            let flat = add(base, u, stroke * 0.2);
            return (add(flat, n, half), add(flat, n, -half), None);
        }
        [only] => single_base(&mut pos, &mut neg, base, u, n, width, stroke, only),
        _ => multiple_base(&mut pos, &mut neg, base, u, n, width, stroke, neighbors),
    }
    let (pos, neg) = miter(tip, (pos, neg), base, u, neighbors, stroke, width);
    if neighbors.len() < 2 {
        return (pos, neg, None);
    }
    // Hendidura poco profunda entre los dos enlaces salientes.
    let extension = (stroke * 0.87).min(width * 0.22);
    let depth = (stroke * 1.8).min(width * 0.45);
    let fork = lerp(lerp(pos, neg, 0.5), add(base, u, -depth), 0.85);
    (pos, neg, Some(add(fork, u, extension)))
}

/// Un solo enlace saliente: la esquina exterior se apoya en su borde.
#[allow(clippy::too_many_arguments)]
fn single_base(
    pos: &mut Point,
    neg: &mut Point,
    base: Point,
    u: Point,
    n: Point,
    width: f64,
    stroke: f64,
    neighbor: &Neighbor,
) {
    let overlap = (stroke * 4.0).min(width * 3.0);
    let joint = add(base, neighbor.u, overlap);
    let nn = perp(neighbor.u);
    let half_neighbor = (neighbor.width * 0.5).max(stroke * 0.5);
    let edges = (add(joint, nn, half_neighbor), add(joint, nn, -half_neighbor));
    let anchor_pos = dot(sub(*pos, base), neighbor.u) >= dot(sub(*neg, base), neighbor.u);
    let turn = -cross(u, neighbor.u);
    let corner = if anchor_pos { *pos } else { *neg };
    let edge = if turn.abs() <= 1e-6 {
        if corner.distance(edges.0) <= corner.distance(edges.1) {
            edges.0
        } else {
            edges.1
        }
    } else if turn > 0.0 {
        edges.0
    } else {
        edges.1
    };
    if anchor_pos {
        *pos = edge;
        widen(pos, neg, n, width * 0.22, (0.0, 1.0));
    } else {
        *neg = edge;
        widen(pos, neg, n, width * 0.22, (1.0, 0.0));
    }
    // Base corta y recta, alineada con el enlace saliente.
    let span = pos.distance(*neg);
    let back = add(if anchor_pos { *pos } else { *neg }, neighbor.u, -span * 0.85);
    if anchor_pos {
        *neg = back;
    } else {
        *pos = back;
    }
    let overlay = (stroke * 0.1).min(span * 0.12) * 0.5;
    *pos = add(*pos, neighbor.u, overlay);
    *neg = add(*neg, neighbor.u, overlay);
}

/// Dos o más enlaces salientes: cada esquina se apoya en el de su lado.
#[allow(clippy::too_many_arguments)]
fn multiple_base(
    pos: &mut Point,
    neg: &mut Point,
    base: Point,
    u: Point,
    n: Point,
    width: f64,
    stroke: f64,
    neighbors: &[Neighbor],
) {
    let minimum = width * 1.6;
    widen(pos, neg, n, minimum, (0.5, 0.5));
    let score = |neighbor: &&Neighbor| cross(u, neighbor.u).abs() + dot(u, neighbor.u).max(0.0) * 0.25;
    let best = |filter: &dyn Fn(f64) -> bool| {
        neighbors
            .iter()
            .filter(|neighbor| filter(cross(u, neighbor.u)))
            .max_by(|a, b| score(a).total_cmp(&score(b)))
    };
    let any = best(&|_| true).expect("hay al menos dos");
    let on_pos = best(&|c| c > 0.03).unwrap_or(any);
    let on_neg = best(&|c| c < -0.03).unwrap_or(any);
    let overlap = (stroke * 0.90).min(width * 0.22);
    *pos = lerp(*pos, add(base, on_pos.u, overlap), 0.35);
    *neg = lerp(*neg, add(base, on_neg.u, overlap), 0.35);
    widen(pos, neg, n, minimum, (0.5, 0.5));
    let contact = (stroke * 0.6).min(width * 0.14);
    let extension = (stroke * 0.87).min(width * 0.22);
    *pos = add(add(*pos, on_pos.u, contact), u, extension);
    *neg = add(add(*neg, on_neg.u, contact), u, extension);
}

/// Bisel final: cada lado de la cuña se corta con el borde del enlace vecino.
fn miter(
    tip: (Point, Point),
    base: (Point, Point),
    center: Point,
    u: Point,
    neighbors: &[Neighbor],
    stroke: f64,
    width: f64,
) -> (Point, Point) {
    let pick = |corner: Point| -> &Neighbor {
        if let [only] = neighbors {
            return only;
        }
        let side = if dot(sub(corner, center), perp(u)) >= 0.0 { 1.0 } else { -1.0 };
        let distance = |neighbor: &&Neighbor| {
            let bn = perp(neighbor.u);
            let half = (neighbor.width * 0.5).max(stroke * 0.5);
            let s = if dot(sub(corner, center), bn) >= 0.0 { 1.0 } else { -1.0 };
            dot(sub(corner, add(neighbor.edge, bn, half * s)), bn).abs()
        };
        let nearest = |a: &&Neighbor, b: &&Neighbor| distance(a).total_cmp(&distance(b));
        neighbors
            .iter()
            .filter(|neighbor| side * cross(u, neighbor.u) > 0.03)
            .min_by(nearest)
            .or_else(|| neighbors.iter().min_by(nearest))
            .expect("hay vecinos")
    };
    let pos = miter_corner(tip.0, base.0, center, pick(base.0), stroke, width);
    let neg = miter_corner(tip.1, base.1, center, pick(base.1), stroke, width);
    // Contra un vecino casi paralelo el bisel cerraría la cuña.
    if dot(sub(pos, neg), perp(u)) < width * 0.45 {
        base
    } else {
        (pos, neg)
    }
}

fn miter_corner(
    tip: Point,
    corner: Point,
    center: Point,
    neighbor: &Neighbor,
    stroke: f64,
    width: f64,
) -> Point {
    let side = sub(corner, tip);
    let out = sub(corner, center);
    if side.x.hypot(side.y) <= 1e-6 || out.x.hypot(out.y) <= 1e-9 {
        return corner;
    }
    let bn = perp(neighbor.u);
    let half = (neighbor.width * 0.5).max(stroke * 0.5);
    let edge = add(neighbor.edge, bn, if dot(out, bn) >= 0.0 { half } else { -half });
    let backtrack = (stroke * 0.60).max(0.2);
    let limit = (stroke * 4.0).max(width * 1.1);
    let valid = |p: Point| p.distance(center) <= limit && dot(sub(p, center), neighbor.u) >= -backtrack;
    let den = cross(side, neighbor.u);
    let crossing = (den.abs() > 1e-9)
        .then(|| cross(sub(edge, tip), neighbor.u) / den)
        .filter(|t| *t >= -0.05)
        .map(|t| add(tip, side, t))
        .filter(|p| valid(*p));
    let projected = || Some(add(edge, neighbor.u, dot(sub(corner, edge), neighbor.u))).filter(|p| valid(*p));
    let Some(chosen) = crossing.or_else(projected) else {
        return corner;
    };
    let overlap = (stroke * 0.30).max(1.0).max(half).min(limit * 0.35);
    add(chosen, neighbor.u, overlap)
}
