//! Direcciones de enlace. Los ángulos van en grados y crecen en sentido
//! antihorario visto en pantalla, donde el eje Y apunta hacia abajo.

use chemuson_document::Point;

/// Ángulo del esqueleto sp3 dibujado en el plano.
pub const ZIGZAG: f64 = 120.0;

pub fn direction(from: Point, to: Point) -> f64 {
    (from.y - to.y).atan2(to.x - from.x).to_degrees().rem_euclid(360.0)
}

pub fn endpoint(from: Point, degrees: f64, length: f64) -> Point {
    let radians = degrees.to_radians();
    Point::new(from.x + radians.cos() * length, from.y - radians.sin() * length)
}

pub fn distance(a: f64, b: f64) -> f64 {
    ((a - b + 180.0).rem_euclid(360.0) - 180.0).abs()
}

pub fn snap(angle: f64, step: f64) -> f64 {
    if step <= 0.0 {
        return angle;
    }
    ((angle / step).round() * step).rem_euclid(360.0)
}

/// Quita ángulos repetidos conservando el orden.
pub fn unique(angles: impl IntoIterator<Item = f64>) -> Vec<f64> {
    let mut result: Vec<f64> = Vec::new();
    for angle in angles {
        let angle = angle.rem_euclid(360.0);
        if result.iter().all(|other| distance(*other, angle) > 1e-6) {
            result.push(angle);
        }
    }
    result
}

/// Bisectrices de los huecos entre enlaces ya dibujados.
pub fn gaps(existing: &[f64]) -> Vec<f64> {
    let mut sorted: Vec<f64> = existing.iter().map(|a| a.rem_euclid(360.0)).collect();
    sorted.sort_by(f64::total_cmp);
    if sorted.len() < 2 {
        return Vec::new();
    }
    let next = sorted.iter().skip(1).chain(sorted.first());
    unique(sorted.iter().zip(next).map(|(a, b)| a + (b - a).rem_euclid(360.0) / 2.0))
}

/// Dirección más despejada alrededor de un átomo.
pub fn widest_gap(existing: &[f64]) -> f64 {
    match existing {
        [] => 0.0,
        [only] => (only + 180.0).rem_euclid(360.0),
        _ => {
            let clearance = |angle: f64| existing.iter().map(|a| distance(*a, angle)).fold(360.0, f64::min);
            gaps(existing)
                .into_iter()
                .fold((0.0, -1.0), |best, angle| {
                    let clear = clearance(angle);
                    if clear > best.1 + 1e-6 {
                        (angle, clear)
                    } else {
                        best
                    }
                })
                .0
        }
    }
}

/// Si dos trazos se cruzan. El cálculo es el de `chemuson-geometry`, que ya
/// estaba medido y probado en la primera migración.
pub fn segments_cross(a: Point, b: Point, c: Point, d: Point) -> bool {
    chemuson_geometry::segments_cross(
        (a.x, a.y),
        (b.x, b.y),
        (c.x, c.y),
        (d.x, d.y),
        chemuson_geometry::CrossingRule::TolerantSides,
    )
}

pub fn point_to_segment(p: Point, a: Point, b: Point) -> f64 {
    closest_on_segment(p, a, b).distance(p)
}

pub fn closest_on_segment(p: Point, a: Point, b: Point) -> Point {
    let (dx, dy) = (b.x - a.x, b.y - a.y);
    let square = dx * dx + dy * dy;
    let t =
        if square < 1e-12 { 0.0 } else { (((p.x - a.x) * dx + (p.y - a.y) * dy) / square).clamp(0.0, 1.0) };
    Point::new(a.x + dx * t, a.y + dy * t)
}

pub fn segment_distance(a: Point, b: Point, c: Point, d: Point) -> f64 {
    if segments_cross(a, b, c, d) {
        return 0.0;
    }
    [
        point_to_segment(a, c, d),
        point_to_segment(b, c, d),
        point_to_segment(c, a, b),
        point_to_segment(d, a, b),
    ]
    .into_iter()
    .fold(f64::INFINITY, f64::min)
}

/// Lado de la recta `a`→`b` en el que cae `p`: 1 a la izquierda en pantalla.
pub fn side(a: Point, b: Point, p: Point) -> f64 {
    let cross = (b.x - a.x) * (p.y - a.y) - (b.y - a.y) * (p.x - a.x);
    if cross <= 0.0 {
        1.0
    } else {
        -1.0
    }
}

/// Polígono regular construido sobre el lado `a`→`b`.
pub fn polygon_on_edge(a: Point, b: Point, sides: usize, turn: f64) -> Vec<Point> {
    let length = a.distance(b);
    if length < 1e-6 {
        return Vec::new();
    }
    let step = turn * 360.0 / sides as f64;
    let mut angle = direction(a, b);
    let mut points = vec![a, b];
    for _ in 2..sides {
        angle += step;
        points.push(endpoint(points[points.len() - 1], angle, length));
    }
    points
}
