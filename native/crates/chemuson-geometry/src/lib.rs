//! Geometría plana del dibujo molecular, por lotes y sin dependencias.

pub mod grid;
pub mod polish;
pub mod rounding;

pub type Point = (f64, f64);

/// Criterio de cruce. Cada uno reproduce el de una función Python concreta.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CrossingRule {
    /// Cualquier alineación dentro de `1e-9` descarta el cruce.
    AnyTouchExcluded,
    /// Se descarta si un extremo cae sobre el otro segmento, con tolerancia `1e-9`.
    EndpointExcluded,
    /// Como el anterior, sin tolerancia.
    ExactEndpointExcluded,
    /// Los extremos de cada segmento quedan a lados estrictamente opuestos.
    StrictSides,
    /// Como `StrictSides`, pero un roce dentro de `1e-9` no cuenta como cruce.
    /// Es lo que necesita el editor: dos trazos que apenas se tocan en un
    /// vértice no son un cruce que haya que evitar.
    TolerantSides,
}

fn orient(a: Point, b: Point, c: Point) -> f64 {
    (b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0)
}

fn in_box(a: Point, b: Point, c: Point) -> bool {
    a.0.min(b.0) <= c.0 && c.0 <= a.0.max(b.0) && a.1.min(b.1) <= c.1 && c.1 <= a.1.max(b.1)
}

pub fn segments_cross(p1: Point, p2: Point, p3: Point, p4: Point, rule: CrossingRule) -> bool {
    const EPS: f64 = 1e-9;
    let (o1, o2) = (orient(p1, p2, p3), orient(p1, p2, p4));
    let (o3, o4) = (orient(p3, p4, p1), orient(p3, p4, p2));
    let touches = |limit: f64| {
        (o1.abs() <= limit && in_box(p1, p2, p3))
            || (o2.abs() <= limit && in_box(p1, p2, p4))
            || (o3.abs() <= limit && in_box(p3, p4, p1))
            || (o4.abs() <= limit && in_box(p3, p4, p2))
    };
    let excluded = match rule {
        CrossingRule::StrictSides => return o1 * o2 < 0.0 && o3 * o4 < 0.0,
        CrossingRule::TolerantSides => return o1 * o2 < -EPS && o3 * o4 < -EPS,
        CrossingRule::AnyTouchExcluded => [o1, o2, o3, o4].iter().any(|o| o.abs() < EPS),
        CrossingRule::EndpointExcluded => touches(EPS),
        CrossingRule::ExactEndpointExcluded => touches(0.0),
    };
    !excluded && (o1 > 0.0) != (o2 > 0.0) && (o3 > 0.0) != (o4 > 0.0)
}

/// Enlace como índices de sus átomos en la lista de puntos.
pub type Segment = (usize, usize);

fn shares_atom(a: Segment, b: Segment) -> bool {
    a.0 == b.0 || a.0 == b.1 || a.1 == b.0 || a.1 == b.1
}

/// Pares de enlaces sin átomos comunes que se cruzan. `limit` detiene la cuenta.
pub fn count_crossings(points: &[Point], segments: &[Segment], rule: CrossingRule, limit: usize) -> usize {
    let mut count = 0;
    for (index, &first) in segments.iter().enumerate() {
        for &second in &segments[index + 1..] {
            if !shares_atom(first, second)
                && segments_cross(points[first.0], points[first.1], points[second.0], points[second.1], rule)
            {
                count += 1;
                if count >= limit {
                    return count;
                }
            }
        }
    }
    count
}

/// Distancia mínima entre puntos no enlazados; infinito si no hay ningún par.
pub fn min_nonbonded_distance(points: &[Point], bonds: &[Segment]) -> f64 {
    let mut bonded = vec![Vec::new(); points.len()];
    for &(a, b) in bonds {
        bonded[a.min(b)].push(a.max(b));
    }
    let mut best = f64::INFINITY;
    let mut best_squared = f64::INFINITY;
    for (index, &(ax, ay)) in points.iter().enumerate() {
        for (offset, &(bx, by)) in points[index + 1..].iter().enumerate() {
            let (dx, dy) = (bx - ax, by - ay);
            // El cuadrado sólo descarta; la distancia se calcula con precisión.
            if dx * dx + dy * dy > best_squared * (1.0 + 1e-12)
                || bonded[index].contains(&(index + 1 + offset))
            {
                continue;
            }
            let distance = rounding::hypot(dx, dy);
            if distance < best {
                best = distance;
                best_squared = distance * distance;
            }
        }
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;

    const ALL: [CrossingRule; 5] = [
        CrossingRule::AnyTouchExcluded,
        CrossingRule::EndpointExcluded,
        CrossingRule::ExactEndpointExcluded,
        CrossingRule::StrictSides,
        CrossingRule::TolerantSides,
    ];

    /// El editor usaba su propia copia de este cálculo; ésta es la que heredó.
    #[test]
    fn a_graze_is_not_a_crossing_for_the_editor() {
        let graze = |rule| segments_cross((0., 0.), (2., 0.), (1., -1e-11), (1., 1.), rule);
        assert!(!graze(CrossingRule::TolerantSides));
        assert!(graze(CrossingRule::StrictSides));
        // Un cruce de verdad lo ven los dos igual.
        for rule in [CrossingRule::TolerantSides, CrossingRule::StrictSides] {
            assert!(segments_cross((0., 0.), (2., 0.), (1., -1.), (1., 1.), rule));
        }
    }

    #[test]
    fn a_plain_cross_and_a_miss() {
        for rule in ALL {
            assert!(segments_cross((0., 0.), (2., 2.), (0., 2.), (2., 0.), rule));
            assert!(!segments_cross((0., 0.), (1., 1.), (0., 5.), (5., 5.), rule));
            assert!(!segments_cross((0., 0.), (0., 0.), (0., 0.), (1., 0.), rule));
        }
    }

    #[test]
    fn touching_is_not_crossing() {
        // El extremo del segundo segmento descansa sobre el primero.
        for rule in ALL {
            assert!(!segments_cross((0., 0.), (4., 0.), (2., 0.), (2., 3.), rule));
        }
    }

    #[test]
    fn count_is_invariant_under_motion_and_reflection() {
        let points: Vec<Point> = (0..12).map(|i| ((i * 37 % 23) as f64, (i * 17 % 19) as f64)).collect();
        let segments: Vec<Segment> = (0..11).map(|i| (i, i + 1)).collect();
        for rule in ALL {
            let count = count_crossings(&points, &segments, rule, usize::MAX);
            let (sin, cos) = 0.7_f64.sin_cos();
            let moved: Vec<Point> =
                points.iter().map(|&(x, y)| (x * cos - y * sin + 90., x * sin + y * cos - 40.)).collect();
            let mirrored: Vec<Point> = points.iter().map(|&(x, y)| (-x, y)).collect();
            assert!(count > 0);
            assert_eq!(count, count_crossings(&moved, &segments, rule, usize::MAX));
            assert_eq!(count, count_crossings(&mirrored, &segments, rule, usize::MAX));
            assert_eq!(1, count_crossings(&points, &segments, rule, 1));
        }
    }

    #[test]
    fn nonbonded_distance() {
        let points = [(0., 0.), (1., 0.), (1., 2.), (9., 9.)];
        assert_eq!(min_nonbonded_distance(&points, &[(1, 0), (1, 2)]), 5f64.sqrt());
        assert_eq!(min_nonbonded_distance(&points[..2], &[(0, 1)]), f64::INFINITY);
        assert_eq!(min_nonbonded_distance(&[], &[]), f64::INFINITY);
        assert_eq!(min_nonbonded_distance(&[(1., 1.), (1., 1.)], &[]), 0.0);
    }
}
