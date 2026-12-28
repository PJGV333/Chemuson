//! Geometría conjunta de los enlaces que concurren en un vértice.
//!
//! Un enlace dibujado por su cuenta termina donde está el átomo, y ahí se
//! acaba su trazo: entre dos enlaces que se encuentran queda una muesca
//! blanca, y un extremo redondo asoma por fuera del contorno. La solución
//! editorial es tratar el vértice como una pieza: los trazos se cortan a
//! escuadra y el hueco que dejan se cierra con el inglete de sus bordes.
//!
//! Aquí sólo hay geometría. No se consulta el grafo químico, no se mueve
//! ningún átomo y el resultado no depende del orden de dibujo ni de los
//! identificadores: dos vértices iguales girados dan la misma figura girada.

use chemuson_document::Point;

/// Un trazo que llega al vértice, visto desde el vértice.
#[derive(Clone, Copy, Debug)]
pub struct Arm {
    /// Hacia dónde se va el enlace, normalizado.
    pub u: Point,
    /// Media anchura del trazo junto al vértice.
    pub half: f64,
    /// A qué distancia del vértice empieza el trazo. Un enlace grueso se
    /// retira un poco para no sobresalir del fino con el que se junta.
    pub cut: f64,
    /// El trazo termina de verdad en este vértice. Un rayado, que empieza
    /// separado, cuenta para el orden angular pero no se une a nada.
    pub joins: bool,
}

/// Cuánto puede alargarse un inglete antes de convertirse en una púa, medido
/// en medias anchuras de trazo. La distancia del pico al vértice es
/// `media anchura / sen(ángulo/2)`, así que el límite dice a partir de qué
/// ángulo se corta en bisel: con 2,2 se conservan los ingletes de 54° en
/// adelante —los de la química de siempre: 60°, 90°, 109°, 120°— y se biselan
/// los más cerrados, donde el pico se iba muy por delante del vértice.
///
/// El valor anterior, 4,0, dejaba pasar ingletes de hasta 3,86 medias
/// anchuras a 30°: una púa que el propietario y el auditor señalaron como
/// peor que el extremo redondo de antes.
const MITER_LIMIT: f64 = 2.2;

fn add(p: Point, d: Point, t: f64) -> Point {
    Point::new(p.x + d.x * t, p.y + d.y * t)
}
fn perp(a: Point) -> Point {
    Point::new(-a.y, a.x)
}
fn cross(a: Point, b: Point) -> f64 {
    a.x * b.y - a.y * b.x
}

/// Ángulo de un vector en [0, 2π).
fn angle_of(u: Point) -> f64 {
    let a = u.y.atan2(u.x);
    if a < 0.0 {
        a + std::f64::consts::TAU
    } else {
        a
    }
}

/// Dónde se cortan las rectas `p + s·d` y `q + t·e`.
fn meet(p: Point, d: Point, q: Point, e: Point) -> Option<Point> {
    let denominator = cross(d, e);
    if denominator.abs() < 1e-9 {
        return None;
    }
    let s = cross(Point::new(q.x - p.x, q.y - p.y), e) / denominator;
    Some(add(p, d, s))
}

/// El inglete entre dos trazos consecutivos, o nada si el ángulo pide bisel.
///
/// El hueco entre `i` y `j` está del lado `+n` de `i` y del lado `-n` de `j`,
/// girando en sentido creciente del ángulo.
fn corner(center: Point, i: Arm, j: Arm) -> Option<Point> {
    let (ni, nj) = (perp(i.u), perp(j.u));
    let (ci, cj) = (add(add(center, i.u, i.cut), ni, i.half), add(add(center, j.u, j.cut), nj, -j.half));
    let point = meet(ci, i.u, cj, j.u)?;
    // Entre dos trazos casi paralelos la intersección se va lejos y el pico
    // sería una púa. En vez de quitarlo de golpe —que haría saltar la figura
    // al girar un enlace un grado— se acorta: el pico llega hasta donde dice
    // el límite y ahí se queda. Así, cerrando el ángulo poco a poco, la
    // unión cambia poco a poco. El límite es relativo al grosor, de manera
    // que la figura es la misma a cualquier escala.
    let far = center.distance(point);
    let limit = MITER_LIMIT * i.half.max(j.half);
    if far <= limit {
        return Some(point);
    }
    if far <= 1e-9 {
        return None;
    }
    let u = Point::new((point.x - center.x) / far, (point.y - center.y) / far);
    Some(add(center, u, limit))
}

/// Los dos extremos del corte a escuadra de un trazo, de derecha a izquierda.
///
/// `bleed` mete el relleno un poco por debajo del trazo. Dos figuras que se
/// tocan justo en una línea dejan un pelo claro al suavizar los bordes; media
/// pluma de solapamiento lo quita y no se sale del contorno, porque va en la
/// dirección del propio enlace y con su misma anchura.
fn cap(center: Point, arm: Arm, bleed: f64) -> (Point, Point) {
    let n = perp(arm.u);
    let base = add(center, arm.u, arm.cut + bleed * arm.half);
    (add(base, n, -arm.half), add(base, n, arm.half))
}

/// Envolvente convexa, por el método de la cadena monótona. El resultado no
/// depende del orden en que lleguen los puntos.
fn hull(mut points: Vec<Point>) -> Vec<Point> {
    points.sort_by(|a, b| (a.x, a.y).partial_cmp(&(b.x, b.y)).unwrap_or(std::cmp::Ordering::Equal));
    points.dedup_by(|a, b| a.distance(*b) < 1e-12);
    if points.len() < 3 {
        return Vec::new();
    }
    let mut out: Vec<Point> = Vec::with_capacity(points.len() * 2);
    for pass in 0..2 {
        let floor = out.len();
        let ordered: Vec<Point> =
            if pass == 0 { points.clone() } else { points.iter().rev().copied().collect() };
        for point in ordered {
            while out.len() >= floor + 2 {
                let (a, b) = (out[out.len() - 2], out[out.len() - 1]);
                if cross(Point::new(b.x - a.x, b.y - a.y), Point::new(point.x - a.x, point.y - a.y)) > 1e-12 {
                    break;
                }
                out.pop();
            }
            out.push(point);
        }
        out.pop();
    }
    out
}

/// La figura que cierra un vértice.
///
/// Se construye con los cortes a escuadra de los trazos que terminan en él y
/// con los ingletes de sus bordes, y se cierra por su envolvente: así sale una
/// figura simple —sin cruzarse consigo misma, sin agujeros— también cuando dos
/// enlaces salen casi en la misma dirección. Cubre el hueco entre los trazos y
/// no llega más lejos que el inglete, que a su vez tiene su límite.
///
/// Un trazo que no llega al vértice —un rayado empieza separado— cuenta para
/// el orden angular, pero ni aporta corte ni se le busca inglete.
///
/// Cuando al vértice llega **un solo** trazo recto y lo que tiene enfrente es
/// una cuña o un rayado, no hay dos bordes que ingletear: el corte a escuadra
/// se quedaría asomando por fuera de la silueta, que es justo lo que se vio
/// en `cuña-simple-30`. Ahí el remate es un redondeo controlado del ancho del
/// propio trazo, que es lo que había antes de la campaña y lo que se veía
/// mejor. En un extremo libre de verdad —un metilo, sin nada enfrente— no se
/// redondea nada: alargaría el enlace media pluma sin motivo.
pub fn patch(center: Point, arms: &[Arm], bleed: f64) -> Vec<Point> {
    let joining = arms.iter().filter(|arm| arm.joins).count();
    if joining == 1 && arms.len() >= 2 {
        let arm = arms.iter().find(|arm| arm.joins).expect("hay uno");
        return round_off(add(center, arm.u, arm.cut), arm.half, arm.u);
    }
    if joining < 2 {
        return Vec::new();
    }
    let mut order: Vec<usize> = (0..arms.len()).collect();
    // Por ángulo, que no depende de en qué orden llegaron ni de qué número
    // tenga cada átomo.
    order.sort_by(|a, b| {
        angle_of(arms[*a].u).partial_cmp(&angle_of(arms[*b].u)).unwrap_or(std::cmp::Ordering::Equal)
    });
    let mut points = Vec::new();
    for step in 0..order.len() {
        let (i, j) = (arms[order[step]], arms[order[(step + 1) % order.len()]]);
        if i.joins {
            let (a, b) = cap(center, i, bleed);
            points.push(a);
            points.push(b);
            // Los bordes del trazo también cuentan donde está el átomo, no
            // sólo donde el trazo empieza: un enlace grueso se retira un poco
            // para no asomar por delante del fino, y sin estos dos puntos la
            // figura corta el hombro del grueso en diagonal y deja una muesca
            // justo donde vuelve a empezar su tinta.
            let n = perp(i.u);
            points.push(add(center, n, i.half));
            points.push(add(center, n, -i.half));
        }
        if i.joins && j.joins {
            match corner(center, i, j) {
                Some(point) => points.push(point),
                // Sin inglete que valga, el hueco se cierra redondeando: un
                // bisel recto entre dos cortes a escuadra deja los picos de
                // los cortes asomando, y se ve el escalón. El redondeo es del
                // ancho del trazo más ancho de los dos, así que no se sale de
                // la silueta por ningún lado.
                None => points.extend(round_off(add(center, i.u, i.cut.min(j.cut)), i.half.max(j.half), i.u)),
            }
        }
    }
    hull(points)
}

/// Un remate redondo del ancho del trazo, como polígono.
///
/// Son suficientes puntos para que el borde siga leyéndose redondo ampliado
/// al 1600 %: el error de cuerda queda por debajo de media centésima del
/// radio.
fn round_off(center: Point, radius: f64, from: Point) -> Vec<Point> {
    if radius <= 1e-9 {
        return Vec::new();
    }
    const SIDES: usize = 48;
    // El primer punto va en la dirección de un enlace, no en la del eje de
    // coordenadas: así el redondeo gira con el dibujo en vez de quedarse
    // clavado al papel, y mover un átomo no cambia la figura de forma.
    let first = angle_of(from);
    (0..SIDES)
        .map(|i| {
            let angle = first + std::f64::consts::TAU * i as f64 / SIDES as f64;
            Point::new(center.x + radius * angle.cos(), center.y + radius * angle.sin())
        })
        .collect()
}
