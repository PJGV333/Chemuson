//! Las formas de los orbitales, calculadas de la función de onda.
//!
//! Un orbital no es un dibujo con lóbulos: es una función. Aquí cada
//! contorno sale de la función de onda hidrogenoide —su parte radial por su
//! armónico esférico real— y es la **línea de nivel** de esa función en un
//! plano, la misma que se dibuja en los libros: `|ψ| = c`, con `c` una
//! fracción fija del máximo. El signo de ψ separa los lóbulos y es lo que se
//! dibuja como fase.
//!
//! Los de enlace no se componen a mano juntando lóbulos: se calculan como lo
//! que son, la suma y la resta de las funciones de los dos átomos. Por eso
//! el σ sale con su nube entre los núcleos y el σ* con su nodo en medio, sin
//! que nadie los coloque ahí.
//!
//! Lo que no cabe en un plano —los orbitales f de ocho lóbulos entre ejes—
//! no se finge: se dibuja el corte que los enseña y queda dicho cuál es.
use std::collections::HashMap;

use kurbo::{BezPath, Point};

/// Un lóbulo: su contorno, el signo de la función dentro de él y hasta dónde
/// llega, en partes del radio mayor del orbital.
pub struct Lobe {
    pub path: BezPath,
    pub positive: bool,
    pub reach: f64,
}

/// Lado de la malla sobre la que se busca la línea de nivel.
const GRID: usize = 240;
/// La línea de nivel, en fracción del máximo de |ψ| en el plano. Es el
/// mismo criterio para todos: así los tamaños relativos significan algo.
///
/// Subirlo no estrecha un lóbulo: la forma de `ψ` no depende de la escala
/// radial, así que un contorno más alto da la misma figura más pequeña y
/// algo más ahuecada por dentro. Lo que se dibuja ancho es ancho.
const LEVEL: f64 = 0.10;

/// La función de onda de cada familia en su plano de corte, sin normalizar.
/// `(x, y)` están en radios de Bohr, con la `y` hacia arriba.
///
/// Las partes radiales son de Slater —sin nodo radial—, que es la base
/// mínima con la que se dibujan los orbitales: `e^-r` para el 1s,
/// `r·e^(−r/2)` para el 2s y el 2p, `r²·e^(−r/3)` para el 3d y
/// `r³·e^(−r/4)` para el 4f. Las angulares son los armónicos esféricos
/// reales, escritos en el plano del corte.
///
/// Un híbrido spⁿ es `(s + λ·p)/√(1+λ²)` con λ = 1, √2 y √3. Como las dos
/// partes radiales son la misma, lo que queda es la forma angular
/// `1 + λ·cos θ`: el sp se anula justo en el eje de atrás y no tiene lóbulo
/// posterior, el sp² lo abre hasta 135° y el sp³ hasta 125°. Cuanto más
/// carácter s, más dirigido el híbrido; es lo que se enseña, y aquí sale de
/// la función en lugar de dibujarse a mano.
pub fn wave(family: &str, x: f64, y: f64) -> f64 {
    let r = x.hypot(y);
    if r < 1e-9 {
        return if family == "s" { 1.0 } else { 0.0 };
    }
    // En los cortes que contienen el eje z, `y` es z y `x` es la dirección
    // en el plano ecuatorial: cos θ = y/r, sin θ cos φ = x/r.
    let (c, s) = (y / r, x / r);
    let two = r * (-r / 2.0).exp();
    let d3 = r * r * (-r / 3.0).exp();
    let f4 = r * r * r * (-r / 4.0).exp();
    let hybrid = |weight: f64| two * (1.0 + weight * c) / (1.0 + weight * weight).sqrt();
    match family {
        "s" => (-r).exp(),
        "p" => two * c,
        // dx²−y² en su plano: cos 2φ con φ medido desde la horizontal.
        "d" => d3 * (s * s - c * c),
        // dz²: 3cos²θ − 1.
        "dz2" => d3 * (3.0 * c * c - 1.0),
        // fz³: 5cos³θ − 3cos θ.
        "fz3" => f4 * (5.0 * c * c * c - 3.0 * c),
        // fxz²: (5cos²θ − 1) sin θ cos φ.
        "fxz2" => f4 * (5.0 * c * c - 1.0) * s,
        // fx(x²−3y²) en el plano ecuatorial: cos 3φ.
        "f" => f4 * (s * s * s - 3.0 * s * c * c),
        // fz(x²−y²) y fxyz sólo se ven fuera de los planos de los ejes: el
        // corte que se dibuja es el que contiene el eje z y una diagonal.
        "fzx2y2" | "fxyz" => f4 * c * s * s * 2.0,
        "sp_lobe" => hybrid(1.0),
        "sp2_lobe" => hybrid(2.0_f64.sqrt()),
        "sp3_lobe" => hybrid(3.0_f64.sqrt()),
        _ => 0.0,
    }
}

/// Punto de partida del tamaño de la caja, en radios de Bohr. Si la función
/// todavía vale algo en el borde, la caja crece sola: un contorno cortado
/// por el borde no es un lóbulo, es un trozo.
fn span(family: &str) -> f64 {
    match family {
        "s" => 5.0,
        "p" | "sp_lobe" | "sp2_lobe" | "sp3_lobe" => 12.0,
        "d" | "dz2" => 20.0,
        _ => 32.0,
    }
}

/// Dos átomos a la distancia de un enlace, cada uno con su función, sumados
/// o restados. Las distancias son las de un enlace de verdad: 2,9 radios de
/// Bohr entre dos carbonos unidos por un enlace sencillo —1,54 Å— y 2,5 para
/// el doble, que es donde vive el π.
fn sigma_field(same_phase: bool, x: f64, y: f64) -> f64 {
    let half = 2.9 / 2.0;
    // Cada híbrido apunta al otro: el eje del dibujo es el de la x, y la
    // función se escribe con su eje en la y, así que se cambian.
    let left = wave("sp_lobe", y, x + half);
    let right = wave("sp_lobe", y, -(x - half));
    if same_phase {
        left + right
    } else {
        left - right
    }
}

fn pi_field(same_phase: bool, x: f64, y: f64) -> f64 {
    let half = 2.5 / 2.0;
    // Dos p paralelos, perpendiculares al eje del enlace.
    let left = wave("p", x + half, y);
    let right = wave("p", x - half, y);
    if same_phase {
        left + right
    } else {
        left - right
    }
}

/// Los lóbulos de un orbital atómico o de un híbrido.
pub fn lobes(family: &str) -> Vec<Lobe> {
    let reach = span(family);
    contours(reach, LEVEL, |x, y| wave(family, x, y))
}

/// Los lóbulos de un orbital de enlace: `sigma`/`sigma_star` con dos
/// híbridos sp enfrentados, `pi`/`pi_star` con dos p paralelos.
pub fn bonding(kind: &str) -> Vec<Lobe> {
    match kind {
        "sigma" => contours(8.0, LEVEL, |x, y| sigma_field(true, x, y)),
        "sigma_star" => contours(8.0, LEVEL, |x, y| sigma_field(false, x, y)),
        "pi" => contours(8.0, LEVEL, |x, y| pi_field(true, x, y)),
        "pi_star" => contours(8.0, LEVEL, |x, y| pi_field(false, x, y)),
        _ => Vec::new(),
    }
}

/// La línea de nivel de una función en un cuadrado, por cuadrículas: se
/// miran los cuatro lados de cada celda, se marca por dónde cruza el nivel y
/// se encadenan los trozos. Sale un contorno cerrado por lóbulo.
fn contours(start: f64, fraction: f64, field: impl Fn(f64, f64) -> f64) -> Vec<Lobe> {
    // La caja crece hasta que la función ya no vale nada en el borde.
    let mut reach = start;
    let (values, level) = loop {
        let step = 2.0 * reach / GRID as f64;
        let mut values = vec![0.0; (GRID + 1) * (GRID + 1)];
        let mut largest = 0.0_f64;
        for j in 0..=GRID {
            for i in 0..=GRID {
                let (x, y) = (-reach + i as f64 * step, -reach + j as f64 * step);
                let value = field(x, y);
                values[j * (GRID + 1) + i] = value;
                largest = largest.max(value.abs());
            }
        }
        if largest < 1e-12 {
            return Vec::new();
        }
        let level = largest * fraction;
        let border = (0..=GRID)
            .flat_map(|i| {
                [
                    values[i],
                    values[GRID * (GRID + 1) + i],
                    values[i * (GRID + 1)],
                    values[i * (GRID + 1) + GRID],
                ]
            })
            .fold(0.0_f64, |most, v| most.max(v.abs()));
        if border < level * 0.98 || reach > start * 8.0 {
            break (values, level);
        }
        reach *= 1.35;
    };
    let step = 2.0 * reach / GRID as f64;
    let at = |i: usize, j: usize| (-reach + i as f64 * step, -reach + j as f64 * step);
    let mut lobes = Vec::new();
    for positive in [true, false] {
        let threshold = if positive { level } else { -level };
        let inside = |v: f64| if positive { v >= threshold } else { v <= threshold };
        for ring in trace(&values, at, step, threshold, &inside) {
            let reach_of = ring.iter().map(|p| p.to_vec2().hypot()).fold(0.0_f64, f64::max);
            lobes.push(Lobe { path: smooth(&ring), positive, reach: reach_of });
        }
    }
    // Normalizados al mayor, y ordenados de arriba a la izquierda, para que
    // el reparto en partes sea el mismo en cada ejecución.
    let widest = lobes.iter().map(|l| l.reach).fold(0.0_f64, f64::max).max(1e-9);
    for lobe in &mut lobes {
        lobe.path.apply_affine(kurbo::Affine::scale(1.0 / widest));
        lobe.reach /= widest;
    }
    lobes.sort_by(|a, b| {
        let (p, q) = (centroid(&a.path), centroid(&b.path));
        q.y.total_cmp(&p.y).then(p.x.total_cmp(&q.x))
    });
    lobes
}

fn centroid(path: &BezPath) -> Point {
    use kurbo::Shape;
    path.bounding_box().center()
}

/// Encadena los cruces del nivel celda a celda. Devuelve cada contorno
/// cerrado como una lista de puntos en orden.
fn trace(
    values: &[f64],
    at: impl Fn(usize, usize) -> (f64, f64),
    step: f64,
    threshold: f64,
    inside: &impl Fn(f64) -> bool,
) -> Vec<Vec<Point>> {
    let value = |i: usize, j: usize| values[j * (GRID + 1) + i];
    // Cada segmento va de un punto a otro; se guardan por extremo para
    // poder encadenarlos.
    let key = |p: Point| ((p.x / (step * 1e-3)).round() as i64, (p.y / (step * 1e-3)).round() as i64);
    let cut = |a: (f64, f64), va: f64, b: (f64, f64), vb: f64| -> Point {
        let t = ((threshold - va) / (vb - va)).clamp(0.0, 1.0);
        // La y del dibujo va hacia abajo; la del cálculo, hacia arriba.
        Point::new(a.0 + (b.0 - a.0) * t, -(a.1 + (b.1 - a.1) * t))
    };
    let mut segments: Vec<(Point, Point)> = Vec::new();
    for j in 0..GRID {
        for i in 0..GRID {
            let corners = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)];
            let vs: Vec<f64> = corners.iter().map(|(a, b)| value(*a, *b)).collect();
            let state: Vec<bool> = vs.iter().map(|v| inside(*v)).collect();
            let mut crossings: Vec<Point> = Vec::new();
            for side in 0..4 {
                let next = (side + 1) % 4;
                if state[side] != state[next] {
                    crossings.push(cut(
                        at(corners[side].0, corners[side].1),
                        vs[side],
                        at(corners[next].0, corners[next].1),
                        vs[next],
                    ));
                }
            }
            if crossings.len() == 2 {
                segments.push((crossings[0], crossings[1]));
            } else if crossings.len() == 4 {
                // Celda ambigua: se parte por el camino corto.
                segments.push((crossings[0], crossings[1]));
                segments.push((crossings[2], crossings[3]));
            }
        }
    }
    // Encadenar.
    let mut ends: HashMap<(i64, i64), Vec<usize>> = HashMap::new();
    for (index, (a, b)) in segments.iter().enumerate() {
        ends.entry(key(*a)).or_default().push(index);
        ends.entry(key(*b)).or_default().push(index);
    }
    let mut used = vec![false; segments.len()];
    let mut rings = Vec::new();
    for start in 0..segments.len() {
        if used[start] {
            continue;
        }
        used[start] = true;
        let mut ring = vec![segments[start].0, segments[start].1];
        loop {
            let tail = *ring.last().expect("no está vacío");
            let Some(candidates) = ends.get(&key(tail)) else { break };
            let Some(next) = candidates.iter().copied().find(|index| !used[*index]) else { break };
            used[next] = true;
            let (a, b) = segments[next];
            ring.push(if key(a) == key(tail) { b } else { a });
            if key(*ring.last().expect("no está vacío")) == key(ring[0]) {
                break;
            }
        }
        if ring.len() > 8 {
            rings.push(ring);
        }
    }
    rings
}

/// Pasa una curva suave por los puntos del contorno y la cierra.
fn smooth(points: &[Point]) -> BezPath {
    let mut path = BezPath::new();
    let keep = 1.max(points.len() / 40);
    let thinned: Vec<Point> = points.iter().step_by(keep).copied().collect();
    if thinned.len() < 4 {
        return path;
    }
    let at = |i: isize| thinned[i.rem_euclid(thinned.len() as isize) as usize];
    path.move_to(thinned[0]);
    for i in 0..thinned.len() as isize {
        let (before, a, b, after) = (at(i - 1), at(i), at(i + 1), at(i + 2));
        let c1 = Point::new(a.x + (b.x - before.x) / 6.0, a.y + (b.y - before.y) / 6.0);
        let c2 = Point::new(b.x - (after.x - a.x) / 6.0, b.y - (after.y - a.y) / 6.0);
        path.curve_to(c1, c2, b);
    }
    path.close_path();
    path
}

/// Cuántos lóbulos tiene cada familia según su función.
pub fn lobe_count(family: &str) -> usize {
    lobes(family).len()
}
