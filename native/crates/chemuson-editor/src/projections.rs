//! Proyecciones de Haworth y Fischer y conformaciones silla.
//!
//! Son dibujos convencionales: no llevan cuñas, así que no declaran R/S.

use std::collections::BTreeSet;

use chemuson_document::{fischer, Atom, AtomId, Bond, BondStyle, Document};

type Site = (f64, f64);

fn atom(d: &mut Document, label: &str, (x, y): Site) -> AtomId {
    let mut atom = Atom::new(label, x, y);
    atom.is_explicit = label != "C";
    d.add_atom(atom)
}

fn bond(d: &mut Document, a: AtomId, b: AtomId, bold: bool) {
    let mut bond = Bond::new(a, b);
    if bold {
        bond.style = BondStyle::Bold;
    }
    d.add_bond(bond);
}

fn ring(d: &mut Document, sites: &[Site], oxygen: bool, bold: &[usize]) -> Vec<AtomId> {
    let label = |i| if oxygen && i == 0 { "O" } else { "C" };
    let ids: Vec<AtomId> = sites.iter().enumerate().map(|(i, site)| atom(d, label(i), *site)).collect();
    for i in 0..ids.len() {
        bond(d, ids[i], ids[(i + 1) % ids.len()], bold.contains(&i));
    }
    ids
}

/// Contorno de la piranosa vista en perspectiva: un hexágono achatado con el
/// oxígeno al fondo a la derecha y el borde de delante abajo. El orden es el
/// de la numeración: O, C1, C2, C3, C4, C5.
const PYRANOSE: [Site; 6] =
    [(0.50, -0.60), (1.00, 0.00), (0.50, 0.40), (-0.50, 0.40), (-1.00, 0.00), (-0.50, -0.60)];
/// La furanosa, con el oxígeno al fondo y los cuatro carbonos por delante.
const FURANOSE: [Site; 5] = [(0.00, -0.50), (0.85, -0.10), (0.52, 0.42), (-0.52, 0.42), (-0.85, -0.10)];

/// Haworth de un anillo de 5 o 6 con sustituyentes `(carbono, etiqueta, arriba)`.
///
/// En este convenio los sustituyentes salen rectos hacia arriba o hacia abajo
/// del plano del anillo: esa vertical es lo que dice de qué cara está cada
/// grupo. Ni se inclinan para hacer sitio ni se reparten alrededor del
/// carbono, porque entonces el dibujo dejaría de decirlo.
pub fn haworth(d: &mut Document, size: usize, groups: &[(usize, &str, bool)], length: f64) {
    let raw: &[Site] = if size == 5 { &FURANOSE } else { &PYRANOSE };
    let side = |i: usize| {
        let (a, b) = (raw[i], raw[(i + 1) % raw.len()]);
        (a.0 - b.0).hypot(a.1 - b.1)
    };
    let n = raw.len() as f64;
    let scale = length * n / (0..raw.len()).map(side).sum::<f64>();
    let center = raw.iter().fold((0.0, 0.0), |c, p| (c.0 + p.0 / n, c.1 + p.1 / n));
    let sites: Vec<Site> =
        raw.iter().map(|(x, y)| ((x - center.0) * scale, (y - center.1) * scale)).collect();
    let ids = ring(d, &sites, true, &[1, 2, 3]);
    // Los grupos acaban en dos alturas por cara: la de fuera para los
    // carbonos del fondo y una más corta para los de delante, que están casi
    // en la misma vertical. Así se ve de un vistazo de qué cara está cada uno
    // y dos rótulos vecinos no se montan.
    let highest = sites.iter().map(|p| p.1).fold(f64::MAX, f64::min);
    let lowest = sites.iter().map(|p| p.1).fold(f64::MIN, f64::max);
    let middle = (highest + lowest) / 2.0;
    let axis = sites.iter().map(|p| p.0).sum::<f64>() / sites.len() as f64;
    // Dos carbonos de la misma cara pueden caer en la misma vertical —el de
    // delante y el del fondo del mismo lado—, y entonces el de delante
    // atravesaría el vértice del otro. Cuando pasa, el sustituyente se
    // inclina hacia afuera: sigue leyéndose arriba o abajo, que es lo que
    // tiene que decir, y deja de pisar nada.
    // Dos segmentos que se cortan por dentro. Un sustituyente que cruza un
    // lado del anillo se lee fatal: parece que sale del otro lado.
    let crosses = |from: Site, to: Site, a: Site, b: Site| {
        let d1 = (to.0 - from.0, to.1 - from.1);
        let d2 = (b.0 - a.0, b.1 - a.1);
        let den = d1.0 * d2.1 - d1.1 * d2.0;
        if den.abs() < 1e-9 {
            return false;
        }
        let t = ((a.0 - from.0) * d2.1 - (a.1 - from.1) * d2.0) / den;
        let u = ((a.0 - from.0) * d1.1 - (a.1 - from.1) * d1.0) / den;
        (0.02..0.98).contains(&t) && (0.02..0.98).contains(&u)
    };
    let clear = |ends: &[Site], from: Site, to: Site| {
        let (vx, vy) = (to.0 - from.0, to.1 - from.1);
        let span = vx.hypot(vy);
        let far_from_ring = sites.iter().all(|site| {
            if (site.0 - from.0).abs() < 0.01 && (site.1 - from.1).abs() < 0.01 {
                return true;
            }
            let t = (((site.0 - from.0) * vx + (site.1 - from.1) * vy) / (span * span)).clamp(0.0, 1.0);
            (from.0 + vx * t - site.0).hypot(from.1 + vy * t - site.1) > length * 0.35
        });
        let far_from_others = ends.iter().all(|other| (other.0 - to.0).hypot(other.1 - to.1) > length * 0.55);
        // El final tampoco puede caer encima de un lado del anillo: mirar
        // sólo los vértices dejaba que un grupo acabara sobre el borde del
        // fondo, que es lo que le pasaba al OH de C3 en las glucosas.
        let off_the_edges = (0..sites.len()).all(|i| {
            let (a, b) = (sites[i], sites[(i + 1) % sites.len()]);
            if (a.0 - from.0).abs() < 0.01 && (a.1 - from.1).abs() < 0.01 {
                return true;
            }
            if (b.0 - from.0).abs() < 0.01 && (b.1 - from.1).abs() < 0.01 {
                return true;
            }
            let (ex, ey) = (b.0 - a.0, b.1 - a.1);
            let t = (((to.0 - a.0) * ex + (to.1 - a.1) * ey) / (ex * ex + ey * ey)).clamp(0.0, 1.0);
            (a.0 + ex * t - to.0).hypot(a.1 + ey * t - to.1) > length * 0.28
        });
        // Y no cruza ningún lado del anillo, que era el defecto del OH de C3
        // en las glucosas: se iba de lado y atravesaba el borde del fondo.
        let over_the_ring = (0..sites.len()).any(|i| {
            let (a, b) = (sites[i], sites[(i + 1) % sites.len()]);
            let touches = |p: Site| (p.0 - from.0).abs() < 0.01 && (p.1 - from.1).abs() < 0.01;
            !touches(a) && !touches(b) && crosses(from, to, a, b)
        });
        far_from_ring && far_from_others && off_the_edges && !over_the_ring
    };
    let mut ends: Vec<Site> = Vec::new();
    for (carbon, _, up) in groups {
        let site = sites[*carbon];
        let behind = site.1 < middle;
        // Lo que cabe: hasta el borde de enfrente del anillo, dejando aire.
        // Un grupo que sale por el lado de fuera tiene todo el sitio del
        // mundo; el que sale hacia dentro llega hasta poco antes del borde
        // del fondo, para no echársele encima.
        let room = if *up { site.1 - highest } else { lowest - site.1 };
        let reach = if behind == *up { length } else { (room - length * 0.45).clamp(length * 0.65, length) };
        // Medido desde **su** carbono, no desde el extremo del anillo. Un
        // grupo que sube desde un carbono de delante tiene justo encima el
        // del fondo: si se le da la altura del anillo entero, o lo atraviesa
        // o hay que torcerlo hasta que cruza un lado. Corto y recto se lee
        // de un vistazo y no pisa nada; es como lo dibujan los libros.
        let y = if *up { site.1 - reach } else { site.1 + reach };
        let away = if site.0 < axis { -1.0 } else { 1.0 };
        // Primero recto, que es como se lee mejor; si no cabe, inclinado
        // hacia afuera, y como último recurso hacia dentro. Las
        // inclinaciones van de menos a más para no torcerlo más de lo justo.
        // Un grupo largo sale recto, que es como mejor se lee. Uno corto
        // —el que sube desde un carbono de delante o baja desde uno del
        // fondo— se aparta un poco hacia afuera: recto se le echaría encima
        // al lado del anillo que tiene justo detrás.
        let short = behind != *up;
        let leans: &[f64] = if short { &[0.25, 0.0, 0.45, 0.6] } else { &[0.0, 0.45, 0.7, 0.95] };
        let chosen = leans
            .iter()
            .flat_map(|lean| [away * lean * length, -away * lean * length])
            .map(|dx| (site.0 + dx, y))
            .find(|end| clear(&ends, site, *end))
            .unwrap_or((site.0, y));
        ends.push(chosen);
    }
    let ends: Vec<(usize, Site)> = groups.iter().map(|(carbon, _, _)| *carbon).zip(ends).collect();
    for ((carbon, label, _), (_, end)) in groups.iter().zip(ends) {
        let id = atom(d, label, end);
        bond(d, ids[*carbon], id, false);
    }
}

/// D-glucopiranosa; el anómero β lleva arriba el OH de C1.
pub fn glucose(d: &mut Document, beta: bool, length: f64) {
    let groups = [(1, "OH", beta), (2, "OH", false), (3, "OH", true), (4, "OH", false), (5, "CH2OH", true)];
    haworth(d, 6, &groups, length);
}

/// D-ribofuranosa β, el azúcar del ARN.
pub fn ribose(d: &mut Document, length: f64) {
    haworth(d, 5, &[(1, "OH", true), (2, "OH", false), (3, "OH", false), (4, "CH2OH", true)], length);
}

/// Ciclohexano en silla; `flipped` es la otra conformación.
pub fn chair(d: &mut Document, flipped: bool, length: f64) {
    let base = [(-1.35, 0.35), (-0.80, -0.55), (0.15, -0.25), (1.10, -0.55), (0.55, 0.35), (-0.35, 0.05)];
    let mirror = if flipped { -length } else { length };
    let sites = base.map(|(x, y)| (x * length, y * mirror));
    let middle = sites.iter().map(|p| p.1).sum::<f64>() / 6.0;
    let threshold = middle + 0.9 * length * 0.05;
    let front: Vec<usize> =
        (0..6).filter(|i| (sites[*i].1 + sites[(i + 1) % 6].1) / 2.0 > threshold).collect();
    ring(d, &sites, false, &front);
}

/// Ciclohexano en bote. Las dos proas quedan arriba, a los lados, y entre
/// ellas el borde del fondo; el de delante va debajo, más ancho y en negrita.
/// El dibujo no es centrosimétrico como el de la silla: el bote tiene plano
/// de simetría, y por eso las dos puntas suben las dos.
const BOAT: [Site; 6] =
    [(-1.25, -0.55), (-0.45, -0.15), (0.45, -0.15), (1.25, -0.55), (0.62, 0.35), (-0.62, 0.35)];

/// Ciclohexano en bote; `length` es el lado nominal.
pub fn boat(d: &mut Document, length: f64) {
    let side = |i: usize| {
        let (a, b) = (BOAT[i], BOAT[(i + 1) % 6]);
        (a.0 - b.0).hypot(a.1 - b.1)
    };
    let scale = length * 6.0 / (0..6).map(side).sum::<f64>();
    let sites: Vec<Site> = BOAT.iter().map(|(x, y)| (x * scale, y * scale)).collect();
    ring(d, &sites, false, &[4]);
}

/// Caballete: dos carbonos unidos por un enlace que va hacia el fondo, con
/// tres sustituyentes cada uno a 120°. `staggered` los pone alternados —el de
/// delante abre hacia abajo y el del fondo hacia arriba—; si no, eclipsados.
///
/// Es una conformación, no una configuración: el dibujo dice cómo están
/// girados los dos carbonos, no declara R ni S.
pub fn sawhorse(d: &mut Document, front: &[&str; 3], back: &[&str; 3], staggered: bool, length: f64) {
    // El enlace central se dibuja más largo que los demás: es lo que da la
    // sensación de profundidad y lo que deja sitio a los seis sustituyentes.
    // Eclipsado hace falta más sitio, porque los de atrás caen justo detrás
    // de los de delante; su longitud es convenio gráfico, no una medida.
    let axis = length * if staggered { 1.9 } else { 2.6 };
    let (dx, dy) = (axis * 0.866, axis * 0.5);
    let (first, second) = ((-dx / 2.0, dy / 2.0), (dx / 2.0, -dy / 2.0));
    let (a, b) = (atom(d, "C", first), atom(d, "C", second));
    bond(d, a, b, false);
    // El de delante abre hacia abajo; el del fondo, hacia arriba si están
    // alternados y como el de delante si están eclipsados.
    let down = [(0.0, -1.0), (-0.866, 0.5), (0.866, 0.5)];
    let up = [(0.0, 1.0), (0.866, -0.5), (-0.866, -0.5)];
    // Eclipsados los dos carbonos llevan las mismas direcciones, giradas 30°
    // para que ninguna caiga encima del enlace central y se vean las seis.
    let flat = [(0.5, -0.866), (-1.0, 0.0), (0.5, 0.866)];
    let (ahead, behind) = if staggered { (down, up) } else { (flat, flat) };
    for (center, at, labels, turns) in [(a, first, front, ahead), (b, second, back, behind)] {
        for (label, (ux, uy)) in labels.iter().zip(turns) {
            let end = atom(d, label, (at.0 + ux * length, at.1 + uy * length));
            bond(d, center, end, false);
        }
    }
}

/// Cadena de Fischer: grupos de los extremos y lado del OH de cada carbono.
pub fn fischer(d: &mut Document, top: &str, right: &[bool], bottom: &str, length: f64) {
    // Algo más largo que un enlace normal, para que quepan H y OH a los
    // lados sin apretarse, pero a la misma escala que el resto: una Fischer
    // se pega en un dibujo que ya existe.
    let step = length * 1.15;
    let height = (right.len() + 1) as f64 * step;
    let mut previous = atom(d, top, (0.0, -height / 2.0));
    for (i, oh_right) in right.iter().enumerate() {
        let y = -height / 2.0 + (i + 1) as f64 * step;
        let center = atom(d, "C", (0.0, y));
        d.edit_atom(center, |atom| atom.is_explicit = true);
        bond(d, previous, center, false);
        for (label, sign) in [("OH", 1.0), ("H", -1.0)] {
            let sign: f64 = if *oh_right { sign } else { -sign };
            let end = atom(d, label, (sign * step, y));
            bond(d, center, end, false);
        }
        previous = center;
    }
    let last = atom(d, bottom, (0.0, height / 2.0));
    bond(d, previous, last, false);
}

/// Declara que esos átomos —todos si no se dice cuáles— se leen por el convenio de Fischer, con la
/// cadena en los enlaces que ahora están verticales. Si ya lo estaban y no hay más, deja de hacerlo.
/// Los átomos no se mueven.
pub fn read_as_fischer(d: &mut Document, atoms: &BTreeSet<AtomId>) -> Result<&'static str, &'static str> {
    let only = Some(atoms).filter(|atoms| !atoms.is_empty());
    let graph = d.graph();
    let shaped = fischer::candidates(graph);
    let chain: BTreeSet<_> = fischer::unread(graph, only).iter().flat_map(|atom| shaped[atom]).collect();
    if !chain.is_empty() {
        d.begin("Leer como Fischer");
        for id in chain {
            d.edit_bond(id, |bond| bond.projection = Some(fischer::FISCHER.to_owned()));
        }
        d.commit();
        return Ok("Se lee como proyección de Fischer");
    }
    let all: BTreeSet<AtomId> = graph.atoms().map(|atom| atom.id).collect();
    let declared = fischer::declared(graph, only.unwrap_or(&all));
    if declared.is_empty() {
        return Err("No hay ningún centro sin configuración con su cadena vertical y lo demás a los lados");
    }
    d.begin("Dejar de leer como Fischer");
    for id in declared {
        d.edit_bond(id, |bond| bond.projection = None);
    }
    d.commit();
    Ok("Ya no se lee como proyección de Fischer")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn projections_are_whole_molecules() {
        type Build = fn(&mut Document);
        let cases: [(Build, usize, usize); 5] = [
            (|d| glucose(d, true, 40.0), 11, 11),
            (|d| ribose(d, 40.0), 9, 9),
            (|d| chair(d, false, 40.0), 6, 6),
            (|d| fischer(d, "CHO", &[true, false, true, true], "CH2OH", 40.0), 14, 13),
            (|d| haworth(d, 5, &[], 40.0), 5, 5),
        ];
        for (build, atoms, bonds) in cases {
            let mut d = Document::new();
            d.begin("Plantilla");
            build(&mut d);
            d.commit();
            assert_eq!((d.graph().atoms().len(), d.graph().bonds().len()), (atoms, bonds));
            for a in d.graph().atoms() {
                for b in d.graph().atoms().filter(|b| b.id > a.id) {
                    assert!((a.x - b.x).hypot(a.y - b.y) > 15.0, "se solapan {} y {}", a.element, b.element);
                }
            }
        }
    }
}
