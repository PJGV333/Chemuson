//! Lo que debe cumplir una unión de enlaces para estar bien dibujada.
//!
//! El propietario y un auditor independiente miraron con lupa los vértices
//! de la campaña anterior y nombraron ocho defectos: remates rectangulares
//! que asoman, muescas en el contorno, escalones de grosor, puntas de cuña
//! demasiado estrechas, pérdida de continuidad entre cuña y enlace, ingletes
//! demasiado largos, extremos cuadrados artificiales y mala separación
//! óptica en los rayados. Estas pruebas miden esas cosas sobre el dibujo
//! acabado.
//!
//! No se compara píxel a píxel con ninguna imagen guardada: se miden
//! propiedades del dibujo —cuántas piezas de tinta hay, hasta dónde llega,
//! cuántos arcos corta una circunferencia, cuánto cambia la figura al girar
//! un enlace un grado— que seguirán valiendo si cambia el estilo.

use chemuson_document::{Atom, Bond, BondStyle, Document, Point, Rect};
use chemuson_render::raster::{render, View};

/// Media ventana alrededor del vértice, en unidades del documento.
const HALF: f64 = 20.0;
/// Largo de los enlaces de prueba.
const LENGTH: f64 = 60.0;

/// Un vértice con los estilos y ángulos que se le pidan.
fn vertex(arms: &[(BondStyle, f64)], length: f64, pen: Option<f64>) -> Document {
    let mut document = Document::new();
    let center = document.add_atom(Atom::new("C", 0.0, 0.0));
    for (style, degrees) in arms {
        let r = degrees.to_radians();
        let far = document.add_atom(Atom::new("C", length * r.cos(), -length * r.sin()));
        let mut bond = Bond::new(center, far);
        bond.style = *style;
        bond.stroke_px = pen;
        document.add_bond(bond).expect("el enlace");
    }
    document
}

/// El dibujo ya rasterizado, para mirarlo punto por punto.
struct Shot {
    w: usize,
    h: usize,
    scale: f64,
    /// Cuánta tinta hay en cada punto, de 0 (papel) a 255 (tinta maciza).
    ink: Vec<u8>,
}

impl Shot {
    fn new(document: &Document, scale: f64) -> Shot {
        let scene = chemuson_render::build(document);
        let area = Rect::new(-HALF, -HALF, HALF * 2.0, HALF * 2.0);
        let view = View { origin: Point::new(area.x, area.y), scale };
        let (w, h) = ((area.w * scale) as u32, (area.h * scale) as u32);
        let pixmap = render(&scene, view, w, h, Some(chemuson_render::Color::WHITE)).expect("la imagen");
        let ink = pixmap.data().chunks_exact(4).map(|p| 255 - p[2]).collect();
        Shot { w: w as usize, h: h as usize, scale, ink }
    }

    /// Dónde cae el vértice, en puntos de la imagen.
    fn center(&self) -> (f64, f64) {
        (HALF * self.scale, HALF * self.scale)
    }

    fn at(&self, x: i64, y: i64) -> u8 {
        if x < 0 || y < 0 || x as usize >= self.w || y as usize >= self.h {
            return 0;
        }
        self.ink[y as usize * self.w + x as usize]
    }

    /// Lo más oscuro que hay junto a un punto. Un rayo que va casi paralelo
    /// al borde de una figura entra y sale de los puntos del borde por puro
    /// suavizado; mirando también al lado se mide la figura y no el
    /// rasterizado.
    fn ink_near(&self, x: f64, y: f64) -> u8 {
        let step = 0.04;
        let mut most = 0;
        for dy in [-step, 0.0, step] {
            for dx in [-step, 0.0, step] {
                most = most.max(self.ink_at(x + dx, y + dy));
            }
        }
        most
    }

    /// Tinta en un punto cualquiera, en unidades del documento.
    fn ink_at(&self, x: f64, y: f64) -> u8 {
        let (cx, cy) = self.center();
        self.at((cx + x * self.scale).round() as i64, (cy - y * self.scale).round() as i64)
    }

    /// Cuánta tinta hay dentro de un círculo alrededor del vértice, en
    /// unidades de superficie del documento.
    fn ink_within(&self, radius: f64) -> f64 {
        let (cx, cy) = self.center();
        let r = radius * self.scale;
        let mut sum = 0.0;
        for y in (cy - r).floor() as i64..=(cy + r).ceil() as i64 {
            for x in (cx - r).floor() as i64..=(cx + r).ceil() as i64 {
                let (dx, dy) = (x as f64 + 0.5 - cx, y as f64 + 0.5 - cy);
                if dx * dx + dy * dy <= r * r {
                    sum += f64::from(self.at(x, y)) / 255.0;
                }
            }
        }
        sum / (self.scale * self.scale)
    }

    /// Piezas de tinta sueltas dentro de un círculo alrededor del vértice.
    /// Una unión bien hecha es una sola pieza.
    fn pieces_within(&self, radius: f64, floor: u8) -> usize {
        let (cx, cy) = self.center();
        let r = (radius * self.scale) as i64;
        let (x0, y0) = ((cx as i64) - r, (cy as i64) - r);
        let side = (2 * r + 1) as usize;
        let inside = |i: usize, j: usize| {
            let (dx, dy) = (i as f64 - r as f64, j as f64 - r as f64);
            dx * dx + dy * dy <= (r * r) as f64
        };
        let mut seen = vec![false; side * side];
        let mut pieces = 0;
        for j in 0..side {
            for i in 0..side {
                if seen[j * side + i] || !inside(i, j) || self.at(x0 + i as i64, y0 + j as i64) < floor {
                    continue;
                }
                pieces += 1;
                let mut pending = vec![(i, j)];
                seen[j * side + i] = true;
                while let Some((i, j)) = pending.pop() {
                    for (di, dj) in [(1i64, 0i64), (-1, 0), (0, 1), (0, -1)] {
                        let (ni, nj) = (i as i64 + di, j as i64 + dj);
                        if ni < 0 || nj < 0 || ni as usize >= side || nj as usize >= side {
                            continue;
                        }
                        let (ni, nj) = (ni as usize, nj as usize);
                        if seen[nj * side + ni]
                            || !inside(ni, nj)
                            || self.at(x0 + ni as i64, y0 + nj as i64) < floor
                        {
                            continue;
                        }
                        seen[nj * side + ni] = true;
                        pending.push((ni, nj));
                    }
                }
            }
        }
        pieces
    }
}

/// Los pares de estilos que de verdad se juntan en un vértice. Dos cuñas
/// enfrentadas se tocan sólo por la punta y dejan papel a los lados a
/// propósito: ésas no entran donde se exige tinta maciza.
const MEETING: [(BondStyle, BondStyle); 5] = [
    (BondStyle::Plain, BondStyle::Plain),
    (BondStyle::Bold, BondStyle::Plain),
    (BondStyle::Bold, BondStyle::Bold),
    (BondStyle::Wedge, BondStyle::Plain),
    (BondStyle::Wedge, BondStyle::Bold),
];

const ANGLES: [f64; 9] = [15.0, 30.0, 45.0, 60.0, 90.0, 109.5, 120.0, 150.0, 180.0];

#[test]
fn a_vertex_is_a_single_piece_of_ink() {
    // Donde se juntan dos enlaces no hay dos manchas, hay una. Vale también
    // cuando uno de ellos es una cuña, que es el caso que se había quedado
    // suelto: el remate recto del enlace liso se quedaba por su cuenta.
    for (a, b) in MEETING {
        for angle in ANGLES {
            let shot = Shot::new(&vertex(&[(a, 0.0), (b, angle)], LENGTH, None), 40.0);
            let pieces = shot.pieces_within(1.2, 40);
            assert_eq!(pieces, 1, "{a:?} con {b:?} a {angle}° salen {pieces} manchas sueltas");
        }
    }
}

#[test]
fn no_white_gap_is_left_where_a_wedge_meets_a_bond() {
    // Ampliación de la prueba del hueco blanco a las combinaciones con cuña,
    // que es lo que pidió el auditor. Alrededor del vértice, dentro de media
    // pluma, hay tinta maciza y nada más.
    for (a, b) in MEETING {
        for angle in ANGLES {
            let shot = Shot::new(&vertex(&[(a, 0.0), (b, angle)], LENGTH, None), 40.0);
            let (cx, cy) = shot.center();
            let r = (0.3 * shot.scale) as i64;
            let mut pale = 0;
            for y in -r..=r {
                for x in -r..=r {
                    if x * x + y * y <= r * r && shot.at(cx as i64 + x, cy as i64 + y) < 128 {
                        pale += 1;
                    }
                }
            }
            assert_eq!(pale, 0, "hueco de {pale} puntos entre {a:?} y {b:?} a {angle}°");
        }
    }
}

#[test]
fn nothing_sticks_out_past_the_bonds() {
    // Ni púas, ni remates rectangulares asomando. Toda la tinta que no esté
    // dentro del ancho de un enlace tiene que estar a tiro del vértice: como
    // mucho, lo que mide el inglete más largo que se permite.
    let pen = chemuson_render::style::EDITORIAL;
    for angle in ANGLES {
        for styles in [(BondStyle::Plain, BondStyle::Plain), (BondStyle::Bold, BondStyle::Plain)] {
            let document = vertex(&[(styles.0, 0.0), (styles.1, angle)], LENGTH, None);
            let shot = Shot::new(&document, 24.0);
            let bands: Vec<(f64, f64, f64)> = document
                .graph()
                .bonds()
                .zip([0.0, angle])
                .map(|(bond, degrees)| {
                    let r = degrees.to_radians();
                    (r.cos(), r.sin(), pen.bond_width(bond) / 2.0)
                })
                .collect();
            let widest = bands.iter().map(|b| b.2).fold(0.0, f64::max);
            // Dos puntos de holgura por el suavizado del borde.
            let allowed = widest * 2.2 + 2.0 / shot.scale;
            let mut worst: (f64, f64, f64) = (0.0, 0.0, 0.0);
            let (cx, cy) = shot.center();
            let reach = (6.0 * shot.scale) as i64;
            for y in -reach..=reach {
                for x in -reach..=reach {
                    if shot.at(cx as i64 + x, cy as i64 + y) < 40 {
                        continue;
                    }
                    let (px, py) = (f64::from(x as i32) / shot.scale, -f64::from(y as i32) / shot.scale);
                    let far = (px * px + py * py).sqrt();
                    if far <= allowed || far > 6.0 {
                        continue;
                    }
                    // ¿Está dentro de la franja de algún enlace?
                    let inside = bands.iter().any(|(ux, uy, half)| {
                        let along = px * ux + py * uy;
                        let across = (px * uy - py * ux).abs();
                        along >= -0.05 && across <= half + 1.5 / shot.scale
                    });
                    if !inside && far > worst.0 {
                        worst = (far, px, py);
                    }
                }
            }
            assert!(
                worst.0 == 0.0,
                "a {angle}° con {styles:?} hay tinta a {:.2} del vértice ({:.2}, {:.2}), fuera de los enlaces y del inglete de {allowed:.2}",
                worst.0,
                worst.1,
                worst.2
            );
        }
    }
}

#[test]
fn the_ink_around_a_vertex_has_no_notches() {
    // Saliendo del vértice en todas las direcciones, la tinta se acaba una
    // sola vez: no hay papel y otra vez tinta. Así se ve de una pieza y sin
    // muescas, y así se nota si una cuña se queda despegada del enlace o si
    // un remate recto se queda suelto por fuera.
    for (a, b) in MEETING {
        for angle in ANGLES {
            let shot = Shot::new(&vertex(&[(a, 0.0), (b, angle)], LENGTH, None), 40.0);
            for step in 0..720 {
                let direction = std::f64::consts::TAU * f64::from(step) / 720.0;
                let (sin, cos) = direction.sin_cos();
                let mut marks = Vec::new();
                let mut reach = 0.05;
                while reach <= 3.0 {
                    marks.push(shot.ink_near(reach * cos, reach * sin) >= 40);
                    reach += 0.025;
                }
                // Cuenta como corte un trozo de papel de al menos tres
                // muestras seguido de tinta de verdad —diez muestras, un
                // cuarto de unidad—. Lo más corto que eso es el borde
                // suavizado o un rayo que va casi pegado a un borde, no una
                // muesca de la figura.
                let cuts = marks
                    .windows(13)
                    .filter(|w| w[..3].iter().all(|m| !*m) && w[3..].iter().all(|m| *m))
                    .count();
                assert_eq!(
                    cuts,
                    0,
                    "con {a:?} y {b:?} a {angle}°, a {:.0}° la tinta se corta y vuelve",
                    direction.to_degrees()
                );
            }
        }
    }
}

/// Cuánta tinta hay cerca del vértice, que es lo que cambia cuando la unión
/// cambia de forma.
fn around(arms: &[(BondStyle, f64)], length: f64) -> f64 {
    Shot::new(&vertex(arms, length, None), 30.0).ink_within(2.0)
}

#[test]
fn closing_the_angle_changes_the_junction_little_by_little() {
    // Girando un enlace grado a grado, la unión no debe pegar saltos: si lo
    // diera, al arrastrar un átomo el dibujo parpadearía. Vale igual para la
    // punta de una cuña, que se ensancha cuando tiene un enlace enfrente:
    // ese ensanchamiento también tiene que entrar poco a poco.
    use BondStyle::{Plain, Wedge};
    for first in [Plain, Wedge] {
        let mut before = around(&[(first, 0.0), (Plain, 12.0)], LENGTH);
        let mut worst: (f64, f64) = (0.0, 0.0);
        let mut degrees = 13.0;
        while degrees <= 180.0 {
            let now = around(&[(first, 0.0), (Plain, degrees)], LENGTH);
            let jump = (now - before).abs() / before.max(1e-9);
            if jump > worst.0 {
                worst = (jump, degrees);
            }
            before = now;
            degrees += 1.0;
        }
        assert!(worst.0 < 0.04, "con {first:?} a {}° la unión saltó un {:.1} %", worst.1, worst.0 * 100.0);
    }
}

#[test]
fn dragging_an_atom_changes_the_junction_little_by_little() {
    // Lo mismo, pero moviendo el átomo lejano por el lienzo: lo que de
    // verdad hace el puntero.
    use BondStyle::{Plain, Wedge};
    for arms in [[(Wedge, 0.0), (Plain, 90.0)], [(Plain, 0.0), (Plain, 90.0)]] {
        let mut before = None;
        let mut worst: (f64, f64) = (0.0, 0.0);
        let mut length = 24.0;
        while length <= 90.0 {
            let arms = [arms[0], (arms[1].0, arms[1].1)];
            let now = around(&arms, length);
            if let Some(before) = before {
                let gap: f64 = now - before;
                let jump = gap.abs() / f64::max(before, 1e-9);
                if jump > worst.0 {
                    worst = (jump, length);
                }
            }
            before = Some(now);
            length += 1.0;
        }
        assert!(worst.0 < 0.04, "con largo {} la unión saltó un {:.1} %", worst.1, worst.0 * 100.0);
    }
}

#[test]
fn a_thicker_pen_gives_the_same_figure_larger() {
    // La unión es geometría, no un adorno: con una pluma del doble de ancho
    // sale la misma figura al doble, así que la tinta alrededor del vértice
    // crece con el cuadrado y no con otra cosa.
    use BondStyle::Plain;
    let mut seen = Vec::new();
    for pen in [1.0, 1.5, 2.0, 3.0] {
        let document = vertex(&[(Plain, 0.0), (Plain, 109.5)], LENGTH, Some(pen));
        let shot = Shot::new(&document, 40.0);
        seen.push(shot.ink_within(3.0 * pen) / (pen * pen));
    }
    let (low, high) =
        (seen.iter().cloned().fold(f64::MAX, f64::min), seen.iter().cloned().fold(f64::MIN, f64::max));
    assert!((high - low) / high < 0.08, "la figura cambia con el grosor de la pluma: {seen:?}");
}

#[test]
fn the_hashes_are_told_apart() {
    // Separación óptica de un rayado: entre raya y raya hay papel de verdad,
    // y las rayas no se comen el hueco al cambiar la escala.
    let document = vertex(&[(BondStyle::Hashed, 0.0)], LENGTH, None);
    for scale in [8.0, 16.0, 32.0] {
        let shot = Shot::new(&document, scale);
        let mut ink = 0;
        let mut paper = 0;
        // Sólo se mira lo que entra en la ventana, que es media: el enlace
        // sigue más allá del borde de la imagen.
        let mut step = 2.0;
        while step <= HALF - 3.0 {
            if shot.ink_at(step, 0.0) >= 128 {
                ink += 1;
            } else {
                paper += 1;
            }
            step += 0.25;
        }
        assert!(paper > 0, "al {scale} el rayado es una mancha continua");
        let share = f64::from(ink) / f64::from(ink + paper);
        assert!(
            (0.2..=0.65).contains(&share),
            "al {scale} las rayas ocupan el {:.0} % del enlace",
            share * 100.0
        );
    }
}

/// Hasta dónde llega la tinta por detrás del vértice, en la dirección
/// opuesta a la bisectriz de los dos enlaces: es donde asoma el inglete.
fn reach_behind(document: &Document, bisector: f64) -> f64 {
    let shot = Shot::new(document, 24.0);
    let (ux, uy) = ((bisector + 180.0f64).to_radians().cos(), -(bisector + 180.0f64).to_radians().sin());
    let mut far = 0.0;
    let mut step = 0.0;
    while step < HALF - 1.0 {
        if shot.ink_at(ux * step, uy * step) > 80 {
            far = step;
        }
        step += 0.05;
    }
    far
}

#[test]
fn a_thin_vertex_ends_round_and_a_thick_one_squared() {
    // El remate del trazo fino es redondo —es como ha dibujado siempre
    // ChemUSON y lo que el propietario prefiere—, y en un ángulo agudo eso
    // se nota: con inglete la tinta asoma por detrás del vértice mucho más
    // que con dos topes redondos, que se funden en una curva.
    //
    // El trazo grueso sigue terminando a escuadra, con su inglete: media
    // pluma de tope redondo en una línea de cinco unidades y pico se ve como
    // un alargamiento del enlace.
    let thin = vertex(&[(BondStyle::Plain, 0.0), (BondStyle::Plain, 15.0)], LENGTH, None);
    let round = reach_behind(&thin, 7.5);
    // Media pluma: ni más, que sería un inglete, ni menos, que sería un
    // corte a escuadra sin nada que cerrara el vértice.
    let half = chemuson_render::EDITORIAL.stroke / 2.0;
    assert!(
        (round - half).abs() < 0.25,
        "el remate del vértice fino asoma {round:.2}, y media pluma es {half:.2}"
    );

    let thick = vertex(&[(BondStyle::Bold, 0.0), (BondStyle::Bold, 15.0)], LENGTH, None);
    let mitred = reach_behind(&thick, 7.5);
    let thick_half = chemuson_render::EDITORIAL.stroke * 2.2 / 2.0;
    assert!(
        mitred > thick_half + 0.5,
        "el vértice grueso no lleva inglete: asoma {mitred:.2} y su media pluma es {thick_half:.2}"
    );
}
