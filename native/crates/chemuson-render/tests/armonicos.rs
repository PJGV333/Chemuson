//! Las formas de los orbitales salen de la función, y se les puede preguntar.
use chemuson_render::harmonics::{bonding, lobes, wave};
use kurbo::Shape;

/// Cuántos lóbulos tiene cada orbital. No es una opinión sobre el dibujo:
/// es en cuántas regiones separa el contorno a la función de onda.
#[test]
fn every_orbital_has_the_lobes_its_function_gives_it() {
    let count = |family: &str| lobes(family).len();
    // s: una sola región, la esfera.
    assert_eq!(count("s"), 1);
    // p: dos, uno a cada lado del plano nodal.
    assert_eq!(count("p"), 2);
    // dx²−y² en su plano: cuatro.
    assert_eq!(count("d"), 4);
    // dz²: los dos lóbulos del eje y el anillo, que de canto son dos.
    assert_eq!(count("dz2"), 4);
    // fz³: dos lóbulos grandes y los dos anillos, cuatro trozos de canto.
    assert_eq!(count("fz3"), 6);
    // fxz² y fx(x²−3y²): seis.
    assert_eq!(count("fxz2"), 6);
    assert_eq!(count("f"), 6);
    // Los de ocho lóbulos, en el corte que los enseña: cuatro.
    assert_eq!(count("fxyz"), 4);
    assert_eq!(count("fzx2y2"), 4);
    // El híbrido sp no tiene lóbulo posterior: 1 + cos θ no se hace negativo
    // en ninguna dirección. El sp² y el sp³ sí.
    assert_eq!(count("sp_lobe"), 1);
    assert_eq!(count("sp2_lobe"), 2);
    assert_eq!(count("sp3_lobe"), 2);
}

/// Los de enlace: el σ junta la nube entre los dos núcleos y el σ* tiene un
/// nodo ahí en medio; el π tiene las dos nubes y el π*, cuatro lóbulos.
#[test]
fn the_bonding_pictures_have_the_nodes_they_should() {
    assert_eq!(bonding("sigma").len(), 1, "el σ es una sola nube");
    let star = bonding("sigma_star");
    assert_eq!(star.len(), 2, "el σ* se parte en dos");
    assert_ne!(star[0].positive, star[1].positive, "y las dos mitades tienen fase contraria");
    // Entre los dos lóbulos del σ* no hay nada: ese hueco es el nodo.
    let (left, right) = (star[0].path.bounding_box(), star[1].path.bounding_box());
    let gap = if left.x0 < right.x0 { right.x0 - left.x1 } else { left.x0 - right.x1 };
    assert!(gap > 0.02, "el nodo del σ* no se ve: {gap}");

    assert_eq!(bonding("pi").len(), 2, "el π son dos nubes");
    let star = bonding("pi_star");
    assert_eq!(star.len(), 4, "el π* son cuatro lóbulos");
    let positives = star.iter().filter(|l| l.positive).count();
    assert_eq!(positives, 2, "dos de cada fase");
}

/// Los lóbulos alternan de signo: entre dos del mismo signo hay un nodo.
#[test]
fn the_sign_alternates_around_the_atom() {
    for family in ["d", "f", "fxz2"] {
        let around = lobes(family);
        // Ordenados por el ángulo en el que están, las fases se alternan.
        let mut by_angle: Vec<(f64, bool)> = around
            .iter()
            .map(|lobe| {
                let c = lobe.path.bounding_box().center();
                (c.y.atan2(c.x), lobe.positive)
            })
            .collect();
        by_angle.sort_by(|a, b| a.0.total_cmp(&b.0));
        for pair in by_angle.windows(2) {
            assert_ne!(pair[0].1, pair[1].1, "{family} repite fase entre lóbulos vecinos");
        }
    }
}

/// Cuanto más carácter p tiene un híbrido, mayor es su lóbulo de atrás: el
/// sp no lo tiene, el sp² lo abre y el sp³ más. Es lo que dice la mezcla
/// `1 + λ cos θ`, con λ = 1, √2 y √3.
#[test]
fn the_back_lobe_grows_with_the_p_character() {
    let back = |family: &str| -> f64 {
        let all = lobes(family);
        let big = all.iter().map(|l| l.reach).fold(0.0_f64, f64::max);
        all.iter().map(|l| l.reach).filter(|r| *r < big).fold(0.0_f64, f64::max)
    };
    let (sp, sp2, sp3) = (back("sp_lobe"), back("sp2_lobe"), back("sp3_lobe"));
    assert_eq!(sp, 0.0, "el sp no tiene lóbulo de atrás");
    assert!(sp2 > 0.3 && sp2 < sp3, "sp²: {sp2}, sp³: {sp3}");
    assert!(sp3 < 0.8, "el de atrás nunca llega al de delante: {sp3}");
}

/// Y los nodos están donde la función se anula, no donde quede bonito.
#[test]
fn the_nodes_are_where_the_function_vanishes() {
    // El p se anula en el plano perpendicular a su eje.
    assert!(wave("p", 3.0, 0.0).abs() < 1e-12);
    // El dz², en el cono mágico: cos²θ = 1/3.
    let magic = (1.0_f64 / 3.0).sqrt();
    let r = 4.0;
    let (x, y) = (r * (1.0 - magic * magic).sqrt(), r * magic);
    assert!(wave("dz2", x, y).abs() < 1e-9, "el cono del dz²");
    // El dx²−y², a 45° de sus ejes.
    assert!(wave("d", 2.0, 2.0).abs() < 1e-12);
    // El fz³, en los dos conos donde 5cos²θ = 3.
    let cone = (3.0_f64 / 5.0).sqrt();
    let (x, y) = (r * (1.0 - cone * cone).sqrt(), r * cone);
    assert!(wave("fz3", x, y).abs() < 1e-9, "el cono del fz³");
}

/// El catálogo entero se dibuja, y lo heredado sigue dibujándose: un
/// documento que usara un orbital de los de antes no se queda en blanco.
#[test]
fn the_whole_catalogue_draws_and_so_does_what_came_before() {
    use chemuson_document::{Orbital, Point};
    let draw = |kind: &str| {
        chemuson_render::orbital::draw(&Orbital {
            kind: kind.to_owned(),
            anchor0: Point::new(0.0, 0.0),
            anchor1: Point::new(0.0, -40.0),
            stroke_shaded_lobes: None,
            part_styles: serde_json::Value::Null,
        })
    };
    for row in chemuson_render::orbital::PALETTE {
        for kind in row {
            let prims = draw(kind);
            assert!(!prims.is_empty(), "{kind} no dibuja nada");
            assert!(!chemuson_render::orbital::display_name(kind).is_empty(), "{kind} no tiene nombre");
        }
    }
    // Los heredados que ya no están en el catálogo visible: el toroide y los
    // dos f de ocho lóbulos, que no caben en un corte.
    for kind in ["torus_shaded", "fxyz_shaded", "fzx2y2_shaded", "sp_lobe_shaded", "sigma_bonding_solid"] {
        assert!(!draw(kind).is_empty(), "{kind} dejó de dibujarse");
    }
}

/// La observación E01 del propietario: los cuatro híbridos sp³ se leían
/// como un borrón. Cada lóbulo tiene que seguir siendo suyo —su relleno y
/// su contorno— para poder contarlos, y los lóbulos no pueden taparse unos
/// a otros más de lo imprescindible.
#[test]
fn the_hybrids_of_an_atom_can_be_counted() {
    use chemuson_document::{Orbital, Point};
    use chemuson_render::scene::Prim;
    use kurbo::Shape;

    let draw = |kind: &str, edge: Option<bool>| {
        chemuson_render::orbital::draw(&Orbital {
            kind: kind.to_owned(),
            anchor0: Point::new(0.0, 0.0),
            anchor1: Point::new(0.0, -120.0),
            stroke_shaded_lobes: edge,
            part_styles: serde_json::Value::Null,
        })
    };
    for (kind, lobes) in [("sp2_shaded", 3), ("sp3_shaded", 4)] {
        let prims = draw(kind, None);
        let fills: Vec<kurbo::BezPath> = prims
            .iter()
            .filter_map(|prim| match prim {
                Prim::Fill { path, .. } => Some(path.clone()),
                _ => None,
            })
            .collect();
        let strokes = prims.iter().filter(|prim| matches!(prim, Prim::Stroke { .. })).count();
        assert_eq!(fills.len(), lobes, "{kind}: un relleno por lóbulo");
        assert_eq!(strokes, lobes, "{kind}: y su contorno, que es lo que deja contarlos");

        // Cuánto se tapan: se mira por muestreo cuántos puntos caen dentro
        // de más de un lóbulo.
        let (mut covered, mut sum) = (0_u32, 0_u32);
        let area = fills.iter().fold(fills[0].bounding_box(), |box_of, p| box_of.union(p.bounding_box()));
        let step = area.width().max(area.height()) / 200.0;
        let mut y = area.min_y();
        while y <= area.max_y() {
            let mut x = area.min_x();
            while x <= area.max_x() {
                let inside = fills.iter().filter(|p| p.contains(kurbo::Point::new(x, y))).count();
                if inside > 0 {
                    covered += 1;
                }
                sum += inside as u32;
                x += step;
            }
            y += step;
        }
        let overlap = 1.0 - f64::from(covered) / f64::from(sum);
        // Antes de la corrección: 22 % en el sp² y 25 % en el sp³, sin
        // contorno ninguno. Dos lóbulos que nacen del mismo átomo se tocan
        // —eso es verdad y no se esconde—, pero no se funden.
        assert!(overlap < 0.25, "{kind}: los lóbulos se tapan demasiado, {:.1} %", overlap * 100.0);
    }
    // Y lo que diga el documento manda: un orbital puede pedir que no se le
    // dibuje el contorno, o pedirlo donde no lo lleva de serie.
    assert_eq!(
        draw("sp3_shaded", Some(false)).iter().filter(|p| matches!(p, Prim::Stroke { .. })).count(),
        0
    );
    assert_eq!(draw("p_shaded", Some(true)).iter().filter(|p| matches!(p, Prim::Stroke { .. })).count(), 2);
}
