//! Lo que el motor no decide, señalado; y lo que no tiene nada, sin señalar.
mod common;

use chemuson_cpe::coverage::{uncovered, Family};
use chemuson_cpe::stereo::{assign, Verdict};

fn families(text: &str) -> Vec<&'static str> {
    let (m, _) = common::isomeric(text);
    let mut out: Vec<_> = uncovered(&m).iter().map(|zone| zone.family.key()).collect();
    out.dedup();
    out
}

#[test]
fn each_family_is_pointed_out_and_its_neighbours_are_not() {
    for (text, want, name) in [
        ("OC1=CC=C2C=CC=CC2=C1C1=C(O)C=CC2=CC=CC=C12", &["biaryl-axis"][..], "BINOL"),
        ("CC1=CC=CC=C1C1=CC=CC=C1C", &["biaryl-axis"], "2,2'-bitolilo: posible, no se dice que estable"),
        ("C1=CC=CC=C1C1=CC=CC=C1", &[], "bifenilo"),
        ("CC1=CC=CC(C)=C1C1=CC=CC=C1Cl", &[], "un lado simétrico"),
        ("CC1=CC=CC=C1C1=CC=C(C)C=C1", &[], "un lado sin nada que frene"),
        ("C1=CC=C2C=CC3=CC=C4C=CC5=CC=CC=C5C4=C3C2=C1", &["helix"], "[5]heliceno"),
        ("C1=CC=C2C(=C1)C=CC1=CC=CC=C12", &[], "fenantreno"),
        ("C1=CC=C2C=C3C=C4C=C5C=CC=CC5=CC4=CC3=CC2=C1", &[], "pentaceno: recto"),
        ("C1CCCCCCCCC2=CC=C1C=C2C(=O)O", &["planar", "macrocycle"], "un paraciclofano con un ácido"),
        ("C1CCCCCCCCC2=CC=C1C=C2", &["macrocycle"], "el mismo sin él"),
        ("C1CC2CN1CC2C", &["bridgehead-nitrogen"], "1-azabiciclo[2.2.1]heptano sustituido"),
        ("C1CCN2CCCCC2C1", &[], "quinolizidina: se invierte"),
        ("C1CN2CCN1CC2", &[], "DABCO"),
        ("Cl[Pt](Cl)(N)N", &["coordination"], "un complejo plano"),
        ("FP(F)(F)(Cl)Cl", &["coordination"], "un fosforano mixto"),
        ("FP(F)(F)(F)F", &[], "pentafluoruro de fósforo"),
        ("CN=C=NCC", &["cumulated-chain"], "una carbodiimida"),
        ("C1CC=C=CC1", &["cumulated-chain"], "un aleno en un anillo de seis"),
        ("CC=C=CC", &[], "un aleno: se decide"),
        ("CC=C=C(C)C", &[], "un aleno sin dos formas"),
        ("C[C@H](N)C(=O)O", &[], "alanina"),
    ] {
        assert_eq!(families(text), want, "{name}");
    }
}

/// Los casos de la suite externa que el motor calla están todos señalados, salvo los que calla
/// por otra cosa y dicen cuál.
#[test]
fn what_the_suite_labels_and_the_engine_does_not_is_pointed_out() {
    let Ok(path) = std::env::var("CHEMUSON_CIP_SUITE") else {
        return println!("SIN VALIDAR: falta CHEMUSON_CIP_SUITE");
    };
    let text = std::fs::read_to_string(path).expect("la suite");
    let known = include_str!("corpus/cip-suite-2018.tsv");
    let mut off = Vec::new();
    for line in known.lines().filter(|line| !line.starts_with('#')) {
        let cells: Vec<&str> = line.split('\t').collect();
        let family = match cells[3] {
            "hélice" => Family::Helix,
            "eje biarílico" => Family::Biaryl,
            "nitrógeno en cabeza de puente" => Family::Bridgehead,
            _ => continue,
        };
        let case = text.lines().find(|case| case.split('\t').nth(1) == Some(cells[0])).expect("el caso");
        let smiles = case.split('\t').next().unwrap();
        let atom: usize = cells[1].parse::<usize>().unwrap() - 1;
        let (m, _) = common::isomeric(smiles);
        if !uncovered(&m).iter().any(|zone| zone.family == family && zone.atoms.contains(&atom)) {
            off.push(format!("{} átomo {}: {} sin señalar en {smiles}", cells[0], cells[1], cells[3]));
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}

#[test]
fn the_verdict_tells_the_reasons_apart() {
    let of = |text: &str, atom: usize| {
        let (m, layout) = common::isomeric(text);
        let found = assign(&m, &layout, 0);
        found.iter().find(|one| one.site.atom + 1 == atom).map(|one| one.verdict())
    };
    assert_eq!(of("C[C@H](N)C(=O)O", 2), Some(Verdict::Determined));
    assert_eq!(of("CC(N)C(=O)O", 2), Some(Verdict::Undeclared));
    assert_eq!(of("CC(O)[C@H](Cl)[C@H](C)O", 4), Some(Verdict::Incomplete));
    assert_eq!(of("C[C@H](O)[C@H](Cl)[C@H](C)O", 4), Some(Verdict::NotStereogenic));
    assert_eq!(of("[C@@H]12[C@H]3[C@H]4[C@@H]1[C@@H]5[C@H]4[C@H]3[C@H]25", 1), Some(Verdict::Unsupported));
    assert_eq!(of("CC(C)O", 2), None, "ni siquiera es un sitio");
}

/// Un dibujo cuyas marcas se contradicen, o con la cuña en medio de una «T», no se lee.
#[test]
fn a_drawing_that_does_not_say_is_not_guessed() {
    use chemuson_cpe::stereo::{Centre, Place, NO_SENSE};
    let read = |text: &str, arrows: &[(f64, f64)]| {
        let (m, _) = common::isomeric(text);
        let place = |(index, (angle, z)): (usize, &(f64, f64))| {
            let (sin, cos) = angle.to_radians().sin_cos();
            Place { atom: Some([0, 2, 3, 4][index]), at: [cos, sin, *z] }
        };
        Centre::drawn(&m, 1, &arrows.iter().enumerate().map(place).collect::<Vec<_>>())
    };
    let three = |arrows: [(f64, f64); 3]| read("FC(Cl)Br", &arrows);
    let four = |arrows: [(f64, f64); 4]| read("FC(Cl)(Br)I", &arrows);
    // La marca en medio de la recta, y a cuatro grados: nada. A ocho, sí.
    for bend in [0.0, 4.0, -4.0] {
        assert_eq!(three([(180.0 + bend, 0.0), (0.0, 0.0), (270.0, 1.0)]), Err(NO_SENSE), "{bend}");
    }
    let (one, other) = (
        three([(172.0, 0.0), (0.0, 0.0), (270.0, 1.0)]).unwrap(),
        three([(188.0, 0.0), (0.0, 0.0), (270.0, 1.0)]).unwrap(),
    );
    assert_ne!(one, other, "a cada lado de la recta dice lo contrario: por eso cerca no se lee");
    // En uno de los alineados se lee igual a los dos lados.
    assert_eq!(
        three([(176.0, 1.0), (0.0, 0.0), (270.0, 0.0)]),
        three([(184.0, 1.0), (0.0, 0.0), (270.0, 0.0)])
    );
    // Dos marcas opuestas a los lados de un enlace liso.
    assert!(three([(150.0, 1.0), (30.0, -1.0), (270.0, 0.0)]).is_err());
    assert!(three([(150.0, 1.0), (30.0, 1.0), (270.0, 0.0)]).is_ok());
    // Con cuatro: vecinas opuestas o alternas iguales concuerdan; al revés, no.
    assert!(four([(0.0, 1.0), (90.0, -1.0), (180.0, 0.0), (270.0, 0.0)]).is_ok());
    assert!(four([(0.0, 1.0), (90.0, 0.0), (180.0, 1.0), (270.0, 0.0)]).is_ok());
    assert!(four([(0.0, 1.0), (90.0, 1.0), (180.0, 0.0), (270.0, 0.0)]).is_err());
    assert!(four([(0.0, 1.0), (90.0, 0.0), (180.0, -1.0), (270.0, 0.0)]).is_err());
}
