//! Los diagramas de niveles dicen química, y se les puede preguntar.
use chemuson_editor::diagrams::{self, Geometry, Ordering};
use serde_json::Value;

fn levels(value: &Value) -> Vec<(String, usize)> {
    value["semantic_diagram"]["levels"]
        .as_array()
        .expect("niveles")
        .iter()
        .map(|level| (level["label"].as_str().unwrap_or_default().to_owned(), diagrams::electrons_of(level)))
        .collect()
}

fn meta(value: &Value, key: &str) -> Value {
    value["semantic_diagram"]["metadata"][key].clone()
}

fn summary(value: &Value) -> String {
    meta(value, "summary_lines")
        .as_array()
        .map(|l| l.iter().filter_map(|v| v.as_str()).collect::<Vec<_>>().join(" | "))
        .unwrap_or_default()
}

/// Las diatómicas de la primera fila existen: H₂ se enlaza, He₂ no.
#[test]
fn the_first_row_diatomics_say_what_binds_and_what_does_not() {
    let h2 = diagrams::molecular("H", "H", 0).expect("H₂");
    assert_eq!(levels(&h2).iter().filter(|(l, _)| l.starts_with('σ')).count(), 2, "σ1s y σ*1s");
    assert_eq!(meta(&h2, "bond_order"), 1.0, "el H₂ tiene un enlace");
    assert_eq!(meta(&h2, "magnetic_behavior"), "diamagnetic");

    // He₂: cuatro electrones, dos enlazantes y dos antienlazantes. Orden
    // cero: por eso no existe.
    let he2 = diagrams::molecular("He", "He", 0).expect("He₂");
    assert_eq!(meta(&he2, "bond_order"), 0.0, "el He₂ no se enlaza");

    // El catión He₂⁺ sí: tres electrones, orden medio.
    let cation = diagrams::molecular("He", "He", 1).expect("He₂⁺");
    assert_eq!(meta(&cation, "bond_order"), 0.5);
    assert_eq!(meta(&cation, "unpaired_electrons"), 1, "y queda un electrón suelto");
}

/// El N₂ y el O₂, como los libros: triple enlace y diamagnético el uno,
/// doble y paramagnético el otro.
#[test]
fn nitrogen_and_oxygen_come_out_as_the_books_say() {
    let n2 = diagrams::molecular("N", "N", 0).expect("N₂");
    assert_eq!(meta(&n2, "bond_order"), 3.0);
    assert_eq!(meta(&n2, "unpaired_electrons"), 0);
    assert_eq!(meta(&n2, "ordering"), "light_2p", "hasta el N, el σ2p por encima");

    let o2 = diagrams::molecular("O", "O", 0).expect("O₂");
    assert_eq!(meta(&o2, "bond_order"), 2.0);
    // Los dos electrones desapareados de los π*: el O₂ es paramagnético, y
    // eso es lo que este diagrama explica.
    assert_eq!(meta(&o2, "unpaired_electrons"), 2);
    assert_eq!(meta(&o2, "magnetic_behavior"), "paramagnetic");
    assert_eq!(meta(&o2, "ordering"), "heavy_2p");
}

/// El orden de los 2p no se impone: la regla es lo que se ofrece, no lo
/// único que se puede dibujar.
#[test]
fn the_ordering_of_the_two_p_levels_is_not_imposed() {
    let place = |value: &Value, id: &str| -> f64 {
        value["semantic_diagram"]["levels"]
            .as_array()
            .unwrap()
            .iter()
            .find(|l| l["id"] == id)
            .map(|l| l["energy"].as_f64().unwrap())
            .expect("el nivel")
    };
    // Por omisión, el O₂ lleva el σ2p por debajo de los π.
    let usual = diagrams::molecular("O", "O", 0).unwrap();
    assert!(place(&usual, "sigma_2p") < place(&usual, "pi_2p"));
    // Pero se puede pedir lo contrario, y entonces manda lo pedido.
    let other = diagrams::molecular_as("O", "O", 0, Ordering::SigmaAbove).unwrap();
    assert!(place(&other, "sigma_2p") > place(&other, "pi_2p"));
    assert_eq!(meta(&other, "chosen_ordering"), "light_2p");
    // Cambiar el orden no cambia cuántos electrones hay ni el enlace: el O₂
    // sigue teniendo orden dos y dos electrones desapareados.
    assert_eq!(meta(&other, "bond_order"), 2.0);
    assert_eq!(meta(&other, "unpaired_electrons"), 2);
}

/// Las excepciones conocidas no se señalan como si fueran un error: el cromo
/// es 3d⁵4s¹ y así está bien.
#[test]
fn the_known_exceptions_are_the_ground_state_too() {
    let cr = diagrams::atomic("Cr", 0, false).expect("Cr");
    let shells = meta(&cr, "configuration_string").as_str().unwrap().to_owned();
    assert!(shells.contains("3d5") && shells.contains("4s1"), "el cromo es 3d⁵4s¹: {shells}");
    assert_eq!(diagrams::is_ground_state(&cr), Some(true), "el cromo no es un estado excitado");
    assert_eq!(meta(&cr, "unpaired_electrons"), 6, "seis electrones desapareados");

    // Y el hierro(II) pierde los 4s antes que los 3d.
    let fe2 = diagrams::atomic("Fe", 2, false).expect("Fe²⁺");
    let shells = meta(&fe2, "configuration_string").as_str().unwrap().to_owned();
    assert!(shells.ends_with("3d6"), "{shells}");
    assert!(!shells.contains("4s"), "el 4s se vacía primero: {shells}");
}

/// Mover un electrón a mano está permitido, pero el diagrama lo dice.
#[test]
fn moving_an_electron_by_hand_is_announced_as_an_excited_state() {
    let mut carbon = diagrams::atomic("C", 0, false).expect("C");
    assert_eq!(diagrams::is_ground_state(&carbon), Some(true));
    assert!(!summary(&carbon).contains("excitado"));

    // El carbono excitado de la hibridación: un 2s sube al 2p.
    let index = |value: &Value, label: &str| {
        value["semantic_diagram"]["levels"]
            .as_array()
            .unwrap()
            .iter()
            .position(|l| l["label"] == label)
            .expect("el nivel")
    };
    let (two_s, two_p) = (index(&carbon, "2s"), index(&carbon, "2p"));
    diagrams::set_electrons(&mut carbon, two_s, 1);
    diagrams::set_electrons(&mut carbon, two_p, 3);
    assert_eq!(diagrams::is_ground_state(&carbon), Some(false));
    assert!(summary(&carbon).contains("Estado excitado"), "{}", summary(&carbon));
    // Los cuatro electrones desapareados del carbono que va a hibridar.
    assert_eq!(meta(&carbon, "unpaired_electrons"), 4);

    // Y se puede volver atrás.
    diagrams::reset_to_ground(&mut carbon);
    assert_eq!(diagrams::is_ground_state(&carbon), Some(true));
    assert!(!summary(&carbon).contains("excitado"));
    assert_eq!(meta(&carbon, "configuration_string"), "1s2 2s2 2p2");
}

/// Un campo ligando con espín bajo no es un estado excitado: es otra cosa, y
/// el diagrama sabe cuál de las dos está dibujando.
#[test]
fn high_and_low_spin_are_both_ground_states() {
    for low in [false, true] {
        let value = diagrams::ligand_field(6, Geometry::Octahedral, low);
        assert_eq!(diagrams::is_ground_state(&value), Some(true));
        assert_eq!(meta(&value, "unpaired_electrons"), if low { 0 } else { 4 });
        // La energía de estabilización del campo cristalino, en unidades Δₒ.
        let cfse = meta(&value, "cfse").as_f64().unwrap();
        let expected = if low { -2.4 } else { -0.4 };
        assert!((cfse - expected).abs() < 1e-9, "d⁶ {}: {cfse}", if low { "bajo" } else { "alto" });
    }
    // En el tetraédrico, un d⁶ de espín alto es e³t₂³: cuatro desapareados
    // y una estabilización de −0,6 Δₜ.
    let tet = diagrams::ligand_field(6, Geometry::Tetrahedral, false);
    assert_eq!(meta(&tet, "unpaired_electrons"), 4);
    let cfse = meta(&tet, "cfse").as_f64().unwrap();
    assert!((cfse + 0.6).abs() < 1e-9, "{cfse}");
}
