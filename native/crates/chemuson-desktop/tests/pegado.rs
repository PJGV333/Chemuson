//! Pegar en los campos de texto de la ventana.
//!
//! egui no tiene acceso al portapapeles en esta aplicación: el portapapeles
//! lo lleva ChemUSON, con su propio código para Wayland y X11. Sin un puente,
//! Ctrl+V no hace nada dentro de un campo de texto, que es justo lo que el
//! propietario encontró en «Insertar desde texto».

use chemuson_desktop::app::App;
use chemuson_desktop::commands::find;
use chemuson_desktop::dialogs::Dialog;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;

fn harness(name: &str) -> Harness {
    let folder = std::env::temp_dir().join(format!("chemuson-pegado-{}-{name}", std::process::id()));
    std::fs::create_dir_all(&folder).expect("la carpeta de la prueba");
    let folders = Folders { config: folder.join("config"), state: folder.join("estado") };
    Harness::new(App::new(folders), 1366.0, 768.0, 1.0)
}

fn field_text(h: &Harness) -> String {
    match &h.app.dialog {
        Some(Dialog::Import { text, .. }) => text.clone(),
        other => panic!("el diálogo no es el de insertar desde texto: {}", other.is_some()),
    }
}

#[test]
fn ctrl_v_fills_the_insert_from_text_field() {
    let mut h = harness("importar");
    h.app.copy_text("CC(=O)Oc1ccccc1C(=O)O".to_owned());
    h.app.run(find("structure.import"));
    h.settle();
    assert_eq!(field_text(&h), "", "el campo empieza vacío");
    h.key("Ctrl+V");
    h.settle();
    assert_eq!(field_text(&h), "CC(=O)Oc1ccccc1C(=O)O", "el texto del portapapeles entra en el campo");
    // Y se puede seguir escribiendo detrás, que es lo que haría cualquiera.
    h.text(".Cl");
    h.settle();
    assert_eq!(field_text(&h), "CC(=O)Oc1ccccc1C(=O)O.Cl");
}

#[test]
fn pasting_in_a_field_does_not_touch_the_sheet() {
    let mut h = harness("hoja");
    h.app.copy_text("CCO".to_owned());
    h.app.run(find("structure.import"));
    h.settle();
    h.key("Ctrl+V");
    h.settle();
    let atoms = h.app.tab().expect("hay documento").editor.document.graph().atoms().count();
    assert_eq!(atoms, 0, "el pegado fue al campo, no a la hoja");
    assert_eq!(field_text(&h), "CCO");
}

#[test]
fn ctrl_c_in_a_field_copies_what_is_selected() {
    let mut h = harness("copiar");
    h.app.run(find("structure.import"));
    h.settle();
    h.text("c1ccccc1");
    h.settle();
    h.key("Ctrl+A");
    h.key("Ctrl+C");
    h.settle();
    assert_eq!(h.app.clip_text().as_deref(), Some("c1ccccc1"), "lo seleccionado sale al portapapeles");
    assert_eq!(field_text(&h), "c1ccccc1", "copiar no borra");
    h.key("Ctrl+X");
    h.settle();
    assert_eq!(field_text(&h), "", "cortar sí");
    assert_eq!(h.app.clip_text().as_deref(), Some("c1ccccc1"));
}
