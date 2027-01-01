//! `numeracion <salida.png> <principal|niveles> <claro|oscuro> SMILES…` — la aplicación con la
//! numeración a la vista. Con varios SMILES, cada uno en su hoja y un archivo por cada uno.
use chemuson_chemistry::{worker, Service};
use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;

fn main() {
    if std::env::args_os().nth(1).is_some_and(|f| f == worker::ARGUMENT) {
        return worker::serve();
    }
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [out, mode, theme, structures @ ..] = &args[..] else { panic!("faltan argumentos") };
    for (at, smiles) in structures.iter().enumerate() {
        let folder = std::env::temp_dir().join(format!("chemuson-numeracion-{}-{at}", std::process::id()));
        std::fs::create_dir_all(&folder).expect("carpeta");
        let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
        app.jobs.service = Service::of_this_program().expect("servicio");
        let mut h = Harness::new(app, 1366.0, 768.0, 1.5);
        h.dark = theme == "oscuro";
        h.app.insert_structure(smiles.clone().into_bytes(), |_, error| panic!("{error}"));
        for _ in 0..8 {
            h.frame();
            h.app.wait_for_jobs();
        }
        h.app.run(chemuson_desktop::commands::find(if mode == "niveles" {
            "guide.levels"
        } else {
            "guide.parent"
        }));
        for _ in 0..12 {
            h.frame();
            h.app.wait_for_jobs();
        }
        h.app.editor(|editor| editor.selection = Default::default());
        h.app.run(chemuson_desktop::commands::find("view.fit_content"));
        h.settle();
        let out = out.replace(".png", &format!("-{}.png", at + 1));
        std::fs::write(&out, h.png()).expect("escribir");
        let _ = std::fs::remove_dir_all(&folder);
        println!("{out}");
    }
}
