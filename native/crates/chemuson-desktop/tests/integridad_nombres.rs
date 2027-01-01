//! El nombre cuenta la molécula entera, por todas las rutas que lo enseñan (campaña N.1).
//!
//! MAN-01 es lo que dibujó el propietario: H₂N–(CH₂)₃–C₆H₄–CH(CH₃)–NH–CH₂OH, *para*. Salía
//! «3-phenylpropan-1-amine», que es otra molécula.
#![cfg(feature = "rdkit")]

use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};

use chemuson_chemistry::client::Cancel;
use chemuson_chemistry::{formats, naming, worker, Service};
use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use chemuson_document::{Atom, Bond, MolGraph};

const MAN_01: &str = "NCCCc1ccc(C(C)NCO)cc1";
const NAME: &str = "({1-[4-(3-aminopropyl)phenyl]ethyl}amino)methanol";

fn service() -> Service {
    Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()])
}

fn read(service: &Service, smiles: &str) -> MolGraph {
    formats::from_smiles(service, smiles).expect("se pudo leer el SMILES")
}

fn named(service: &Service, graph: &MolGraph) -> Option<String> {
    naming::name(service, graph, &Cancel::default()).expect("el motor contestó").map(|name| name.text)
}

struct Bench {
    h: Harness,
    folder: PathBuf,
}

impl Drop for Bench {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.folder);
    }
}

fn bench() -> Bench {
    static NEXT: AtomicU32 = AtomicU32::new(0);
    let id = NEXT.fetch_add(1, Ordering::Relaxed);
    let folder = std::env::temp_dir().join(format!("chemuson-integridad-{}-{id}", std::process::id()));
    std::fs::create_dir_all(&folder).expect("carpeta");
    let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
    app.jobs.service = service();
    Bench { h: Harness::new(app, 1366.0, 768.0, 1.0), folder }
}

impl Bench {
    fn settle(&mut self) {
        for _ in 0..12 {
            self.h.frame();
            self.h.app.wait_for_jobs();
        }
        self.h.settle();
    }

    fn draw(&mut self, smiles: &str) {
        self.h.app.insert_structure(smiles.as_bytes().to_vec(), |_, error| panic!("{error}"));
        self.settle();
    }

    fn run(&mut self, id: &str) {
        self.h.app.run(chemuson_desktop::commands::find(id));
        self.settle();
    }

    /// Los números escritos: `(elemento, número)`.
    fn written(&mut self) -> Vec<(String, String)> {
        let document = &self.h.app.tab().expect("hay documento").editor.document;
        let element = |id| document.graph().atom(id).map(|a| a.element.clone()).unwrap_or_default();
        document.atom_numbers().iter().map(|(id, number)| (element(*id), number.clone())).collect()
    }
}

#[test]
fn the_engine_names_the_whole_of_man_01_however_it_was_written() {
    let service = service();
    for smiles in [MAN_01, "CC(NCO)c1ccc(CCCN)cc1", "OCNC(C)C1=CC=C(CCCN)C=C1", "C1=C(C=CC(=C1)CCCN)C(NCO)C"]
    {
        assert_eq!(named(&service, &read(&service, smiles)).as_deref(), Some(NAME), "{smiles}");
    }
}

#[test]
fn man_01_keeps_its_name_through_a_saved_document() {
    let mut b = bench();
    b.draw(MAN_01);
    let path = b.folder.join("man-01.cmsn");
    b.h.app.tab_mut().expect("hay documento").path = Some(path.clone());
    b.h.key("Ctrl+S");
    b.settle();
    let document = chemuson_document::load_file(&path).expect("se vuelve a abrir");
    assert_eq!(named(&service(), document.graph()).as_deref(), Some(NAME));
}

#[test]
fn the_panel_shows_the_whole_name_of_man_01() {
    let mut b = bench();
    b.draw(MAN_01);
    b.run("panel.analysis");
    let shown = b.h.labels().join("\n");
    assert!(shown.contains(&format!("Copiar Nombre: {NAME}")), "{shown}");
    assert!(!shown.contains("Diagnóstico"), "{shown}");
}

/// El progenitor de MAN-01 es el metanol: una posición, y no los tres carbonos del aminopropilo.
#[test]
fn man_01_is_numbered_by_its_own_parent() {
    let mut b = bench();
    b.draw(MAN_01);
    b.run("number.chemical");
    assert_eq!(b.written(), [("C".to_owned(), "1".to_owned())]);
}

/// La numeración que el nombre da a cada trozo: la del anillo y la de cada cadena son suyas, y no la
/// del progenitor.
#[test]
fn each_substituent_of_man_01_brings_its_own_numbering() {
    let service = service();
    let report = naming::describe(&service, &read(&service, MAN_01), &Cancel::default()).expect("contestó");
    let root = report.parts.expect("se compone de trozos");
    assert_eq!((root.text.as_str(), root.atoms.len()), (NAME, 1));
    let amino = &root.parts[0];
    let ethyl = &amino.parts[0];
    assert_eq!(ethyl.atoms.iter().map(|(_, at)| at.as_str()).collect::<Vec<_>>(), ["1", "2"]);
    let phenyl = &ethyl.parts[0];
    assert_eq!((phenyl.at.as_str(), phenyl.atoms.len()), ("1", 6));
    let propyl = &phenyl.parts[0];
    assert_eq!((propyl.text.as_str(), propyl.at.as_str()), ("3-aminopropyl", "4"));
    // El grupo principal es el alcohol, y no la amina que había en la cadena más larga.
    let graph = read(&service, MAN_01);
    assert_eq!(
        report.principal.iter().map(|id| &*graph.atom(*id).unwrap().element).collect::<Vec<_>>(),
        ["O"]
    );
}

/// Sin un nombre entero no se enseña ninguno como si lo fuera, y lo demás del análisis sigue ahí.
#[test]
fn an_unfinished_name_stays_in_the_diagnosis() {
    let mut b = bench();
    b.draw("CC(=[18O])O");
    b.run("panel.analysis");
    let shown = b.h.labels().join("\n");
    assert!(shown.contains("Diagnóstico"), "{shown}");
    assert!(!shown.contains("Copiar Nombre"), "no hay nombre que copiar: {shown}");
    for kept in ["Copiar Fórmula: C2H4O2", "Copiar SMILES: CC(O)=[18O]", "Copiar InChI: "] {
        assert!(shown.contains(kept), "falta «{kept}»: {shown}");
    }
    assert!(b.h.press_button("Escribir en la hoja"));
    b.settle();
    let mut text = String::new();
    b.h.app.editor(|editor| {
        for item in editor.document.annotations() {
            if let chemuson_document::AnnotationKind::Text(written) = &item.kind {
                text.push_str(&written.content.text());
            }
        }
    });
    assert!(text.contains(naming::NO_NAME) && !text.contains("acetic"), "{text}");
}

/// Al volver a numerar una molécula que ya no tiene nombre, los números de antes no se quedan.
#[test]
fn old_locants_do_not_outlive_the_name_they_came_from() {
    let mut b = bench();
    b.draw(MAN_01);
    b.run("number.chemical");
    assert_eq!(b.written().len(), 1);
    // El mismo dibujo con una carga que no le cabe a ese nitrógeno.
    let tab = b.h.app.tab().expect("hay documento");
    let nitrogen = tab.editor.document.graph().atoms().find(|atom| atom.element == "N").map(|atom| atom.id);
    let id = nitrogen.expect("tiene un nitrógeno");
    b.h.app.editor(|editor| editor.edit(|document, _| document.edit_atom(id, |atom| atom.charge = -3)));
    b.settle();
    b.run("number.chemical");
    assert_eq!(b.written(), []);
    // Y deshacer los devuelve.
    b.run("edit.undo");
    assert_eq!(b.written().len(), 1);
}

/// Un trabajo que llega tarde no numera lo que ya es otra molécula.
#[test]
fn numbers_that_arrive_late_are_not_written_on_another_drawing() {
    let mut b = bench();
    b.draw("CCCO");
    // Se pide y, antes de que conteste, se sigue dibujando.
    b.h.app.run(chemuson_desktop::commands::find("number.chemical"));
    let tab = b.h.app.tab().expect("hay documento");
    let first = tab.editor.document.graph().atoms().next().map(|atom| atom.id).expect("hay átomos");
    b.h.app.editor(|editor| {
        editor.edit(|document, _| document.remove_atom(first));
    });
    b.settle();
    assert_eq!(b.written(), []);
}

/// Una cadena de éteres o de amidas es un sustituyente dentro de otro, y así decenas de veces: ni se
/// agota la pila ni se dispara el trabajo.
#[test]
fn deep_nesting_ends_and_says_everything() {
    let service = service();
    for smiles in [format!("CC{}", "OCC".repeat(39)), format!("N{}CC(=O)O", "CC(=O)N".repeat(28))] {
        let graph = read(&service, &smiles);
        let report = naming::describe(&service, &graph, &Cancel::default()).expect("contestó");
        assert_eq!(report.status, naming::Status::Complete, "{:?}", report.why);
    }
}

/// Lo que se sale de lo que el motor abarca se dice; no se devuelve un trozo.
#[test]
fn what_is_out_of_reach_is_not_named_by_halves() {
    let service = service();
    // Un dendrímero con más cadenas de las que se pueden comparar, y dos moléculas.
    let tree = (0..7).fold("C".to_owned(), |tree, _| format!("N(CC{tree})CC{tree}"));
    for (smiles, status) in
        [(tree.as_str(), naming::Status::ResourceLimit), ("CCO.CCO", naming::Status::Unsupported)]
    {
        let graph = read(&service, smiles);
        let report = naming::describe(&service, &graph, &Cancel::default()).expect("contestó");
        assert_eq!((report.status, report.name), (status, None), "{smiles}");
        assert!(report.why.is_some(), "{smiles}: sin motivo");
    }
}

/// Dos tioésteres o dos amidinas en el mismo carbono: cada letra y cada prima dice de cuál habla, y da
/// igual por cuál se empiece a dibujar.
#[test]
fn two_groups_on_one_carbon_are_told_apart() {
    let service = service();
    for (drawings, name) in [
        (["CSC(=O)C(=O)SC", "C(=O)(C(SC)=O)SC"], "S,S-dimethyl ethanebis(thioate)"),
        (
            ["CCNC(=N)C1(CCCCC1)C(=N)N(C)C", "CN(C)C(=N)C1(CCCCC1)C(=N)NCC"],
            "N''1-ethyl-N1,N1-dimethylcyclohexane-1,1-dicarboximidamide",
        ),
    ] {
        for smiles in drawings {
            assert_eq!(named(&service, &read(&service, smiles)).as_deref(), Some(name), "{smiles}");
        }
    }
}

/// Un ácido que no se sabe decir como ácido es la misma molécula, pero no el nombre que prefiere la norma.
#[test]
fn an_acid_said_as_something_else_is_marked_as_alternative() {
    let service = service();
    // El InChI no distingue la isourea de la urea; el dibujo sí, y el nombre también.
    assert_eq!(named(&service, &read(&service, "NC(=N)O")).as_deref(), Some("carbamimidic acid"));
    for (smiles, alternative) in [("OC(=O)OO", true), ("CC(=O)S", false), ("CC(=O)O", false)] {
        let report =
            naming::describe(&service, &read(&service, smiles), &Cancel::default()).expect("responde");
        assert_eq!(
            (report.status, report.preference == naming::Preference::General),
            (naming::Status::Complete, alternative),
            "{smiles}"
        );
    }
}

#[test]
fn a_cancelled_job_gives_no_name() {
    let service = service();
    let graph = read(&service, MAN_01);
    let cancel = Cancel::default();
    cancel.cancel();
    let answer = naming::describe(&service, &graph, &cancel);
    assert!(matches!(answer, Err(chemuson_chemistry::client::Fault::Cancelled)), "{answer:?}");
}

/// El nombre no depende de cómo se escriba o se dibuje la molécula.
#[test]
fn the_name_does_not_depend_on_the_order_of_the_atoms() {
    let service = service();
    for (name, all) in [
        (
            "1,2,8,9-tetrahydro-2a,4-diazabenzo[cd]azulene",
            ["C1=NC=C2C=CCCC3=C2N1CC3", "N1=CN2C3=C(CCC=CC3=C1)CC2"],
        ),
        (
            "7-chloro-6-methyl-3,4-dihydro[1,4]diazepino[6,7,1-hi]indol-1(2H)-one",
            ["O=C1NCCn2c(C)c(Cl)c3cccc1c23", "CC1=C(Cl)C2=CC=CC3=C2N1CCNC3=O"],
        ),
        ("N1,2-dimethylheptane-1,1-diamine", ["CCCCCC(C)C(N)NC", "C(CC)CCC(C(NC)N)C"]),
        ("N1-ethyl-N'1-methylpropane-1,1,3-triamine", ["CNC(NCC)CCN", "C(CN)C(NCC)NC"]),
        (
            "1,4-phenylene 1-(3-chloropropanoate) 4-(4-methylcyclohexane-1-carboxylate)",
            ["ClCCC(=O)Oc1ccc(cc1)OC(=O)C1CCC(C)CC1", "CC1CCC(CC1)C(=O)Oc1ccc(cc1)OC(=O)CCCl"],
        ),
        (
            "1-amino-10-(propan-2-yl)-5λ⁴,10λ⁵-phenothiaphosphinine-5,10-dione",
            ["CC(C)P1(=O)C2=CC=CC=C2S(=O)C3=CC=CC(=C13)N", "S1(=O)c2ccccc2P(=O)(C(C)C)c2c(N)cccc12"],
        ),
    ] {
        for smiles in all {
            let graph = formats::from_smiles(&service, smiles).expect("SMILES");
            let found = naming::name(&service, &graph, &Cancel::default()).expect("contestó");
            assert_eq!(found.map(|found| found.text).as_deref(), Some(name), "{smiles}");
        }
    }
}

/// Lo que encontró la reserva ciega de N.2: «phenyl» no tiene dónde decir una carga, «dicarbonate» es
/// otro anión, y un elemento suelto es el elemento (y «Ac», el actinio, no un acetilo).
#[test]
fn what_the_blind_reserve_found_stays_found() {
    let service = service();
    for (smiles, name) in [
        ("C1=CC=C([C-]=C1)N1C=CC=[C-]1", "1-(benzen-1-id-2-yl)-1H-pyrrol-2-ide"),
        ("CC1=[C-]C=CC=C1C2=[C-]C=CS2", "2-(2-methylbenzen-1-id-3-yl)thiophen-3-ide"),
        ("[Na+].[Na+].[Ca+2].[O-]C([O-])=O.[O-]C([O-])=O", "calcium disodium bis(carbonate)"),
        ("[Sn]", "tin"),
        ("[SnH4]", "stannane"),
        ("[Ar]", "argon"),
        ("[Ac]", "actinium"),
        ("O=O", "dioxygen"),
        ("N#N", "dinitrogen"),
        // El aluminio de una cadena de reemplazo se callaba; los del grupo 13 van como el boro.
        (
            "C[Si](C)(O)O[Al+]O[Si](C)(C)O",
            "2,6-dihydroxy-2,6-dimethyl-3,5-dioxa-2,6-disila-4-alumaheptan-4-ylium",
        ),
        ("C[Al](C)C", "trimethylalumane"),
        ("C[Ga](C)CCCO", "3-(dimethylgallanyl)propan-1-ol"),
        ("C1CCC[AlH]1", "alumolane"),
    ] {
        let found = named(&service, &read(&service, smiles));
        assert_eq!(found.as_deref(), Some(name), "{smiles}");
    }
}

/// Un fulereno abierto tiene cientos de trozos de fusión: tardaba 48 s, y ahora el trabajo está contado.
#[test]
fn an_open_fullerene_does_not_hold_the_engine() {
    let service = service();
    let graph = read(
        &service,
        "CC(C(=O)OCC(=O)O)(C(=O)OCC(=O)O)C12CCC3=C4C1C5=C6C7=C2C=CC8=CC9=C1C2=C%10C(=C6C1=C87)C1=C6C7=C(C4=C51)C(=C3)C=C1C7=C3C6=C%10C45C2C(=C9)CC2C4(C3(C2)C=C1)C5(C(=O)OCC(=O)O)C(=O)OCC(=O)O",
    );
    let started = std::time::Instant::now();
    let _ = named(&service, &graph);
    // Sin optimizar va unas veinte veces más despacio que el ejecutable que se entrega.
    assert!(started.elapsed().as_secs() < 60, "{:?}", started.elapsed());
}

/// Un anillo marcado como aromático, sin dobles guardados, se llama como el dibujado con dobles. Y si las
/// marcas no dicen dónde van, no se toman por enlaces sencillos.
#[test]
fn a_ring_of_marks_is_named_like_its_kekule_drawing() {
    let service = service();
    for (smiles, name) in [
        ("C1=CC=CC=C1", "benzene"),
        ("CC1=CC=NC=C1", "4-methylpyridine"),
        ("C1=CC=C2C=CC=CC2=C1", "naphthalene"),
    ] {
        let mut graph = read(&service, smiles);
        let ring: Vec<_> = graph.bonds().cloned().collect();
        let inside: Vec<_> = graph.atoms().map(|atom| atom.id).filter(|id| graph.degree(*id) > 1).collect();
        for bond in ring {
            if inside.contains(&bond.a1_id) && inside.contains(&bond.a2_id) {
                graph.put_bond(Bond { order: 1, is_aromatic: true, ..bond });
            }
        }
        assert_eq!(named(&service, &graph).as_deref(), Some(name), "{smiles}");
    }
    // Un anillo de cinco carbonos sin ningún hidrógeno de más no tiene reparto.
    let mut graph = read(&service, "C1=CC=CC1");
    let ring: Vec<_> = graph.bonds().cloned().collect();
    for bond in ring {
        for id in [bond.a1_id, bond.a2_id] {
            let atom = graph.atom(id).expect("está").clone();
            graph.put_atom(Atom { explicit_h: Some(1), no_implicit: true, ..atom });
        }
        graph.put_bond(Bond { order: 1, is_aromatic: true, ..bond });
    }
    assert_eq!(named(&service, &graph), None);
}
