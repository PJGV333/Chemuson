//! Que editar un aromático no deje la molécula sin análisis.
//!
//! El propietario dibujó coroneno, fue borrando enlaces y átomos hasta
//! dejar una cadena abierta con dobles enlaces, abrió el panel de análisis
//! y ChemUSON contestó `non-ring atom 0 marked aromatic`. La molécula
//! quedaba sin análisis.
//!
//! La causa: la marca aromática de un enlace es una propiedad del anillo,
//! y se quedaba pegada al enlace cuando el anillo ya no existía. Estas
//! pruebas dibujan los aromáticos como los dibuja la herramienta de anillo
//! —todos los enlaces del ciclo marcados, con sus líneas repartidas— y les
//! hacen lo que les hizo el propietario.
#![cfg(feature = "rdkit")]

use chemuson_chemistry::{formats, worker, Service};
use chemuson_document::{Atom, Bond, BondId, Document, MolGraph};

fn service() -> Service {
    Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()])
}

/// Un documento con la estructura de ese SMILES, dibujada como la deja la
/// herramienta de anillo aromático: cada enlace de ciclo lleva su marca y
/// encima el reparto de líneas.
fn drawn(service: &Service, smiles: &str) -> Document {
    let graph = formats::from_smiles(service, smiles).expect("se pudo leer el SMILES");
    let mut document = Document::new();
    let mut map = std::collections::HashMap::new();
    for atom in graph.atoms() {
        let mut copy = atom.clone();
        copy.id = chemuson_document::AtomId::default();
        let id = document.add_atom(copy);
        map.insert(atom.id, id);
    }
    for bond in graph.bonds() {
        let mut copy = Bond::new(map[&bond.a1_id], map[&bond.a2_id]);
        copy.order = bond.order;
        copy.style = bond.style;
        copy.stereo = bond.stereo;
        document.add_bond(copy).expect("el enlace");
    }
    // Y ahora, la marca: lo que hace la herramienta de anillo aromático.
    let rings = document.graph().ring_bonds();
    let aromatic: Vec<BondId> = document
        .graph()
        .bonds()
        .filter(|bond| rings.contains(&bond.id) && is_aromatic_ring_bond(document.graph(), bond))
        .map(|bond| bond.id)
        .collect();
    document.begin("Dibujar anillo aromático");
    for id in aromatic {
        // La marca, y las líneas que ya traía el reparto de Kekulé de la
        // lectura: es lo que se ve en la hoja después de dibujar el anillo.
        let order = document.graph().bond(id).map(|bond| bond.order);
        document.edit_bond(id, |bond| {
            bond.is_aromatic = true;
            bond.display_order = order;
        });
    }
    document.commit();
    document.clear_history();
    document
}

/// Un enlace de ciclo entre átomos que podrían ser aromáticos: carbono o
/// heteroátomo del anillo, con un doble enlace en el ciclo o un par libre.
fn is_aromatic_ring_bond(graph: &MolGraph, bond: &Bond) -> bool {
    ["C", "N", "O", "S", "Se", "P", "B"].contains(&&*graph.atom(bond.a1_id).expect("el átomo").element)
        && ["C", "N", "O", "S", "Se", "P", "B"].contains(&&*graph.atom(bond.a2_id).expect("el átomo").element)
}

fn smiles_of(service: &Service, document: &Document) -> Result<String, String> {
    formats::to_smiles(service, document.graph()).map_err(|e| format!("{e:?}"))
}

fn formula_of(service: &Service, document: &Document) -> Result<String, String> {
    formats::to_inchi(service, document.graph())
        .map_err(|e| format!("{e:?}"))
        .map(|(inchi, _)| inchi.split('/').nth(1).unwrap_or_default().to_owned())
}

/// Los aromáticos del encargo, con la fórmula que les toca entera.
const AROMATICS: [(&str, &str, &str); 13] = [
    ("benceno", "c1ccccc1", "C6H6"),
    ("naftaleno", "c1ccc2ccccc2c1", "C10H8"),
    ("antraceno", "c1ccc2cc3ccccc3cc2c1", "C14H10"),
    ("fenantreno", "c1ccc2c(c1)ccc1ccccc12", "C14H10"),
    ("pireno", "c1cc2ccc3cccc4ccc(c1)c2c34", "C16H10"),
    ("coroneno", "c1cc2ccc3ccc4ccc5ccc6ccc1c1c2c3c4c5c61", "C24H12"),
    ("piridina", "c1ccncc1", "C5H5N"),
    ("pirrol", "c1cc[nH]c1", "C4H5N"),
    ("furano", "c1ccoc1", "C4H4O"),
    ("tiofeno", "c1ccsc1", "C4H4S"),
    ("indol", "c1ccc2[nH]ccc2c1", "C8H7N"),
    ("tropilio", "[cH+]1cccccc1", "C7H7"),
    ("ciclopentadienuro", "[cH-]1cccc1", "C5H5"),
];

#[test]
fn every_aromatic_is_itself_when_it_is_drawn_with_the_ring_tool() {
    let service = service();
    for (name, smiles, formula) in AROMATICS {
        let document = drawn(&service, smiles);
        let got = formula_of(&service, &document).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(got, formula, "{name}: la fórmula cambió al marcar los anillos");
    }
}

#[test]
fn breaking_a_ring_does_not_lose_the_analysis() {
    let service = service();
    for (name, smiles, _) in AROMATICS {
        let mut document = drawn(&service, smiles);
        // Un enlace de anillo, el primero que haya.
        let rings = document.graph().ring_bonds();
        let victim = document.graph().bonds().find(|b| rings.contains(&b.id)).expect("hay anillo").id;
        document.begin("Borrar enlace");
        document.remove_bond(victim);
        document.commit();
        let got = smiles_of(&service, &document);
        assert!(got.is_ok(), "{name}: tras abrir un anillo, {}", got.unwrap_err());
    }
}

#[test]
fn deleting_bonds_and_atoms_until_it_is_a_chain_keeps_the_analysis() {
    let service = service();
    for (name, smiles, _) in AROMATICS {
        let mut document = drawn(&service, smiles);
        // Lo del propietario: quitar enlaces de anillo hasta que no quede
        // ninguno, y después un átomo.
        for _ in 0..40 {
            let rings = document.graph().ring_bonds();
            let Some(victim) = document.graph().bonds().find(|b| rings.contains(&b.id)).map(|b| b.id) else {
                break;
            };
            document.begin("Borrar enlace");
            document.remove_bond(victim);
            document.commit();
            let got = smiles_of(&service, &document);
            assert!(got.is_ok(), "{name}: por el camino, {}", got.unwrap_err());
        }
        assert!(document.graph().ring_bonds().is_empty(), "{name}: quedan anillos");
        let last = document.graph().atoms().next().expect("quedan átomos").id;
        document.begin("Borrar átomo");
        document.remove_atom(last);
        document.commit();
        let got = smiles_of(&service, &document);
        assert!(got.is_ok(), "{name}: tras quitar un átomo, {}", got.unwrap_err());
        // Y no queda ni una marca aromática fuera de un anillo.
        let rings = document.graph().ring_bonds();
        assert!(
            !document.graph().bonds().any(|b| b.is_aromatic && !rings.contains(&b.id)),
            "{name}: quedan marcas aromáticas fuera de los anillos"
        );
    }
}

#[test]
fn opening_one_ring_of_a_fused_system_leaves_the_other_aromatic() {
    // Naftaleno: al abrir un anillo, el otro sigue siendo aromático. No se
    // trata de barrer todas las marcas, sino las que la edición invalidó.
    let service = service();
    let mut document = drawn(&service, "c1ccc2ccccc2c1");
    let before = document.graph().bonds().filter(|b| b.is_aromatic).count();
    assert_eq!(before, 11, "el naftaleno dibujado tiene once enlaces de anillo");

    // Un enlace que sólo pertenece a un anillo, no el de la fusión.
    let shared: Vec<_> = document
        .graph()
        .atoms()
        .filter(|a| document.graph().bonds_of(a.id).count() == 3)
        .map(|a| a.id)
        .collect();
    let victim = document
        .graph()
        .bonds()
        .find(|b| !shared.contains(&b.a1_id) && !shared.contains(&b.a2_id))
        .expect("un enlace lejos de la fusión")
        .id;
    document.begin("Borrar enlace");
    document.remove_bond(victim);
    document.commit();

    let rings = document.graph().ring_bonds();
    let left = document.graph().bonds().filter(|b| b.is_aromatic).count();
    assert_eq!(left, rings.len(), "quedan marcas fuera de anillo o se han barrido de más");
    assert_eq!(left, 6, "el anillo que sigue cerrado tiene que seguir aromático");
    assert!(smiles_of(&service, &document).is_ok(), "el naftaleno abierto no se analiza");
}

#[test]
fn undoing_the_deletion_brings_the_aromatic_ring_back() {
    let service = service();
    let mut document = drawn(&service, "c1ccccc1");
    let before = formula_of(&service, &document).expect("el benceno");
    let victim = document.graph().bonds().next().expect("hay enlaces").id;
    document.begin("Borrar enlace");
    document.remove_bond(victim);
    document.commit();
    assert!(smiles_of(&service, &document).is_ok(), "el benceno abierto no se analiza");
    assert_eq!(document.graph().bonds().filter(|b| b.is_aromatic).count(), 0, "quedan marcas");

    document.undo();
    assert_eq!(
        document.graph().bonds().filter(|b| b.is_aromatic).count(),
        6,
        "deshacer no devolvió las marcas aromáticas"
    );
    assert_eq!(formula_of(&service, &document).ok(), Some(before.clone()), "deshacer cambió la molécula");

    document.redo();
    assert!(smiles_of(&service, &document).is_ok(), "rehacer deja la molécula sin análisis");
    document.undo();
    assert_eq!(formula_of(&service, &document).ok(), Some(before), "la segunda vuelta cambió la molécula");
}

#[test]
fn the_owners_two_experimental_cases_are_analysed() {
    // Las dos cadenas que el propietario dejó tras borrar: 17 carbonos con 7
    // dobles enlaces y 20 carbonos con 8. Ninguna tiene anillos.
    let service = service();
    for (name, smiles, atoms, doubles, formula) in [
        ("caso A", "C=CC=CC=CC=CC=C(C)C=CC(C)=CC", 17, 7, "C17H22"),
        ("caso B", "C=CC=CC=CC(C)=CC=C(C)C=CC(=C)C=CCC", 20, 8, "C20H26"),
    ] {
        let graph = formats::from_smiles(&service, smiles).expect("se pudo leer");
        assert_eq!(graph.atoms().count(), atoms, "{name}: no son {atoms} carbonos");
        assert_eq!(
            graph.bonds().filter(|b| b.order == 2).count(),
            doubles,
            "{name}: no son {doubles} dobles enlaces"
        );
        assert!(graph.ring_bonds().is_empty(), "{name}: tiene anillos");
        let (inchi, _) = formats::to_inchi(&service, &graph).expect("el InChI");
        assert_eq!(inchi.split('/').nth(1), Some(formula), "{name}: la fórmula no es la esperada");
    }
}

#[test]
fn two_ways_of_drawing_the_same_thing_end_up_the_same() {
    // El mismo benceno dibujado con la herramienta de anillo aromático y
    // escrito en SMILES de Kekulé: la misma molécula.
    let service = service();
    let by_tool = drawn(&service, "c1ccccc1");
    let by_text = {
        let graph = formats::from_smiles(&service, "C1=CC=CC=C1").expect("se pudo leer");
        let mut d = Document::new();
        let mut map = std::collections::HashMap::new();
        for atom in graph.atoms() {
            let mut copy = atom.clone();
            copy.id = chemuson_document::AtomId::default();
            map.insert(atom.id, d.add_atom(copy));
        }
        for bond in graph.bonds() {
            let mut copy = Bond::new(map[&bond.a1_id], map[&bond.a2_id]);
            copy.order = bond.order;
            d.add_bond(copy).expect("el enlace");
        }
        d
    };
    assert_eq!(
        formula_of(&service, &by_tool).ok(),
        formula_of(&service, &by_text).ok(),
        "dos maneras de dibujar el benceno dan moléculas distintas"
    );

    // Y rotas por el mismo sitio, también.
    // Por un enlace sencillo en los dos: el reparto de líneas de cada uno
    // puede empezar por donde quiera, y abrir por un doble o por un sencillo
    // no deja la misma cadena.
    let open = |mut d: Document| {
        let victim = d.graph().bonds().find(|b| b.order == 1).expect("hay sencillos").id;
        d.begin("Borrar enlace");
        d.remove_bond(victim);
        d.commit();
        d
    };
    let (a, b) = (open(by_tool), open(by_text));
    assert_eq!(
        formula_of(&service, &a).ok(),
        formula_of(&service, &b).ok(),
        "al abrirlos por el mismo sitio dejan de ser la misma molécula"
    );
}

/// Un átomo suelto para que `drawn` no dependa de que exista `AtomId::default`.
#[allow(dead_code)]
fn unused(_: Atom) {}

// --- Lo mismo, pero con la aplicación de verdad -----------------------------

/// La secuencia del propietario, hecha con la herramienta de anillo, el
/// ratón y el teclado: dibujar aromáticos, borrarlos a trozos y pedir el
/// análisis.
mod con_la_aplicacion {
    use chemuson_desktop::app::App;
    use chemuson_desktop::files::Folders;
    use chemuson_desktop::harness::Harness;
    use chemuson_editor::Tool;

    use super::{service, Service};

    struct Bench {
        h: Harness,
        folder: std::path::PathBuf,
    }

    impl Drop for Bench {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.folder);
        }
    }

    fn bench() -> Bench {
        static NEXT: std::sync::atomic::AtomicU32 = std::sync::atomic::AtomicU32::new(0);
        let id = NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let folder = std::env::temp_dir().join(format!("chemuson-arom-{}-{id}", std::process::id()));
        std::fs::create_dir_all(&folder).unwrap();
        let mut app = App::new(Folders { config: folder.join("c"), state: folder.join("s") });
        app.jobs.service = service();
        Bench { h: Harness::new(app, 1366.0, 768.0, 1.0), folder }
    }

    impl Bench {
        fn settle(&mut self) {
            for _ in 0..40 {
                self.h.settle();
                self.h.app.wait_for_jobs();
                if self.h.app.jobs.running.is_empty() {
                    break;
                }
            }
            self.h.settle();
        }

        /// Dibuja un anillo aromático con la herramienta, donde se le diga.
        fn ring(&mut self, size: usize, x: f64, y: f64) {
            self.h.app.editor(|e| {
                e.options.ring = chemuson_editor::RingSpec { size, aromatic: true };
                e.set_tool(Tool::Ring);
            });
            let at = self.h.at(x, y);
            self.h.click(at);
            self.settle();
        }

        fn bonds(&self) -> usize {
            self.h.app.tab().unwrap().editor.document.graph().bonds().count()
        }

        fn aromatic(&self) -> usize {
            self.h.app.tab().unwrap().editor.document.graph().bonds().filter(|b| b.is_aromatic).count()
        }

        /// Borra el primer enlace que encuentre, como quien lo señala y pulsa
        /// la tecla de borrar.
        fn delete_a_bond(&mut self) -> bool {
            let Some(id) =
                self.h.app.tab().and_then(|t| t.editor.document.graph().bonds().next().map(|b| b.id))
            else {
                return false;
            };
            self.h.app.editor(|e| {
                e.selection = chemuson_document::Selection::default();
                e.selection.bonds.insert(id);
            });
            self.h.key("Delete");
            self.settle();
            true
        }

        fn analysed(&mut self) -> Result<String, String> {
            let graph = self.h.app.tab().unwrap().editor.document.graph().clone();
            let service = service();
            chemuson_chemistry::formats::to_smiles(&service, &graph).map_err(|e| format!("{e:?}"))
        }
    }

    #[test]
    fn the_owners_sequence_never_loses_the_analysis() {
        let mut b = bench();
        // Dos anillos aromáticos de seis, como quien empieza un policíclico.
        b.ring(6, -60.0, 0.0);
        b.ring(6, 60.0, 0.0);
        assert!(b.bonds() >= 11, "no se dibujaron los dos anillos: {} enlaces", b.bonds());
        assert!(b.aromatic() >= 11, "la herramienta no marcó los anillos: {}", b.aromatic());
        assert!(b.analysed().is_ok(), "los anillos recién dibujados ya no se analizan");

        // Y ahora, a borrar enlaces de uno en uno, pidiendo el análisis
        // después de cada borrado. Esto es lo que dejaba la molécula sin
        // análisis con el mensaje «non-ring atom 0 marked aromatic».
        for paso in 1..=8 {
            if !b.delete_a_bond() {
                break;
            }
            let got = b.analysed();
            assert!(got.is_ok(), "tras el borrado {paso}: {}", got.unwrap_err());
        }
    }

    #[test]
    fn what_is_left_travels_and_comes_back_the_same() {
        let mut b = bench();
        b.ring(6, 0.0, 0.0);
        b.delete_a_bond();
        let before = b.analysed().expect("el anillo abierto se analiza");

        // Copiar y pegar en otro documento.
        b.h.key("Ctrl+A");
        b.settle();
        b.h.app.run(chemuson_desktop::commands::find("edit.copy"));
        b.settle();
        b.h.app.new_tab();
        b.settle();
        b.h.app.run(chemuson_desktop::commands::find("edit.paste"));
        b.settle();
        assert_eq!(b.analysed().ok().as_deref(), Some(&*before), "pegar cambió la molécula");

        // Guardar y volver a abrir.
        let path = b.folder.join("abierto.cmsn");
        b.h.app.tab_mut().unwrap().path = Some(path.clone());
        b.h.key("Ctrl+S");
        b.settle();
        let reopened = chemuson_document::load_file(&path).expect("se vuelve a abrir");
        let service: Service = service();
        let after = chemuson_chemistry::formats::to_smiles(&service, reopened.graph())
            .expect("lo guardado se analiza");
        assert_eq!(after, before, "guardar y abrir cambió la molécula");
    }
}

// --- El aviso cuando queda una ambigüedad de verdad -------------------------

#[test]
fn an_aromatic_that_cannot_be_shared_out_is_reported_on_the_sheet() {
    use chemuson_document::graph::ValenceProblem;
    // Un trozo de anillo aromático que sigue cerrado pero que ya no puede
    // repartirse en simples y dobles: tres carbonos marcados aromáticos en un
    // triángulo. El análisis no se cae; el aviso lo dice y señala los átomos.
    let mut document = Document::new();
    let ids: Vec<_> = (0..3)
        .map(|i| {
            let a = f64::from(i) * std::f64::consts::TAU / 3.0;
            document.add_atom(Atom::new("C", 40.0 * a.cos(), 40.0 * a.sin()))
        })
        .collect();
    for i in 0..3 {
        let mut bond = Bond::new(ids[i], ids[(i + 1) % 3]);
        bond.is_aromatic = true;
        document.add_bond(bond).expect("el enlace");
    }
    let issues = document.graph().valence_issues();
    let unkekulizable: Vec<_> =
        issues.iter().filter(|i| i.problem == ValenceProblem::Unkekulizable).collect();
    assert_eq!(unkekulizable.len(), 1, "debería sobrar un átomo sin pareja: {issues:?}");
    let issue = unkekulizable[0];
    assert!(ids.contains(&issue.atom), "el aviso no señala un átomo del anillo");
    assert!(issue.message().contains("aromático"), "el aviso no está en español: {}", issue.message());
    assert!(!issue.hint().is_empty(), "el aviso no dice qué hacer");
}

#[test]
fn a_healthy_aromatic_says_nothing() {
    use chemuson_document::graph::ValenceProblem;
    let service = service();
    for (name, smiles, _) in AROMATICS {
        let document = drawn(&service, smiles);
        let noisy: Vec<_> = document
            .graph()
            .valence_issues()
            .into_iter()
            .filter(|i| i.problem == ValenceProblem::Unkekulizable)
            .collect();
        assert!(noisy.is_empty(), "{name}: un aromático sano no debería avisar de nada: {noisy:?}");
    }
}

/// La secuencia entera que hizo el propietario, hasta el final: borrar
/// enlaces de un aromático fusionado —el coroneno entre ellos— hasta dejar
/// un grafo sin ciclos, y comprobar el análisis **después de cada paso** y
/// después de deshacer, rehacer, guardar, reabrir, copiar y pegar.
#[test]
fn the_whole_sequence_from_a_fused_aromatic_down_to_a_chain_keeps_the_analysis() {
    let service = service();
    for (name, smiles) in [
        ("coroneno", "c1cc2ccc3ccc4ccc5ccc6ccc1c1c2c3c4c5c61"),
        ("pireno", "c1cc2ccc3cccc4ccc(c1)c2c34"),
        ("antraceno", "c1ccc2cc3ccccc3cc2c1"),
    ] {
        let mut document = drawn(&service, smiles);
        let start = formula_of(&service, &document).unwrap_or_else(|e| panic!("{name}: {e}"));
        let mut steps = 0;
        // Uno a uno, los enlaces de anillo. Tras cada borrado, el análisis.
        loop {
            let rings = document.graph().ring_bonds();
            let Some(victim) = document.graph().bonds().find(|b| rings.contains(&b.id)).map(|b| b.id) else {
                break;
            };
            document.begin("Borrar enlace");
            document.remove_bond(victim);
            document.commit();
            steps += 1;
            let got = smiles_of(&service, &document);
            assert!(got.is_ok(), "{name}: en el paso {steps}, {}", got.unwrap_err());
            // Y ninguna marca aromática sobrevive fuera de un anillo.
            let rings = document.graph().ring_bonds();
            assert!(
                !document.graph().bonds().any(|b| b.is_aromatic && !rings.contains(&b.id)),
                "{name}: paso {steps}, marca aromática fuera de anillo"
            );
        }
        assert!(steps >= 3, "{name}: sólo {steps} pasos");

        // Deshacer hasta el principio, comprobando cada vuelta atrás.
        for back in 0..steps {
            document.undo();
            let got = smiles_of(&service, &document);
            assert!(got.is_ok(), "{name}: deshaciendo {back}, {}", got.unwrap_err());
        }
        let again = formula_of(&service, &document);
        assert_eq!(again.ok().as_deref(), Some(&*start), "{name}: deshacer no devolvió la molécula");
        assert_eq!(
            document.graph().bonds().filter(|b| b.is_aromatic).count(),
            document.graph().ring_bonds().len(),
            "{name}: deshacer no devolvió las marcas"
        );

        // Y rehacer hasta el final, comprobando cada paso adelante.
        for forward in 0..steps {
            document.redo();
            let got = smiles_of(&service, &document);
            assert!(got.is_ok(), "{name}: rehaciendo {forward}, {}", got.unwrap_err());
        }
        let ruined = smiles_of(&service, &document).expect("lo deshecho y rehecho se analiza");

        // Guardar y reabrir: lo que se guarda es lo que se lee.
        let folder = std::env::temp_dir().join(format!("chemuson-aromatico-{}", std::process::id()));
        std::fs::create_dir_all(&folder).expect("carpeta");
        let file = folder.join(format!("{name}.cmsn"));
        chemuson_document::persistence::save_file(&file, &document).expect("guardar");
        let reopened = chemuson_document::persistence::load_file(&file).expect("reabrir");
        assert_eq!(
            smiles_of(&service, &reopened).ok().as_deref(),
            Some(&*ruined),
            "{name}: reabierto no dice lo mismo"
        );

        // Copiar y pegar, por donde va de verdad lo copiado: el JSON del
        // portapapeles.
        let copied = chemuson_document::fragment::Fragment::from_document(reopened);
        let text = copied.to_json();
        let pasted = chemuson_document::fragment::Fragment::from_json(text.as_bytes()).expect("pegar");
        let mut target = Document::new();
        pasted.insert_into(&mut target, 30.0, 30.0);
        assert_eq!(
            smiles_of(&service, &target).ok().as_deref(),
            Some(&*ruined),
            "{name}: lo pegado no dice lo mismo"
        );
        let rings = target.graph().ring_bonds();
        assert!(
            !target.graph().bonds().any(|b| b.is_aromatic && !rings.contains(&b.id)),
            "{name}: lo pegado trae marcas aromáticas fuera de anillo"
        );
        _ = std::fs::remove_dir_all(&folder);
    }
}
