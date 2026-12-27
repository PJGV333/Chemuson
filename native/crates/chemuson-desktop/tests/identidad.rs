//! Matriz de identidad química: los mismos 38 casos de la campaña
//! estereoquímica, ahora sobre la aplicación nativa completa. Los InChI de
//! referencia vienen de PubChem (su CID va al lado), no de RDKit.
//!
//! Para cada caso se comprueba que la identidad aguanta copiar y pegar,
//! guardar y reabrir, pasar por MOL y por CML, y girar y reflejar el dibujo.
#![cfg(feature = "rdkit")]

use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};

use chemuson_chemistry::{cml, formats, worker, Format, Service};
use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use chemuson_document::{Document, MolGraph};

/// nombre, SMILES, InChI de PubChem, CID.
const REFERENCES: &[(&str, &str, &str, u32)] = &[
    ("ácido L-láctico", r"C[C@@H](C(=O)O)O", "InChI=1S/C3H6O3/c1-2(4)3(5)6/h2,4H,1H3,(H,5,6)/t2-/m0/s1", 107689),
    ("(R)-2-butanol", r"CC[C@@H](C)O", "InChI=1S/C4H10O/c1-3-4(2)5/h4-5H,3H2,1-2H3/t4-/m1/s1", 84682),
    ("ácido meso-tartárico", r"[C@@H]([C@@H](C(=O)O)O)(C(=O)O)O", "InChI=1S/C4H6O6/c5-1(3(7)8)2(6)4(9)10/h1-2,5-6H,(H,7,8)(H,9,10)/t1-,2+", 447315),
    ("ácido D-tartárico", r"[C@H]([C@@H](C(=O)O)O)(C(=O)O)O", "InChI=1S/C4H6O6/c5-1(3(7)8)2(6)4(9)10/h1-2,5-6H,(H,7,8)(H,9,10)/t1-,2-/m0/s1", 439655),
    ("L-mentol", r"C[C@@H]1CC[C@H]([C@@H](C1)O)C(C)C", "InChI=1S/C10H20O/c1-7(2)9-5-4-8(3)6-10(9)11/h7-11H,4-6H2,1-3H3/t8-,9+,10-/m1/s1", 16666),
    ("esomeprazol", r"CC1=CN=C(C(=C1OC)C)C[S@](=O)C2=NC3=C(N2)C=C(C=C3)OC", "InChI=1S/C17H19N3O3S/c1-10-8-18-15(11(2)16(10)23-4)9-24(21)17-19-13-6-5-12(22-3)7-14(13)20-17/h5-8H,9H2,1-4H3,(H,19,20)/t24-/m0/s1", 9568614),
    ("morfina", r"CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O", "InChI=1S/C17H19NO3/c1-18-7-6-17-10-3-5-13(20)16(17)21-15-12(19)4-2-9(14(15)17)8-11(10)18/h2-5,10-11,13,16,19-20H,6-8H2,1H3/t10-,11+,13-,16-,17-/m0/s1", 5288826),
    ("artemisinina", r"C[C@@H]1CC[C@H]2[C@H](C(=O)O[C@H]3[C@@]24[C@H]1CC[C@](O3)(OO4)C)C", "InChI=1S/C15H22O5/c1-8-4-5-11-9(2)12(16)17-13-15(11)10(8)6-7-14(3,18-13)19-20-15/h8-11,13H,4-7H2,1-3H3/t8-,9-,10+,11+,13-,14-,15-/m1/s1", 68827),
    ("artemisinina, otro orden", r"C[C@@H]1CC[C@H]2[C@@H](C)C(=O)O[C@@H]3O[C@@]4(C)CC[C@@H]1[C@@]23OO4", "InChI=1S/C15H22O5/c1-8-4-5-11-9(2)12(16)17-13-15(11)10(8)6-7-14(3,18-13)19-20-15/h8-11,13H,4-7H2,1-3H3/t8-,9-,10+,11+,13-,14-,15-/m1/s1", 68827),
    ("colesterol", r"C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C", "InChI=1S/C27H46O/c1-18(2)7-6-8-19(3)23-11-12-24-22-10-9-20-17-21(28)13-15-26(20,4)25(22)14-16-27(23,24)5/h9,18-19,21-25,28H,6-8,10-17H2,1-5H3/t19-,21+,22+,23-,24+,25+,26+,27-/m1/s1", 5997),
    ("fluoroeteno", r"C=CF", "InChI=1S/C2H3F/c1-2-3/h2H,1H2", 6339),
    ("1,2-difluoroeteno", r"FC=CF", "InChI=1S/C2H2F2/c3-1-2-4/h1-2H", 14841),
    ("(E)-1,2-difluoroeteno", r"F/C=C/F", "InChI=1S/C2H2F2/c3-1-2-4/h1-2H/b2-1+", 5365501),
    ("(Z)-1,2-difluoroeteno", r"F/C=C\F", "InChI=1S/C2H2F2/c3-1-2-4/h1-2H/b2-1-", 5462921),
    ("ácido maleico", r"C(=C\C(=O)O)\C(=O)O", "InChI=1S/C4H4O4/c5-3(6)1-2-4(7)8/h1-2H,(H,5,6)(H,7,8)/b2-1-", 444266),
    ("ácido fumárico", r"C(=C/C(=O)O)\C(=O)O", "InChI=1S/C4H4O4/c5-3(6)1-2-4(7)8/h1-2H,(H,5,6)(H,7,8)/b2-1+", 444972),
    ("(E)-2-buteno", r"C/C=C/C", "InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3/b4-3+", 62695),
    ("(Z)-2-buteno", r"C/C=C\C", "InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3/b4-3-", 5287573),
    ("(E)-estilbeno", r"C1=CC=C(C=C1)/C=C/C2=CC=CC=C2", "InChI=1S/C14H12/c1-3-7-13(8-4-1)11-12-14-9-5-2-6-10-14/h1-12H/b12-11+", 638088),
    ("(Z)-estilbeno", r"C1=CC=C(C=C1)/C=C\C2=CC=CC=C2", "InChI=1S/C14H12/c1-3-7-13(8-4-1)11-12-14-9-5-2-6-10-14/h1-12H/b12-11-", 5356785),
];

/// Sin referencia externa: lo que se espera es lo que se escribió.
const WRITTEN: &[(&str, &str)] = &[
    ("2-buteno sin especificar", r"CC=CC"),
    ("estilbeno sin especificar", r"c1ccccc1C=Cc1ccccc1"),
    ("propeno", r"CC=C"),
    ("isobuteno", r"CC(C)=C"),
    ("(2R,3R)-2,3-diclorobutano", r"C[C@@H](Cl)[C@@H](C)Cl"),
    ("meso-2,3-diclorobutano", r"C[C@H](Cl)[C@@H](C)Cl"),
    ("fosfina quiral", r"CC[P@](C)c1ccccc1"),
    ("dos E", r"C/C=C/C=C/C"),
    ("E y sin especificar", r"C/C=C/CC=CC"),
    ("dos sin especificar", r"CC=CCC=CC"),
    ("R/S y alqueno sin especificar", r"C[C@H](O)CC=CC"),
    ("R/S y E", r"C[C@H](O)C/C=C/C"),
    ("E y centro sin especificar", r"CC(O)C/C=C/C"),
    ("deuterio E", r"[2H]/C=C/F"),
    ("deuterio Z", r"[2H]/C=C\F"),
    ("deuterio sin especificar", r"[2H]C=CF"),
    ("tritio y deuterio", r"[2H]/C([3H])=C/F"),
    ("cicloocteno sin especificar", r"C1CCCC=CCC1"),
];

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
    let folder = std::env::temp_dir().join(format!("chemuson-identidad-{}-{id}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
    app.jobs.service =
        Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()]);
    Bench { h: Harness::new(app, 1366.0, 768.0, 1.0), folder }
}

impl Bench {
    fn settle(&mut self) {
        for _ in 0..3 {
            self.h.frame();
            self.h.app.wait_for_jobs();
        }
        self.h.settle();
    }

    fn insert(&mut self, text: &str) {
        self.h.app.insert_structure(text.as_bytes().to_vec(), |_, error| panic!("{error}"));
        self.settle();
    }

    fn run(&mut self, id: &str) {
        self.h.app.run(chemuson_desktop::commands::find(id));
        self.settle();
    }

    fn document(&self) -> &Document {
        &self.h.app.tab().unwrap().editor.document
    }

    fn graph(&self) -> MolGraph {
        self.document().graph().clone()
    }

    fn service(&self) -> Service {
        self.h.app.jobs.service.clone()
    }

    /// El InChI de lo que hay en la hoja, tal como lo copiaría el usuario.
    fn inchi(&mut self) -> String {
        self.run("copy.inchi");
        self.h.app.clip_text().unwrap_or_default().trim().to_owned()
    }

    fn start(&mut self, smiles: &str) -> String {
        self.run("file.new");
        self.insert(smiles);
        self.h.app.editor(|e| e.select(Default::default()));
        self.settle();
        self.inchi()
    }
}

/// Todos los casos, con su InChI esperado cuando hay referencia externa.
fn all() -> Vec<(&'static str, &'static str, Option<&'static str>)> {
    REFERENCES
        .iter()
        .map(|(name, smiles, inchi, _cid)| (*name, *smiles, Some(*inchi)))
        .chain(WRITTEN.iter().map(|(name, smiles)| (*name, *smiles, None)))
        .collect()
}

#[test]
fn every_case_arrives_with_the_identity_pubchem_gives() {
    let mut b = bench();
    let mut seen = 0;
    for (name, smiles, expected) in all() {
        let inchi = b.start(smiles);
        assert!(!inchi.is_empty(), "{name}: no se pudo calcular el InChI");
        if let Some(expected) = expected {
            assert_eq!(inchi, expected, "{name}: no coincide con PubChem");
        }
        seen += 1;
    }
    assert_eq!(seen, 38, "faltan casos de la matriz");
}

#[test]
fn copying_pasting_saving_and_reopening_keep_the_identity() {
    let mut b = bench();
    for (index, (name, smiles, _)) in all().into_iter().enumerate() {
        let before = b.start(smiles);
        b.h.key("Ctrl+A");
        b.h.key("Ctrl+C");
        b.run("file.new");
        b.h.key("Ctrl+V");
        b.settle();
        b.h.app.editor(|e| e.select(Default::default()));
        assert_eq!(b.inchi(), before, "{name}: cambió al copiar y pegar");

        let file = b.folder.join(format!("caso-{index}.cmsn"));
        b.h.app.tab_mut().unwrap().path = Some(file.clone());
        b.h.key("Ctrl+S");
        b.settle();
        b.h.key("Ctrl+W");
        b.settle();
        b.h.app.open_path(&file);
        b.settle();
        assert_eq!(b.inchi(), before, "{name}: cambió al guardar y abrir");
        let _ = std::fs::remove_file(&file);
    }
}

#[test]
fn going_through_mol_and_cml_keeps_the_identity() {
    let mut b = bench();
    for (name, smiles, _) in all() {
        let before = b.start(smiles);
        let service = b.service();
        let graph = b.graph();

        let mol = formats::export(&service, &graph, Format::Mol).expect("escribir MOL").text;
        let again = formats::from_mol(&service, &mol).expect("leer MOL");
        let (inchi, _) = formats::to_inchi(&service, &again).expect("InChI del MOL");
        assert_eq!(inchi, before, "{name}: cambió al pasar por MOL");

        let text = cml::write(&service, &graph);
        let reading = cml::read(&service, &text).expect("leer CML");
        let (inchi, _) = formats::to_inchi(&service, &reading.graph).expect("InChI del CML");
        assert_eq!(inchi, before, "{name}: cambió al pasar por CML");
    }
}

#[test]
fn turning_and_mirroring_the_drawing_keep_the_molecule() {
    let mut b = bench();
    for (name, smiles, _) in all() {
        let before = b.start(smiles);
        b.h.key("Ctrl+A");
        b.run("arrange.left_90");
        b.h.app.editor(|e| e.select(Default::default()));
        assert_eq!(b.inchi(), before, "{name}: girar cambió la molécula");

        b.h.key("Ctrl+A");
        b.run("arrange.flip_h");
        b.h.app.editor(|e| e.select(Default::default()));
        assert_eq!(b.inchi(), before, "{name}: reflejar cambió la molécula");
    }
}
