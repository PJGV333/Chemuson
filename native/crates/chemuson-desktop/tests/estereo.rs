//! La configuración, antes y después de todo lo que se le hace a un dibujo.
//!
//! Una molécula por cada clase de estereoquímica que ChemUSON lee, y otra por cada manera de no declararla.
//! Lo declarado tiene que salir igual de cada paso, y lo que no se declaró, seguir sin declararse: un
//! enlace que nadie ha dicho si es E o Z no puede volver siendo E.
#![cfg(feature = "rdkit")]

use chemuson_chemistry::{cml, formats, naming, redraw, worker, Cancel, Format, Service};
use chemuson_document::fragment::Fragment;
use chemuson_document::{persistence, Atom, Bond, BondStereo, Document, MolGraph, Selection};
use chemuson_editor::transform::{self, Axis};

fn service() -> Service {
    Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()])
}

/// clase, SMILES, descriptores que tiene que decir el nombre.
const DECLARED: &[(&str, &str, &str)] = &[
    ("centro tetraédrico", "C[C@H](O)CC", "(2S)"),
    ("varios centros", "N[C@@H]([C@H](O)C)C(=O)N[C@@H](C)C#N", "(2S,3R)-2-amino-N-[(1S)-"),
    ("meso", "C[C@H](Cl)[C@@H](C)Cl", "(2R,3S)"),
    ("pseudoasimétrico", "C[C@H](O)[C@H](O)[C@@H](C)O", "(2R,3s,4S)"),
    ("pseudoasimétrico, el otro", "C[C@H](O)[C@@H](O)[C@@H](C)O", "(2R,3r,4S)"),
    ("anillo cis con centros r y s", "C[C@H]1CC[C@@H](O)CC1", "(1s,4s)"),
    ("dobles conjugados", r"C/C=C/C=C\C(=O)O", "(2Z,4E)"),
    ("dobles conjugados, tres seguidos", r"F/C=C/C(Cl)=C(F)\C=C/Br", "(1Z,3Z,5E)"),
    ("insaturación en un anillo grande", r"C1CCC/C=C/CC1", "(1E)"),
    ("macrociclo", r"O=C1CCCCCCC/C=C\CCCCCCC1", "(9Z)"),
    ("sistema con puentes", "C[C@@]12CC[C@@H](CC1=O)C2(C)C", "(1S,4S)"),
    ("amonio cuaternario", "CC[N@+](C)(CCC)c1ccccc1", "(R)-N-ethyl"),
    ("sulfóxido", "C[S@](=O)c1ccccc1", "[(S)-"),
    ("fosfina", "CC[P@](C)c1ccccc1", "(S)-"),
    ("centro por deuterio", "C[C@H]([2H])O", "(1S)"),
    ("centro por carbono 13", "C[C@H](O)[13CH3]", "(2S)"),
    ("doble con isótopo", r"[2H]/C=C/F", "(1E)"),
    // Un enlace sencillo sirve de referencia a dos dobles: RDKit se contradecía al repartirlas, y uno
    // volvía del revés al abrir un MOL.
    (
        "polieno ramificado",
        r"CCC/C=C(\C=C)/C(=C\C(=C\C=C)\C=C)/C(=C/C(=C/CC)/C=C)/C(=C/C)/C=C\C",
        "(3E,5E,7E,9E)",
    ),
    ("quinina, con el N escrito", "C=C[C@H]1C[N@]2CC[C@H]1C[C@H]2[C@H](O)c1ccnc2ccc(OC)cc12", "(2S,4S,5R)"),
    ("con otro centro lejos y sin declarar", "CN(C)[C@H]1C[C@H](CS(=O)(=O)N2CC(Cl)C2)C1", "(1r,3r)"),
];

fn document(graph: &MolGraph) -> Document {
    let mut document = Document::new();
    document.begin("Montar");
    graph.atoms().for_each(|atom| _ = document.add_atom(Atom::clone(atom)));
    graph.bonds().for_each(|bond| _ = document.add_bond(Bond::clone(bond)));
    document.commit();
    document
}

/// La molécula después de cada cosa que se le puede hacer sin cambiarla.
fn handled(service: &Service, graph: &MolGraph) -> Vec<(String, MolGraph)> {
    let mut out: Vec<(String, MolGraph)> = Vec::new();
    let mol = formats::to_mol(service, graph).expect("escribir MOL");
    out.push(("MOL".into(), formats::from_mol(service, &mol).expect("leer MOL")));
    out.push(("CML".into(), cml::read(service, &cml::write(service, graph)).expect("leer CML").graph));
    let saved = persistence::to_string(&document(graph));
    let opened = persistence::from_slice(saved.as_bytes()).expect("abrir");
    out.push(("guardar y abrir".into(), opened.graph().clone()));
    let source = document(graph);
    let copied = Fragment::capture(&source, &Selection::all(&source)).expect("copiar");
    let mut target = Document::new();
    let pasted = Fragment::from_json(copied.to_json().as_bytes()).expect("el fragmento");
    pasted.insert_into(&mut target, 31.0, -12.0);
    out.push(("copiar y pegar".into(), target.graph().clone()));
    for degrees in [30.0f64, 90.0, 180.0, 217.0] {
        let (sin, cos) = degrees.to_radians().sin_cos();
        let mut turned = graph.clone();
        for atom in graph.atoms() {
            let (x, y) = (atom.x * cos - atom.y * sin, atom.x * sin + atom.y * cos);
            turned.put_atom(Atom { x, y, ..atom.clone() });
        }
        out.push((format!("girar {degrees}°"), turned));
    }
    for (name, axis) in [("reflejar a los lados", Axis::Horizontal), ("de arriba abajo", Axis::Vertical)] {
        let mut mirrored = document(graph);
        let all = Selection::all(&mirrored);
        transform::flip(&mut mirrored, &all, axis).expect("reflejar");
        out.push((name.into(), mirrored.graph().clone()));
        mirrored.undo();
        out.push((format!("{name}, deshecho"), mirrored.graph().clone()));
        mirrored.redo();
        out.push((format!("{name}, rehecho"), mirrored.graph().clone()));
    }
    for molecule in graph.components() {
        let cancel = Cancel::default();
        let layouts = redraw::layouts(service, graph, &molecule, 40.0, redraw::Aim::Clean, &cancel);
        for layout in layouts.expect("Clean 2D") {
            out.push((format!("Clean 2D, «{}»", layout.name), redraw::apply(graph, &layout)));
        }
    }
    // Cambiar un enlace, el que sea, y volver atrás.
    for bond in graph.bonds().map(|bond| bond.id) {
        let mut edited = document(graph);
        edited.begin("Cambiar");
        edited.edit_bond(bond, |one| {
            (one.order, one.stereo, one.stereo_ez) =
                (if one.order == 1 { 2 } else { 1 }, BondStereo::None, None)
        });
        edited.commit();
        edited.undo();
        edited.redo();
        edited.undo();
        out.push((format!("cambiar el enlace {bond} y deshacer"), edited.graph().clone()));
    }
    out
}

fn told(service: &Service, graph: &MolGraph) -> (String, String) {
    let report = naming::describe(service, graph, &Cancel::default()).expect("el nombre");
    let name = report.name.map_or_else(|| format!("sin nombre: {:?}", report.why), |name| name.text);
    (formats::to_inchi(service, graph).expect("el InChI").0, name)
}

#[test]
fn what_is_declared_comes_out_the_same_from_everything() {
    let service = service();
    for (class, smiles, letters) in DECLARED {
        let graph = formats::from_smiles(&service, smiles).expect("leer");
        let before = told(&service, &graph);
        assert!(before.1.contains(letters), "{class}: «{}» no dice {letters}", before.1);
        let text = formats::to_smiles(&service, &graph).expect("escribir SMILES");
        let again = formats::from_smiles(&service, &text).expect("leer SMILES");
        assert_eq!(told(&service, &again), before, "{class}: el SMILES {text} dice otra cosa");
        for (what, after) in handled(&service, &graph) {
            assert_eq!(told(&service, &after), before, "{class}: {what}");
        }
    }
}

/// clase, SMILES, y qué doble enlace se marca a mano como «no se sabe» (cruzado).
const SILENT: &[(&str, &str, Option<usize>)] = &[
    ("centro", "CCC(C)O", None),
    ("un centro de dos", "C[C@H](O)C(C)Cl", None),
    ("doble enlace", "CC=CC", None),
    ("un doble de dos", "C/C=C/CC=CC", None),
    ("aleno", "CC=C=CC", None),
    ("sulfóxido", "CS(=O)c1ccccc1", None),
    ("el doble de en medio", "C/C=C/C=C/C=C/C", Some(1)),
    ("el doble de en medio, con halógenos", r"F/C=C/C(Cl)=C(F)/C=C/Br", Some(1)),
    ("uno interior de cuatro", "C/C=C/C=C/C=C/C=C/C", Some(2)),
];

fn silent(service: &Service, smiles: &str, crossed: Option<usize>) -> MolGraph {
    let mut graph = formats::from_smiles(service, smiles).expect("leer");
    if let Some(at) = crossed {
        let bond = graph.bonds().filter(|bond| bond.order == 2).nth(at).expect("el doble").clone();
        graph.put_bond(Bond { stereo: BondStereo::Either, stereo_ez: None, ..bond });
    }
    graph
}

#[test]
fn what_is_not_declared_stays_undeclared() {
    let service = service();
    for (class, smiles, crossed) in SILENT {
        let graph = silent(&service, smiles, *crossed);
        let before = told(&service, &graph);
        assert!(!before.1.contains("sin nombre"), "{class}: {}", before.1);
        for (what, after) in handled(&service, &graph) {
            assert_eq!(told(&service, &after), before, "{class}: {what}");
        }
    }
}

/// Entre dos dobles declarados, las marcas de los vecinos parecen declarar también el de en medio.
#[test]
fn a_crossed_bond_between_two_declared_ones_is_not_given_a_side() {
    let service = service();
    let graph = silent(&service, "C/C=C/C=C/C=C/C", Some(1));
    let (inchi, name) = told(&service, &graph);
    assert_eq!(name, "(2E,6E)-octa-2,4,6-triene");
    assert!(inchi.ends_with("/b5-3+,6-4+,8-7?"), "{inchi}");
    // SMILES no sabe callarlo: RDKit lo relee como E. Se escribe, y se avisa de que dice otra cosa.
    let smiles = formats::export(&service, &graph, Format::Smiles).expect("exportar");
    assert!(smiles.losses.changed, "no avisa de que {} dice de más", smiles.text);
    let mol = formats::export(&service, &graph, Format::Mol).expect("exportar");
    assert!(!mol.losses.changed, "el MOL sí sabe decirlo");
}

/// Un centro sin cuña con sus tres enlaces a 120° justos no es un dibujo que se lea mal: no declara nada.
#[test]
fn a_flat_centre_at_exact_angles_declares_nothing() {
    let service = service();
    let mut graph = MolGraph::new();
    let centre = graph.put_atom(Atom::new("C", 0.0, 0.0));
    let root = 3f64.sqrt() * 20.0;
    for (element, x, y) in [("F", 0.0, -40.0), ("Cl", root, 20.0), ("Br", -root, 20.0)] {
        let to = graph.put_atom(Atom::new(element, x, y));
        graph.put_bond(Bond::new(centre, to));
    }
    assert_eq!(told(&service, &graph).1, "bromo(chloro)(fluoro)methane");
}

/// El reflejo sin dar la vuelta a las cuñas sí cambia la molécula, y cambiar una cuña también: si esto no se
/// notara, lo de arriba no probaría nada.
#[test]
fn a_real_change_is_noticed() {
    let service = service();
    for smiles in ["C[C@H](O)CC", "C[S@](=O)c1ccccc1", "CC[N@+](C)(CCC)c1ccccc1", "C[C@H]([2H])O"] {
        let graph = formats::from_smiles(&service, smiles).expect("leer");
        let before = told(&service, &graph);
        let mut mirrored = graph.clone();
        graph.atoms().for_each(|atom| _ = mirrored.put_atom(Atom { x: -atom.x, ..atom.clone() }));
        let after = told(&service, &mirrored);
        assert!(after.0 != before.0 && after.1 != before.1, "{smiles}: {after:?}");
    }
}

/// Un tiolato es S⁻: la hoja no le pone el hidrógeno que no tiene, venga del texto, de un MOL o a mano.
#[test]
fn a_thiolate_carries_no_hydrogen() {
    let service = service();
    let graph = formats::from_smiles(&service, "CC[S-]").expect("leer");
    let mol = formats::to_mol(&service, &graph).expect("escribir");
    let read = formats::from_mol(&service, &mol).expect("leer MOL");
    for graph in [&graph, &read] {
        let sulfur = graph.atoms().find(|atom| atom.element == "S").expect("el azufre").id;
        assert_eq!(graph.total_hydrogens(sulfur), 0);
        assert_eq!(told(&service, graph).1, "ethanethiolate");
    }
}

/// Un centro declarado que depende de otro que no: el nombre dice la letra si es siempre la misma, calla
/// si la cuña no dice nada, y avisa si dice algo que no sabe contar. Nunca la calla sin más.
#[test]
fn a_wedge_that_depends_on_a_missing_one_is_told_or_warned() {
    let service = service();
    let report = |smiles: &str| {
        let graph = formats::from_smiles(&service, smiles).expect("leer");
        naming::describe(&service, &graph, &Cancel::default()).expect("el informe")
    };
    for (smiles, name) in [
        ("C[C@H]1CC[C@H](CC=CC)CC1", "(1r,4r)-1-(but-2-en-1-yl)-4-methylcyclohexane"),
        ("C[C@H]1CCC(O)CC1", "4-methylcyclohexan-1-ol"),
        ("CC(O)[C@H](O)C(C)O", "pentane-2,3,4-triol"),
    ] {
        assert_eq!(report(smiles).name.map(|name| name.text).as_deref(), Some(name), "{smiles}");
    }
    for smiles in ["CC(O)[C@H](Cl)[C@H](C)O", "C[C@H]1CC(C)C[C@H](C)C1", "C/C=C/[C@H](O)C=CC"] {
        let report = report(smiles);
        assert!(report.name.is_none() && report.partial.is_some(), "{smiles}: {report:?}");
    }
}

/// Ningún dibujo plano sostiene la mano de un nitrógeno atrapado en un anillo: se avisa, salvo que los
/// carbonos ya la fijen.
#[test]
fn the_hand_of_a_trapped_nitrogen_is_warned_when_it_is_lost() {
    let service = service();
    let warned = |smiles: &str| {
        let (graph, warning) = formats::from_smiles_telling(&service, smiles).expect("leer");
        formats::to_inchi(&service, &graph).expect("el InChI");
        warning.is_some()
    };
    assert!(warned("C[N@]1C[C@@H]1C"));
    assert!(warned("C[C@@H]1[C@H](C)[N@]1C1CCCCC1"));
    assert!(!warned("C=C[C@H]1C[N@]2CC[C@H]1C[C@H]2[C@H](O)c1ccnc2ccc(OC)cc12"));
    assert!(!warned("CN1C[C@@H]1C"));
}
