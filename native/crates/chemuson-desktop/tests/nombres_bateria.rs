//! Qué nombra bien el motor de nombres, qué nombra mal y qué no nombra.
//!
//! Antes de tocar `chemuson-chemistry/naming` hay que saber dónde está. Esta
//! batería lo mide: setenta y tres compuestos de las familias corrientes,
//! con el nombre que les corresponde al lado, y el veredicto de cada uno
//! **medido**, no supuesto.
//!
//! Tres veredictos:
//!
//! - `Right`: el motor da ese nombre.
//! - `Wrong`: da otro, y el otro está escrito aquí. No es una cuestión de
//!   estilo: es un nombre que describe otra molécula, o que no describe
//!   ninguna.
//! - `Style`: da otro, y la diferencia es de estilo —un localizador que la
//!   norma omite por innecesario—. De qué molécula se habla no cambia.
//! - `Silent`: no da nombre. Callarse no es un error —vale más que inventar—,
//!   pero es un hueco y se cuenta aparte.
//!
//! La prueba exige el reparto **exacto**. Si un caso mejora, la prueba cae y
//! hay que venir a cambiar su veredicto; si uno empeora, también. Es lo que
//! hace que la batería sirva para decidir.
//!
//! # Lo que esta batería no juzga
//!
//! Desde la campaña N.2 el nombre que se exige es el **preferido** por la IUPAC (2013): «ethanol» y
//! no «ethan-1-ol», «acetic acid» y no «ethanoic acid» (decisión del propietario).
#![cfg(feature = "rdkit")]

use chemuson_chemistry::client::Cancel;
use chemuson_chemistry::{formats, naming, worker, Service};

fn service() -> Service {
    Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()])
}

fn named(service: &Service, smiles: &str) -> Option<String> {
    let graph = formats::from_smiles(service, smiles).expect("se pudo leer el SMILES");
    naming::name(service, &graph, &Cancel::default()).expect("el motor contestó").map(|name| name.text)
}

#[derive(Debug, PartialEq, Eq)]
enum Verdict {
    /// El motor da el nombre que toca.
    Right,
    /// Da otro, y es éste: un nombre que describe otra molécula o ninguna. Desde la campaña N.1 no
    /// queda ninguno; el veredicto sigue aquí para el día en que vuelva a haberlo.
    #[allow(dead_code)]
    Wrong(&'static str),
    /// Da otro, y la diferencia es de estilo: un localizador que la norma
    /// omite por innecesario. De qué molécula se habla no cambia.
    #[allow(dead_code)]
    Style(&'static str),
    /// No da ninguno.
    Silent,
}

use Verdict::{Right, Silent, Style, Wrong};

/// (SMILES, el nombre que le corresponde, lo que hace el motor hoy)
const CASES: [(&str, &str, Verdict); 75] = [
    // Hidrocarburos y ramificaciones.
    ("CCCC", "butane", Right),
    ("CCCCCCCC", "octane", Right),
    ("CC(C)C", "2-methylpropane", Right),
    ("CCC(C)CC", "3-methylpentane", Right),
    ("CC(C)CC(C)C", "2,4-dimethylpentane", Right),
    ("CC=CC", "but-2-ene", Right),
    ("C=CC=C", "buta-1,3-diene", Right),
    ("CC#CC", "but-2-yne", Right),
    // Alcoholes y fenoles.
    ("CCO", "ethanol", Right),
    ("CC(C)CO", "2-methylpropan-1-ol", Right),
    ("CC(C)(C)O", "2-methylpropan-2-ol", Right),
    ("OCCO", "ethane-1,2-diol", Right),
    ("OCC(O)CO", "propane-1,2,3-triol", Right),
    ("Oc1ccccc1", "phenol", Right),
    ("c1ccc(O)cc1C", "3-methylphenol", Right),
    ("OCc1ccccc1", "phenylmethanol", Right),
    // Aldehídos y cetonas.
    ("CCC=O", "propanal", Right),
    ("CC(=O)C", "propan-2-one", Right),
    ("CC(C)=O", "propan-2-one", Right),
    ("CC(=O)CCO", "4-hydroxybutan-2-one", Right),
    ("O=C1CCC(=O)C1", "cyclopentane-1,3-dione", Right),
    ("O=C1CCCCC1", "cyclohexanone", Right),
    // La acetofenona: el motor no la nombra.
    ("c1ccc(cc1)C(=O)C", "1-phenylethan-1-one", Right),
    // Ácidos y derivados.
    ("CCC(=O)O", "propanoic acid", Right),
    ("CCC(C)C(=O)O", "2-methylbutanoic acid", Right),
    ("OCCCC(=O)O", "4-hydroxybutanoic acid", Right),
    ("OC(=O)CC(=O)O", "propanedioic acid", Right),
    ("C(=O)(O)C(=O)O", "oxalic acid", Right),
    ("OC(=O)C(C)O", "2-hydroxypropanoic acid", Right),
    ("OC(=O)c1ccccc1", "benzoic acid", Right),
    ("O=C(O)c1ccccc1C(=O)O", "benzene-1,2-dicarboxylic acid", Right),
    // El carbono del ciano no es de la cadena: el progenitor es propanoico.
    ("N#CCCC(=O)O", "3-cyanopropanoic acid", Right),
    // Y el nitrilo que **sí** manda conserva su carbono, que es suyo.
    ("N#CCC#N", "propanedinitrile", Right),
    ("N#CCCO", "3-hydroxypropanenitrile", Right),
    ("N#CCC(=O)N", "2-cyanoacetamide", Right),
    ("N#Cc1ccccc1", "benzonitrile", Right),
    ("CCOC(C)=O", "ethyl acetate", Right),
    ("CC(=O)OC", "methyl acetate", Right),
    ("CCOC(=O)CC", "ethyl propanoate", Right),
    // El anhídrido acético sale nombrado como si fuera su anión.
    ("CC(=O)OC(C)=O", "acetic anhydride", Right),
    // Los haluros de ácido no se nombran.
    ("CC(=O)Cl", "acetyl chloride", Right),
    // Amidas, aminas y nitrilos.
    ("CC(N)=O", "acetamide", Right),
    ("CCC(=O)N", "propanamide", Right),
    ("CC(=O)NC", "N-methylacetamide", Right),
    ("CCN", "ethanamine", Right),
    ("CC(C)N", "propan-2-amine", Right),
    ("CCNCC", "N-ethylethanamine", Right),
    ("CN(C)C", "N,N-dimethylmethanamine", Right),
    ("NCCN", "ethane-1,2-diamine", Right),
    ("CC#N", "acetonitrile", Right),
    // Éteres, sulfuros y sulfóxidos.
    ("CCOCC", "ethoxyethane", Right),
    // «Thiomethane» no es el nombre de nada: el sulfuro de dimetilo se nombra
    // por su sustituyente, y el propio motor avisa de que omite cuál es.
    // Un prefijo compuesto se encierra (P-16.5.1.1).
    ("CSC", "(methylsulfanyl)methane", Right),
    // El prefijo sale del ácido sulfínico: «metanosulfinilo» (P-65.3.2.3).
    ("CS(C)=O", "(methanesulfinyl)methane", Right),
    // Halogenados.
    ("CCCl", "chloroethane", Right),
    ("CCCBr", "1-bromopropane", Right),
    ("IC", "iodomethane", Right),
    ("Clc1ccccc1Cl", "1,2-dichlorobenzene", Right),
    ("FC(F)(F)c1ccccc1", "(trifluoromethyl)benzene", Right),
    // Anillos y heterociclos.
    ("C1CC1", "cyclopropane", Right),
    ("C1CCCCC1", "cyclohexane", Right),
    ("CC1CCCCC1", "methylcyclohexane", Right),
    ("OC1CCC(C)CC1", "4-methylcyclohexan-1-ol", Right),
    ("Cc1ccccc1", "toluene", Right),
    ("Cc1ccc(C)cc1", "1,4-xylene", Right),
    ("c1ccncc1", "pyridine", Right),
    // Con su hidrógeno indicado (P-22.2.1), como ya se escribía el indol.
    ("c1cc[nH]c1", "1H-pyrrole", Right),
    ("C1CCNCC1", "piperidine", Right),
    ("C1CCOC1", "oxolane", Right),
    ("c1ccc2[nH]ccc2c1", "1H-indole", Right),
    ("c1ccc2ccccc2c1", "naphthalene", Right),
    // Iones y radicales (P-71 a P-73).
    ("C[N-]C", "N-methylmethanaminide", Right),
    ("[CH3]", "methyl", Right),
    ("C[N+]#N", "methanediazonium", Right),
    // Un metal de transición con enlaces a carbono (IR-10.2.2): callaba hasta N.4.
    ("C[Zn]C", "dimethylzinc", Right),
    // Lo que el motor todavía no sabe decir, y calla: los de los grupos principales (P-69).
    ("C[Mg]Br", "bromido(methyl)magnesium", Silent),
];

/// El reparto exacto: cuántos nombra bien, cuántos mal y cuántos deja sin
/// nombrar, y **cuáles**.
#[test]
fn the_engine_does_exactly_what_is_written_here() {
    let service = service();
    let mut right = 0;
    let mut wrong: Vec<String> = Vec::new();
    let mut silent: Vec<String> = Vec::new();
    let mut style: Vec<String> = Vec::new();
    let mut surprises: Vec<String> = Vec::new();
    for (smiles, expected, verdict) in &CASES {
        let got = named(&service, smiles);
        match (verdict, got.as_deref()) {
            (Right, Some(name)) if name == *expected => right += 1,
            (Wrong(instead), Some(name)) if name == *instead => wrong.push((*smiles).to_owned()),
            (Style(instead), Some(name)) if name == *instead => style.push((*smiles).to_owned()),
            (Silent, None) => silent.push((*smiles).to_owned()),
            (_, got) => {
                surprises.push(format!("{smiles}: se esperaba {verdict:?} con «{expected}» y salió {got:?}"))
            }
        }
    }
    assert!(surprises.is_empty(), "el motor ya no hace lo que dice la batería:\n{}", surprises.join("\n"));
    assert_eq!(right, 74, "nombres correctos");
    assert_eq!(wrong.len(), 0, "nombres equivocados: {wrong:?}");
    assert_eq!(style.len(), 0, "diferencias de estilo: {style:?}");
    assert_eq!(silent.len(), 1, "sin nombre: {silent:?}");
    assert_eq!(right + wrong.len() + style.len() + silent.len(), CASES.len(), "todos los casos contados");
}

/// El mismo compuesto escrito de otra manera tiene que dar el mismo nombre. No
/// es una formalidad: el nombre sale de elegir cadena y numerarla, y eso
/// podría depender del orden en que vinieron los átomos.
#[test]
fn the_name_does_not_depend_on_how_the_molecule_was_written() {
    let service = service();
    let pairs = [
        ("CC(=O)C", "CC(C)=O"),
        ("OC(=O)C(C)O", "CC(O)C(=O)O"),
        ("Cc1ccccc1", "CC1=CC=CC=C1"),
        ("c1ccc2ccccc2c1", "C1=CC2=CC=CC=C2C=C1"),
        ("OCCCC(=O)O", "OC(=O)CCCO"),
        ("CCOC(C)=O", "CC(=O)OCC"),
    ];
    for (one, other) in pairs {
        assert_eq!(named(&service, one), named(&service, other), "{one} y {other}");
    }
}

/// Un nombre que no cuenta toda la molécula no se da por nombre: se dice qué falta, y lo que se haya
/// juntado queda como parcial. Antes salía en el sitio del nombre, con un aviso al lado.
#[test]
fn when_the_name_leaves_something_out_it_is_not_the_name() {
    let service = service();
    // Ácido acético con oxígeno 18 en el carbonilo: no se sabe escribir en el sufijo.
    let graph = formats::from_smiles(&service, "CC(=[18O])O").expect("SMILES");
    let report = naming::describe(&service, &graph, &Cancel::default()).expect("contestó");
    assert_eq!(report.status, naming::Status::Partial);
    assert_eq!(report.name, None);
    let partial = report.partial.expect("queda lo que se juntó");
    assert_eq!((partial.text.as_str(), &partial.omits[..]), ("acetic acid", &["los isótopos"][..]));
    assert_eq!(naming::name(&service, &graph, &Cancel::default()).expect("contestó"), None);
}

/// Lo que hay junto en la hoja sólo es una sal si sus cargas lo dicen, y un aducto si se declara.
#[test]
fn several_species_are_named_only_as_what_they_are_said_to_be() {
    let service = service();
    let report = |smiles: &str, how| {
        let graph = formats::from_smiles(&service, smiles).expect("se lee");
        naming::describe_as(&service, &graph, how, &Cancel::default()).expect("contestó")
    };
    let text = |report: naming::Report| report.name.map(|name| name.text);
    use naming::Together::{Adduct, AsDrawn};
    // Un solo calcio y un solo acetato no son la sal: no se inventa el otro.
    let short = report("[Ca+2].CC(=O)[O-]", AsDrawn);
    assert!(short.name.is_none() && short.why.expect("se dice").contains("no se compensan"));
    for smiles in ["CCO.c1ccncc1", "CCN.Cl", "CC.O"] {
        let loose = report(smiles, AsDrawn);
        assert!(loose.name.is_none(), "{smiles}");
        assert!(loose.why.expect("se dice").contains("no dice qué las une"), "{smiles}");
    }
    assert_eq!(text(report("c1ccncc1.CCO", Adduct)).as_deref(), Some("ethanol—pyridine (1/1)"));
    assert_eq!(
        text(report("O.O.O.OC(=O)C(=O)O.NCCN.OC(=O)C(=O)O.NCCN", Adduct)).as_deref(),
        Some("oxalic acid—ethane-1,2-diamine—water (2/2/3)")
    );
    assert_eq!(text(report("CCO.CCO", Adduct)), None);
    // El orden en que se dibujaron no cuenta.
    for smiles in ["[Na+].CC(=O)[O-].O.O.O", "O.CC(=O)[O-].O.[Na+].O"] {
        assert_eq!(text(report(smiles, AsDrawn)).as_deref(), Some("sodium acetate—water (1/3)"));
    }
}

/// Lo que frena a una molécula es el trabajo que da, no cuántos átomos tiene: una cadena de novecientos
/// se nombra, y en un hilo de los corrientes, sin que la pila se acabe.
#[test]
fn size_alone_does_not_stop_a_name() {
    let service = service();
    let ask = |smiles: &str| {
        let graph = formats::from_smiles(&service, smiles).expect("SMILES");
        naming::describe(&service, &graph, &Cancel::default()).expect("contestó")
    };
    let text = |smiles: &str| ask(smiles).name.map(|name| name.text);
    assert_eq!(text(&"C".repeat(121)).as_deref(), Some("henicosahectane"));
    assert_eq!(text(&"C".repeat(900)).as_deref(), Some("nonactane"));
    let polyester = format!("O{}C", "CCOC(=O)".repeat(150));
    let report = ask(&polyester);
    assert_eq!(report.status, naming::Status::Complete, "{:?}", report.why);
    // Y cuando el trabajo se acaba se dice eso, y no que la estructura no se sepa nombrar.
    let mut tree = "C".to_owned();
    for _ in 0..7 {
        tree = format!("N(CC{tree})CC{tree}");
    }
    let report = ask(&format!("C{tree}"));
    assert_eq!((report.status, report.name), (naming::Status::ResourceLimit, None));
}

/// Quien cancela no espera a que se acabe de nombrar.
#[test]
fn a_cancelled_name_is_not_an_answer() {
    let service = service();
    let graph = formats::from_smiles(&service, &format!("O{}C", "CCOC(=O)".repeat(150))).expect("SMILES");
    let cancel = Cancel::default();
    std::thread::scope(|scope| {
        let job = scope.spawn(|| naming::describe(&service, &graph, &cancel));
        std::thread::sleep(std::time::Duration::from_millis(5));
        cancel.cancel();
        let start = std::time::Instant::now();
        let answer = job.join().expect("sin pánicos");
        assert!(matches!(answer, Err(chemuson_chemistry::client::Fault::Cancelled)), "{answer:?}");
        assert!(start.elapsed() < std::time::Duration::from_secs(2), "{:?}", start.elapsed());
    });
}

/// Pares que sólo se diferencian en un sustituyente, y en los que eso decide si hay que decir el número
/// del otro (P-14.3.3, P-14.3.4).
#[test]
fn one_substituent_decides_whether_a_locant_is_said() {
    let service = service();
    for pair in [
        [("CCO", "ethanol"), ("OCCCl", "2-chloroethan-1-ol")],
        [("CCN", "ethanamine"), ("NCCCl", "2-chloroethan-1-amine")],
        [("CC(O)=O", "acetic acid"), ("OC(=O)CCl", "chloroacetic acid")],
        [("CCC(O)=O", "propanoic acid"), ("CC(Cl)C(O)=O", "2-chloropropanoic acid")],
        [("CNC(C)=O", "N-methylacetamide"), ("CNC(=O)CCl", "2-chloro-N-methylacetamide")],
        [("CC=O", "acetaldehyde"), ("ClCC=O", "chloroacetaldehyde")],
        [("C=CCl", "chloroethene"), ("C=C(Cl)Cl", "1,1-dichloroethene")],
        [("CCCl", "chloroethane"), ("CC(Cl)Cl", "1,1-dichloroethane")],
        [("OC1CCCCC1", "cyclohexanol"), ("CC1(O)CCCCC1", "1-methylcyclohexan-1-ol")],
        [("O=C1CCCCC1", "cyclohexanone"), ("CC1CCCCC1=O", "2-methylcyclohexan-1-one")],
        [("Clc1ccccc1", "chlorobenzene"), ("Clc1ccccc1Cl", "1,2-dichlorobenzene")],
        [("CC1CC1", "methylcyclopropane"), ("CC1CC1C", "1,2-dimethylcyclopropane")],
        [("CNN", "methylhydrazine"), ("CNNC", "1,2-dimethylhydrazine")],
        [("OCO", "methanediol"), ("OCCO", "ethane-1,2-diol")],
        // Todo ocupado por lo mismo: sobran los números.
        [("FC(F)=CF", "trifluoroethene"), ("FC(F)=C(F)F", "tetrafluoroethene")],
        [
            ("Clc1cc(Cl)c(Cl)c(Cl)c1Cl", "1,2,3,4,5-pentachlorobenzene"),
            ("Clc1c(Cl)c(Cl)c(Cl)c(Cl)c1Cl", "hexachlorobenzene"),
        ],
    ] {
        for (smiles, name) in pair {
            let graph = formats::from_smiles(&service, smiles).expect("SMILES");
            let found = naming::name(&service, &graph, &Cancel::default()).expect("contestó");
            assert_eq!(found.map(|name| name.text).as_deref(), Some(name), "{smiles}");
        }
    }
}

/// Al cambiar el progenitor cambian los números, y cada descriptor se va con su átomo.
#[test]
fn the_configuration_follows_its_atom_to_the_new_locant() {
    let service = service();
    for (smiles, name) in [
        ("CC[C@H](O)CCC", "(3S)-hexan-3-ol"),
        ("CC[C@H](O)CCC(=O)O", "(4S)-4-hydroxyhexanoic acid"),
        ("OC[C@@H](N)CC", "(2S)-2-aminobutan-1-ol"),
        ("OC(=O)[C@@H](N)CC", "(2S)-2-aminobutanoic acid"),
        ("C/C=C/CCl", "(2E)-1-chlorobut-2-ene"),
        ("C/C=C/CC(=O)O", "(3E)-pent-3-enoic acid"),
        // El mismo centro, ahora dentro de un sustituyente: el descriptor se cita con él.
        ("C[C@H](O)c1ccccc1", "(1S)-1-phenylethan-1-ol"),
        ("C[C@H](O)c1ccccc1C(=O)O", "2-[(1S)-1-hydroxyethyl]benzoic acid"),
    ] {
        let graph = formats::from_smiles(&service, smiles).expect("SMILES");
        let found = naming::name(&service, &graph, &Cancel::default()).expect("contestó");
        assert_eq!(found.map(|name| name.text).as_deref(), Some(name), "{smiles}");
    }
}

/// Lo que antes no acababa, o pedía 23 GB: un ciclofano de treinta y cinco anillos y una escalera de
/// veinticuatro. Y un SMILES de mil átomos, que no cabe en un MOL V2000, se lee entero y vuelve.
#[test]
fn a_thousand_atoms_are_read_and_nothing_is_searched_without_end() {
    let service = service();
    let none = Cancel::default();
    let status = |smiles: &str| {
        let graph = formats::from_smiles(&service, smiles).expect("se lee");
        naming::describe(&service, &graph, &none).expect("el motor contestó").status
    };
    let cyclophane = format!("C1{}c2ccc1cc2", "c2ccc(cc2)C".repeat(34));
    assert_eq!(status(&cyclophane), naming::Status::ResourceLimit, "se dice que no, sin buscar sin fin");
    // Veinticuatro ciclohexanos en fila.
    let ladder = "C1CCC2CC3CC4CC5CC6CC7CC8CC9CC%10CC%11CC%12CC%13CC%14CC%15CC%16CC%17CC%18CC%19CC%20CC%21CC%22CC%23CC%24CCCCC%24CC%23CC%22CC%21CC%20CC%19CC%18CC%17CC%16CC%15CC%14CC%13CC%12CC%11CC%10CC9CC8CC7CC6CC5CC4CC3CC2C1";
    assert_eq!(status(ladder), naming::Status::Unsupported);

    let ends = "N[C@@H](C)C(=O)[O-]";
    let long = format!("{}C/C=C/[13CH2]{ends}", "C".repeat(1_000));
    let graph = formats::from_smiles(&service, &long).expect("se lee");
    assert_eq!(graph.atoms().len(), 1_010);
    let written = formats::to_smiles(&service, &graph).expect("se escribe");
    for part in ["[13CH2]", "[O-]", "@", "/"] {
        assert!(written.contains(part), "se perdió «{part}»: {}", &written[written.len() - 60..]);
    }
    let block = formats::to_mol(&service, &graph).expect("se exporta");
    let back = formats::from_mol(&service, &block).expect("y se vuelve a leer");
    assert_eq!(formats::to_smiles(&service, &back).expect("se escribe"), written);
}
