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
//! El estilo de los localizadores. El motor dice «ethan-1-ol» y
//! «1-chloroethane» donde la norma los omite por innecesarios
//! —«ethanol», «chloroethane»—; eso es una diferencia de estilo que no cambia
//! de qué molécula se habla, y aquí no se cuenta como error. Queda anotado en
//! `docs/cpe/AUDIT_QUEUE.md` para quien quiera afinarlo.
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
    Style(&'static str),
    /// No da ninguno.
    Silent,
}

use Verdict::{Right, Silent, Style, Wrong};

/// (SMILES, el nombre que le corresponde, lo que hace el motor hoy)
const CASES: [(&str, &str, Verdict); 73] = [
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
    ("CCO", "ethan-1-ol", Right),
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
    ("O=C1CCCCC1", "cyclohexan-1-one", Right),
    // La acetofenona: el motor no la nombra.
    ("c1ccc(cc1)C(=O)C", "1-phenylethan-1-one", Right),
    // Ácidos y derivados.
    ("CCC(=O)O", "propanoic acid", Right),
    ("CCC(C)C(=O)O", "2-methylbutanoic acid", Right),
    ("OCCCC(=O)O", "4-hydroxybutanoic acid", Right),
    ("OC(=O)CC(=O)O", "propanedioic acid", Right),
    ("C(=O)(O)C(=O)O", "ethanedioic acid", Right),
    ("OC(=O)C(C)O", "2-hydroxypropanoic acid", Right),
    ("OC(=O)c1ccccc1", "benzoic acid", Right),
    ("O=C(O)c1ccccc1C(=O)O", "benzene-1,2-dicarboxylic acid", Right),
    // El carbono del ciano no es de la cadena: el progenitor es propanoico.
    ("N#CCCC(=O)O", "3-cyanopropanoic acid", Right),
    // Y el nitrilo que **sí** manda conserva su carbono, que es suyo.
    ("N#CCC#N", "propanedinitrile", Right),
    ("N#CCCO", "3-hydroxypropanenitrile", Right),
    ("N#CCC(=O)N", "2-cyanoethanamide", Right),
    ("N#Cc1ccccc1", "benzonitrile", Right),
    ("CCOC(C)=O", "ethyl ethanoate", Right),
    ("CC(=O)OC", "methyl ethanoate", Right),
    ("CCOC(=O)CC", "ethyl propanoate", Right),
    // El anhídrido acético sale nombrado como si fuera su anión.
    ("CC(=O)OC(C)=O", "ethanoic anhydride", Right),
    // Los haluros de ácido no se nombran.
    ("CC(=O)Cl", "ethanoyl chloride", Right),
    // Amidas, aminas y nitrilos.
    ("CC(N)=O", "ethanamide", Right),
    ("CCC(=O)N", "propanamide", Right),
    ("CC(=O)NC", "N-methylethanamide", Right),
    ("CCN", "ethan-1-amine", Right),
    ("CC(C)N", "propan-2-amine", Right),
    ("CCNCC", "N-ethylethan-1-amine", Right),
    ("CN(C)C", "N,N-dimethylmethanamine", Right),
    ("NCCN", "ethane-1,2-diamine", Right),
    ("CC#N", "ethanenitrile", Right),
    // Éteres, sulfuros y sulfóxidos.
    ("CCOCC", "ethoxyethane", Style("1-ethoxyethane")),
    // «Thiomethane» no es el nombre de nada: el sulfuro de dimetilo se nombra
    // por su sustituyente, y el propio motor avisa de que omite cuál es.
    // Un prefijo compuesto se encierra (P-16.5.1.1).
    ("CSC", "(methylsulfanyl)methane", Right),
    // El prefijo sale del ácido sulfínico: «metanosulfinilo» (P-65.3.2.3).
    ("CS(C)=O", "(methanesulfinyl)methane", Right),
    // Halogenados.
    ("CCCl", "chloroethane", Style("1-chloroethane")),
    ("CCCBr", "1-bromopropane", Right),
    ("IC", "iodomethane", Right),
    ("Clc1ccccc1Cl", "1,2-dichlorobenzene", Right),
    ("FC(F)(F)c1ccccc1", "(trifluoromethyl)benzene", Right),
    // Anillos y heterociclos.
    ("C1CC1", "cyclopropane", Right),
    ("C1CCCCC1", "cyclohexane", Right),
    ("CC1CCCCC1", "methylcyclohexane", Right),
    ("OC1CCC(C)CC1", "4-methylcyclohexan-1-ol", Right),
    ("Cc1ccccc1", "methylbenzene", Right),
    ("Cc1ccc(C)cc1", "1,4-dimethylbenzene", Right),
    ("c1ccncc1", "pyridine", Right),
    // Con su hidrógeno indicado (P-22.2.1), como ya se escribía el indol.
    ("c1cc[nH]c1", "1H-pyrrole", Right),
    ("C1CCNCC1", "piperidine", Right),
    ("C1CCOC1", "oxolane", Right),
    ("c1ccc2[nH]ccc2c1", "1H-indole", Right),
    ("c1ccc2ccccc2c1", "naphthalene", Right),
    // Lo que el motor todavía no sabe decir, y calla.
    ("C[N-]C", "N-methylmethanaminide", Silent),
    ("[CH3]", "methyl", Silent),
    ("C[N+]#N", "methanediazonium", Silent),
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
    assert_eq!(right, 68, "nombres correctos");
    assert_eq!(wrong.len(), 0, "nombres equivocados: {wrong:?}");
    assert_eq!(style.len(), 2, "diferencias de estilo: {style:?}");
    assert_eq!(silent.len(), 3, "sin nombre: {silent:?}");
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
    // Metilamina con nitrógeno 15: no se sabe escribir el isótopo en el sufijo.
    let graph = formats::from_smiles(&service, "C[15NH2]").expect("SMILES");
    let report = naming::describe(&service, &graph, &Cancel::default()).expect("contestó");
    assert_eq!(report.status, naming::Status::Partial);
    assert_eq!(report.name, None);
    let partial = report.partial.expect("queda lo que se juntó");
    assert_eq!((partial.text.as_str(), &partial.omits[..]), ("methanamine", &["los isótopos"][..]));
    assert_eq!(naming::name(&service, &graph, &Cancel::default()).expect("contestó"), None);
}
