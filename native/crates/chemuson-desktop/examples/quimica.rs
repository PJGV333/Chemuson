//! Matriz química de la fase C1: aromaticidad, valencia e hidrógenos.
//!
//! Lee cada estructura por el mismo camino que la aplicación —el servicio de
//! RDKit— y compara lo que las reglas del grafo deducen con la fórmula que se
//! espera de esa sustancia. La fórmula esperada está escrita a mano, tomada de
//! la sustancia y no de ninguna de las dos rutas de cálculo, para que la
//! comprobación no se limite a dos piezas del mismo algoritmo.
//!
//! Uso: `quimica [salida.json]`

use std::collections::BTreeMap;

use chemuson_document::MolGraph;
use serde_json::{json, Map, Value};

/// Nombre, cómo se lee, y la fórmula que debe salir.
struct Case {
    name: &'static str,
    input: &'static str,
    formula: &'static str,
    /// Carga total esperada.
    charge: i32,
}

const fn case(name: &'static str, input: &'static str, formula: &'static str, charge: i32) -> Case {
    Case { name, input, formula, charge }
}

/// Las estructuras de la matriz, con su fórmula de referencia.
fn cases() -> Vec<Case> {
    vec![
        // Aromáticos simples y el anillo saturado con el que se confunden.
        case("benceno", "c1ccccc1", "C6H6", 0),
        case("benceno de Kekulé", "C1=CC=CC=C1", "C6H6", 0),
        case("ciclohexano", "C1CCCCC1", "C6H12", 0),
        case("ciclohexeno", "C1=CCCCC1", "C6H10", 0),
        case("tolueno", "Cc1ccccc1", "C7H8", 0),
        // Fusionados: los carbonos de unión tienen tres vecinos aromáticos.
        case("naftaleno", "c1ccc2ccccc2c1", "C10H8", 0),
        case("naftaleno de Kekulé", "C1=CC2=CC=CC=C2C=C1", "C10H8", 0),
        case("antraceno", "c1ccc2cc3ccccc3cc2c1", "C14H10", 0),
        case("fenantreno", "c1ccc2c(c1)ccc1ccccc12", "C14H10", 0),
        case("pireno", "c1cc2ccc3cccc4ccc(c1)c2c34", "C16H10", 0),
        case("azuleno", "c1ccc2cccc-2cc1", "C10H8", 0),
        case("bifenilo", "c1ccc(-c2ccccc2)cc1", "C12H10", 0),
        case("indano", "C1Cc2ccccc2C1", "C9H10", 0),
        case("tetralina", "C1CCc2ccccc2C1", "C10H12", 0),
        case("fluoreno", "C1c2ccccc2-c2ccccc21", "C13H10", 0),
        case("acenafteno", "C1Cc2cccc3cccc1c23", "C12H10", 0),
        // Heteroaromáticos: el nitrógeno pirrólico frente al piridínico.
        case("piridina", "c1ccncc1", "C5H5N", 0),
        case("pirrol", "c1cc[nH]c1", "C4H5N", 0),
        case("furano", "c1ccoc1", "C4H4O", 0),
        case("tiofeno", "c1ccsc1", "C4H4S", 0),
        case("indol", "c1ccc2[nH]ccc2c1", "C8H7N", 0),
        case("imidazol", "c1c[nH]cn1", "C3H4N2", 0),
        case("pirazol", "c1cc[nH]n1", "C3H4N2", 0),
        case("oxazol", "c1cocn1", "C3H3NO", 0),
        case("tiazol", "c1cscn1", "C3H3NS", 0),
        case("purina", "c1ncc2[nH]cnc2n1", "C5H4N4", 0),
        case("quinolina", "c1ccc2ncccc2c1", "C9H7N", 0),
        case("carbazol", "c1ccc2c(c1)[nH]c1ccccc12", "C12H9N", 0),
        case("1,3,5-triazina", "c1ncncn1", "C3H3N3", 0),
        case("melamina", "Nc1nc(N)nc(N)n1", "C3H6N6", 0),
        case("pirimidina", "c1cncnc1", "C4H4N2", 0),
        case("pirazina", "c1cnccn1", "C4H4N2", 0),
        case("piridazina", "c1ccnnc1", "C4H4N2", 0),
        // Aromáticos cargados.
        case("piridinio", "c1cc[nH+]cc1", "C5H6N", 1),
        case("fenolato", "[O-]c1ccccc1", "C6H5O", -1),
        case("anilinio", "[NH3+]c1ccccc1", "C6H8N", 1),
        case("benzoato", "[O-]C(=O)c1ccccc1", "C7H5O2", -1),
        case("ciclopentadienuro", "[cH-]1cccc1", "C5H5", -1),
        case("tropilio", "c1ccc[cH+]cc1", "C7H7", 1),
        // Sustituidos y funcionales.
        case("fenol", "Oc1ccccc1", "C6H6O", 0),
        case("anilina", "Nc1ccccc1", "C6H7N", 0),
        case("ácido benzoico", "OC(=O)c1ccccc1", "C7H6O2", 0),
        case("nitrobenceno", "[O-][N+](=O)c1ccccc1", "C6H5NO2", 0),
        case("nitrometano", "C[N+](=O)[O-]", "CH3NO2", 0),
        case("nitrato", "[O-][N+](=O)[O-]", "NO3", -1),
        case("sulfóxido de dimetilo", "CS(C)=O", "C2H6OS", 0),
        case("sulfona de dimetilo", "CS(C)(=O)=O", "C2H6O2S", 0),
        case("trifenilfosfina", "c1ccc(cc1)P(c1ccccc1)c1ccccc1", "C18H15P", 0),
        case("óxido de trifenilfosfina", "O=P(c1ccccc1)(c1ccccc1)c1ccccc1", "C18H15OP", 0),
        case("urea", "NC(N)=O", "CH4N2O", 0),
        case("tiourea", "NC(N)=S", "CH4N2S", 0),
        case("difeniltiourea", "S=C(Nc1ccccc1)Nc1ccccc1", "C13H12N2S", 0),
        case("acetamida", "CC(N)=O", "C2H5NO", 0),
        case("acetonitrilo", "CC#N", "C2H3N", 0),
        case("isocianato de metilo", "CN=C=O", "C2H3NO", 0),
        // Radicales e isótopos.
        case("radical metilo", "[CH3]", "CH3", 0),
        case("radical fenilo", "[c]1ccccc1", "C6H5", 0),
        case("óxido nítrico", "[N]=O", "NO", 0),
        case("metano deuterado", "[2H]C([2H])([2H])[2H]", "CD4", 0),
        case("agua tritiada", "[3H]O[3H]", "T2O", 0),
        case("benceno-13C", "[13cH]1ccccc1", "C6H6", 0),
        case("radical fenilo-13C", "[13c]1ccccc1", "C6H5", 0),
        // Pequeñas, para que la aritmética no se pierda en lo grande.
        case("agua", "O", "H2O", 0),
        case("amoníaco", "N", "H3N", 0),
        case("amonio", "[NH4+]", "H4N", 1),
        case("cloruro de hidrógeno", "Cl", "ClH", 0),
        case("cloruro de hidrógeno explícito", "[H]Cl", "ClH", 0),
        case("cloro atómico", "[Cl]", "Cl", 0),
        case("bromuro", "[Br-]", "Br", -1),
        case("yoduro", "[I-]", "I", -1),
        case("fluoruro", "[F-]", "F", -1),
        case("yodo molecular", "II", "I2", 0),
        case("cloroformo", "ClC(Cl)Cl", "CHCl3", 0),
        case("bromuro de hidrógeno", "Br", "BrH", 0),
        case("xenón", "[Xe]", "Xe", 0),
        case("difluoruro de xenón", "F[Xe]F", "F2Xe", 0),
        case("cloruro", "[Cl-]", "Cl", -1),
        case("cloro molecular", "ClCl", "Cl2", 0),
        case("ácido láctico", "CC(O)C(=O)O", "C3H6O3", 0),
    ]
}

/// La fórmula que sale de las reglas del grafo: los átomos dibujados más los
/// hidrógenos que el grafo deduce.
fn formula_of(graph: &MolGraph) -> String {
    let mut counts: BTreeMap<String, i64> = BTreeMap::new();
    for atom in graph.atoms() {
        let element = if atom.element.is_empty() { "?".to_owned() } else { atom.element.clone() };
        // El deuterio y el tritio se escriben aparte, como hace un químico.
        let symbol = match (element.as_str(), atom.isotope) {
            ("H", Some(2)) => "D".to_owned(),
            ("H", Some(3)) => "T".to_owned(),
            _ => element,
        };
        *counts.entry(symbol).or_default() += 1;
        let hydrogens = graph.implicit_hydrogens(atom.id) + graph.assigned_hydrogens(atom.id);
        if hydrogens > 0 {
            *counts.entry("H".to_owned()).or_default() += i64::from(hydrogens);
        }
    }
    hill(&counts)
}

/// Orden de Hill: C, luego H, luego el resto por orden alfabético.
fn hill(counts: &BTreeMap<String, i64>) -> String {
    let mut out = String::new();
    let mut write = |symbol: &str, count: i64| {
        if count <= 0 {
            return;
        }
        out.push_str(symbol);
        if count > 1 {
            out.push_str(&count.to_string());
        }
    };
    // Orden de Hill: con carbono, primero C y luego H; sin carbono, todo por
    // orden alfabético. El deuterio y el tritio se ordenan donde iría su
    // hidrógeno, que es como se escriben: D2O, T2O.
    let carbon = counts.get("C").copied().unwrap_or(0);
    let key = |symbol: &str| match symbol {
        "D" => "H1".to_owned(),
        "T" => "H2".to_owned(),
        other => other.to_owned(),
    };
    let mut rest: Vec<(&String, &i64)> = counts.iter().filter(|(s, _)| s.as_str() != "C").collect();
    rest.sort_by_key(|(symbol, _)| key(symbol));
    if carbon > 0 {
        write("C", carbon);
        for symbol in ["H", "D", "T"] {
            write(symbol, counts.get(symbol).copied().unwrap_or(0));
        }
        rest.retain(|(symbol, _)| !matches!(symbol.as_str(), "H" | "D" | "T"));
    }
    for (symbol, count) in rest {
        write(symbol, *count);
    }
    out
}

/// La misma estructura escrita en forma puramente aromática: los enlaces
/// marcados pierden su orden de Kekulé y queda sólo la aromaticidad, que es
/// como llegan algunos CML y algunos archivos antiguos. La fórmula tiene que
/// salir igual.
fn without_kekule(graph: &MolGraph) -> MolGraph {
    let mut document = chemuson_document::Document::new();
    let mut map = BTreeMap::new();
    for atom in graph.atoms() {
        let mut copy = atom.clone();
        let old = copy.id;
        copy.id = chemuson_document::AtomId::default();
        let id = document.add_atom(copy);
        map.insert(old, id);
    }
    for bond in graph.bonds() {
        let (Some(a1), Some(a2)) = (map.get(&bond.a1_id), map.get(&bond.a2_id)) else {
            continue;
        };
        let mut copy = bond.clone();
        copy.id = chemuson_document::BondId::default();
        copy.a1_id = *a1;
        copy.a2_id = *a2;
        if copy.is_aromatic {
            copy.order = 1;
        }
        let _ = document.add_bond(copy);
    }
    document.graph().clone()
}

fn main() {
    // El mismo ejecutable atiende la química en un proceso aparte.
    if std::env::args_os().nth(1).is_some_and(|a| a == chemuson_chemistry::worker::ARGUMENT) {
        return chemuson_chemistry::worker::serve();
    }
    let output = std::env::args().nth(1);
    let service = chemuson_chemistry::Service::of_this_program().expect("servicio químico");
    let mut rows = Vec::new();
    let mut wrong = 0;
    for case in cases() {
        let mut row = Map::new();
        row.insert("caso".into(), json!(case.name));
        row.insert("entrada".into(), json!(case.input));
        row.insert("fórmula esperada".into(), json!(case.formula));
        match chemuson_desktop::chemistry::read(&service, case.input.as_bytes()) {
            Err(why) => {
                row.insert("error".into(), json!(why));
                wrong += 1;
            }
            Ok(import) => {
                let graph = import.graphs.into_iter().next();
                match graph {
                    None => {
                        row.insert("error".into(), json!("no se leyó ninguna estructura"));
                        wrong += 1;
                    }
                    Some(graph) => {
                        let got = formula_of(&graph);
                        let charge: i32 = graph.atoms().map(|a| a.charge).sum();
                        let issues = graph.valence_issues();
                        row.insert("fórmula del grafo".into(), json!(got));
                        row.insert("carga".into(), json!(charge));
                        row.insert("avisos de valencia".into(), json!(issues.len()));
                        if !issues.is_empty() {
                            row.insert(
                                "avisos".into(),
                                json!(issues
                                    .iter()
                                    .map(|i| format!("{} {:?} {:.1}", i.element, i.problem, i.observed))
                                    .collect::<Vec<_>>()),
                            );
                        }
                        // La misma estructura sin órdenes de Kekulé.
                        let bare = without_kekule(&graph);
                        let bare_formula = formula_of(&bare);
                        let bare_issues = bare.valence_issues().len();
                        row.insert("fórmula sin Kekulé".into(), json!(bare_formula));
                        row.insert("avisos sin Kekulé".into(), json!(bare_issues));
                        let good = got == case.formula
                            && charge == case.charge
                            && issues.is_empty()
                            && bare_formula == case.formula
                            && bare_issues == 0;
                        row.insert("bien".into(), json!(good));
                        if !good {
                            wrong += 1;
                        }
                    }
                }
            }
        }
        rows.push(Value::Object(row));
    }
    let total = rows.len();
    let all = json!({
        "casos": rows,
        "total": total,
        "mal": wrong,
    });
    let text = serde_json::to_string_pretty(&all).unwrap_or_default();
    match output {
        Some(path) => {
            std::fs::write(&path, &text).expect("escribir");
            eprintln!("matriz química en {path}: {} de {total} mal", wrong);
        }
        None => println!("{text}"),
    }
}
