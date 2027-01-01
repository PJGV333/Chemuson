//! La suite de validación CIP de Hanson, Mayfield, Vainio, Yerin, Musacchio y Redkin
//! (J. Chem. Inf. Model. 2018, 58). No lleva licencia, así que no se copia en el
//! repositorio; aquí sólo está el inventario de lo que el motor calla en ella.
//!
//! | Qué | Cómo se pide | Sin el archivo |
//! | --- | --- | --- |
//! | Controles del comparador | siempre | — |
//! | Suite, si está a mano | `CHEMUSON_CIP_SUITE=ruta cargo test` | dice que **no se validó** |
//! | Suite, pedida | además `CHEMUSON_CIP_OBLIGATORIA=1` | falla |
//! | Validación de una campaña | `cargo test --test corpus_cip -- --ignored` | falla, y exige la versión conocida |
//!
//! `CHEMUSON_CIP_PARTE` es `impares`, `pares` o nada.
mod common;

use common::suite::{check, print_of, Inventory, Report};

fn inventory() -> Inventory {
    Inventory::read(include_str!("corpus/cip-suite-2018.tsv"))
}

/// Lee la suite y la juzga. `Err` si no se puede ni empezar.
fn judge(path: &str, part: &str, exact: bool) -> Result<Report, String> {
    let wanted: fn(&str) -> bool = match part {
        "" => |_| true,
        "impares" => |name| name.ends_with(['1', '3', '5', '7', '9']),
        "pares" => |name| name.ends_with(['0', '2', '4', '6', '8']),
        other => return Err(format!("CHEMUSON_CIP_PARTE: no conozco «{other}»")),
    };
    let bytes = std::fs::read(path).map_err(|error| format!("no se pudo leer «{path}»: {error}"))?;
    let text = std::str::from_utf8(&bytes).map_err(|error| format!("«{path}» no es texto: {error}"))?;
    let inventory = inventory();
    let mut report = check(text, &inventory.clone().only(wanted), wanted);
    if exact && Some(print_of(&bytes)) != inventory.print {
        report.failures.push(format!("no es la versión conocida: huella {:016x}", print_of(&bytes)));
    }
    Ok(report)
}

fn demand(report: Result<Report, String>) {
    let report = report.unwrap_or_else(|error| panic!("{error}"));
    println!("{} casos, {} iguales, {} calladas conocidas", report.cases, report.right, report.known);
    assert!(report.failures.is_empty(), "{} fallos:\n{}", report.failures.len(), report.failures.join("\n"));
}

#[test]
fn the_validation_suite() {
    let part = std::env::var("CHEMUSON_CIP_PARTE").unwrap_or_default();
    match std::env::var("CHEMUSON_CIP_SUITE") {
        Ok(path) => demand(judge(&path, &part, false)),
        Err(_) if std::env::var_os("CHEMUSON_CIP_OBLIGATORIA").is_some() => {
            panic!("se pidió la suite y falta CHEMUSON_CIP_SUITE")
        }
        Err(_) => println!("SIN VALIDAR: no hay CHEMUSON_CIP_SUITE. Esto no es un resultado."),
    }
}

/// La de una campaña: entera, con el archivo conocido, o no vale.
#[test]
#[ignore = "pide CHEMUSON_CIP_SUITE, que no se distribuye"]
fn the_whole_known_suite() {
    let path = std::env::var("CHEMUSON_CIP_SUITE").expect("falta CHEMUSON_CIP_SUITE");
    demand(judge(&path, "", true));
}

// ── Controles del comparador, con un corpus propio ─────────────────────

const OWN: &str = "C[C@H](N)C(=O)O\tVS001\t2S\nC/C=C/C\tVS002\t2E 3E\nCCO\tVS003\t\n\
                   CC(=O)[C@@H](Cl)Br\tVS004\t4S\n";

fn own() -> Inventory {
    Inventory { cases: (1..=4).map(|n| format!("VS{n:03}")).collect(), ..Inventory::default() }
}

fn failures(text: &str, inventory: &Inventory) -> Vec<String> {
    check(text, inventory, |_| true).failures
}

/// Un solo fallo, y que diga esto.
#[track_caller]
fn fails(text: &str, inventory: &Inventory, says: &str) {
    let found = failures(text, inventory);
    assert!(!found.is_empty() && found.iter().any(|one| one.contains(says)), "«{says}» en {found:?}");
}

#[test]
fn a_good_corpus_passes_and_a_spoiled_one_does_not() {
    let report = check(OWN, &own(), |_| true);
    assert_eq!((report.cases, report.right, report.failures), (4, 4, vec![]));
    fails("", &own(), "no hay ningún caso");
    fails("esto no es una línea\n", &own(), "no se entiende");
    fails(&OWN.replace("CCO\t", "C((O\t"), &own(), "no se puede leer");
    fails(&OWN.replace("2S", "2R"), &own(), "S y es R");
    fails(&OWN.replace("2S", "2X"), &own(), "no se entienden");
    fails(&OWN.replace("2S", ""), &own(), "S de más");
    fails(&OWN.replace("CCO\tVS003\t", "CCO\tVS003\t2R"), &own(), "era R y calla");
    fails(&OWN.replace("CCO\tVS003\t\n", ""), &own(), "VS003: falta");
    fails(&format!("{OWN}CCO\tVS009\t\n"), &own(), "no está en el inventario");
    fails(&format!("{OWN}CCO\tVS003\t\n"), &own(), "repetido");
}

/// Dos cambios que se compensan dejan el total igual, y tienen que verse los dos.
#[test]
fn an_unchanged_total_hides_nothing() {
    let quiet = |atom: usize, letter: &str| {
        let mut inventory = own();
        inventory.silent.insert(("VS003".into(), atom), (letter.into(), "de prueba".into()));
        inventory
    };
    let text = OWN.replace("CCO\tVS003\t", "CCO\tVS003\t2R");
    let good = check(&text, &quiet(2, "R"), |_| true);
    assert_eq!((good.known, good.failures), (1, vec![]));
    // El mismo número de calladas, en otro átomo o con otra letra.
    let moved = failures(&text, &quiet(1, "R"));
    assert_eq!(moved.len(), 2, "la nueva y la que ya no está: {moved:?}");
    assert_eq!(failures(&text, &quiet(2, "S")).len(), 2);
}

#[test]
fn a_missing_file_is_a_failure_and_not_a_pass() {
    assert!(judge("/no/existe/compounds.smi", "", false).is_err());
    assert!(judge(env!("CARGO_MANIFEST_DIR"), "", false).is_err(), "una carpeta");
    let own = concat!(env!("CARGO_MANIFEST_DIR"), "/Cargo.toml");
    assert!(judge(own, "", false).is_ok_and(|report| !report.failures.is_empty()), "otro archivo");
    assert!(judge(own, "tercios", false).is_err());
}
