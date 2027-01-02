//! La línea de órdenes, ejecutada de verdad: se mira lo que escribe, lo que
//! deja escrito y con qué código termina.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use serde_json::Value;

fn run(args: &[&str]) -> (Value, String, i32) {
    let out: Output =
        Command::new(env!("CARGO_BIN_EXE_chemuson-cli")).args(args).output().expect("ejecutar chemuson-cli");
    let stdout = String::from_utf8_lossy(&out.stdout).into_owned();
    let value: Value = serde_json::from_str(stdout.trim())
        .unwrap_or_else(|error| panic!("la salida no era JSON ({error}): {stdout}"));
    (value, String::from_utf8_lossy(&out.stderr).into_owned(), out.status.code().unwrap_or(-1))
}

/// Una carpeta propia por prueba, que se borra al terminar.
struct Folder(PathBuf);

impl Folder {
    fn new(name: &str) -> Folder {
        let path = std::env::temp_dir().join(format!("chemuson-cli-{}-{name}", std::process::id()));
        std::fs::create_dir_all(&path).expect("carpeta");
        Folder(path)
    }

    fn at(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
}

impl Drop for Folder {
    fn drop(&mut self) {
        _ = std::fs::remove_dir_all(&self.0);
    }
}

fn text(path: &Path) -> String {
    path.to_str().expect("ruta").to_owned()
}

/// La percepción: lo que el núcleo ve, por la línea de órdenes.
#[test]
fn perceive_tells_the_rings_the_groups_and_the_symmetry() {
    let (value, _, code) = run(&["perceive", "--smiles", "c1ccccc1O"]);
    assert_eq!(code, 0, "el fenol se percibe");
    let result = &value["result"];
    assert_eq!(result["atoms"], 7);
    assert_eq!(result["policy"], "covalente");
    assert_eq!(result["rings"].as_array().expect("anillos").len(), 1);
    assert_eq!(result["rings"][0]["size"], 6);
    assert_eq!(result["rings"][0]["aromatic"], true);
    assert_eq!(result["rings"][0]["pi_electrons"], 6);
    assert_eq!(result["symmetry_classes"], 5, "ipso, orto, meta, para y el oxígeno");
    assert_eq!(result["ring_set_is_ambiguous"], false);
    let groups: Vec<&str> = result["functional_groups"]
        .as_array()
        .expect("grupos")
        .iter()
        .map(|g| g["kind"].as_str().unwrap())
        .collect();
    assert_eq!(groups, ["phenol"]);
    assert_eq!(result["unsaturation"]["from_formula"], 4);
    assert_eq!(result["unsaturation"]["agree"], true);
    assert_eq!(result["descriptors"]["heavy_atoms"], 7);

    // Un sistema fusionado: dos anillos, un sistema, y se dice por qué se
    // llama aromático, porque no es Hückel.
    let (value, _, code) = run(&["perceive", "--smiles", "c1ccc2ccccc2c1"]);
    assert_eq!(code, 0);
    let result = &value["result"];
    assert_eq!(result["ring_systems"].as_array().expect("sistemas").len(), 1);
    assert_eq!(result["ring_systems"][0]["kind"], "fusionado");
    assert_eq!(result["symmetry_classes"], 3, "alfa, beta y los de la fusión");
    assert_eq!(result["rings"][0]["why"], "anillo fusionado con 4n+2 electrones π");

    // Y una política que no existe se rechaza con el código de uso.
    let (value, _, code) = run(&["perceive", "--smiles", "CCO", "--policy", "inventada"]);
    assert_eq!(code, 1);
    assert_eq!(value["error"]["code"], "unknown_policy");
}

/// Lo que pidió el propietario: que `clean2d` no esconda un fallo de
/// generación de coordenadas detrás de un código cero.
#[test]
fn clean2d_says_how_many_molecules_it_could_redraw() {
    let folder = Folder::new("clean2d-estado");
    let (origin, destination) = (folder.at("origen.cmsn"), folder.at("limpio.cmsn"));
    let (_, _, code) = run(&["draw", "--smiles", "CC(=O)Oc1ccccc1C(=O)O", "--out", &text(&origin)]);
    assert_eq!(code, 0);
    let (value, _, code) = run(&["clean2d", "--in", &text(&origin), "--out", &text(&destination)]);
    assert_eq!(code, 0, "se pudo con todas");
    let result = &value["result"];
    assert_eq!(result["status"], "done");
    assert_eq!(result["attempted"], 1);
    assert_eq!(result["redrawn"], 1);
    assert_eq!(result["could_not"].as_array().expect("lista").len(), 0);
    assert!(result["moved"].as_u64().expect("movidos") > 0);
    assert!(destination.exists(), "y el archivo está");
}

/// Y que `export` pueda negarse a escribir si se pierde química.
#[test]
fn strict_export_refuses_to_lose_chemistry() {
    let folder = Folder::new("export-estricto");
    let origin = folder.at("origen.cmsn");
    let (_, _, code) = run(&["draw", "--smiles", "C[C@H](N)C(=O)O", "--out", &text(&origin)]);
    assert_eq!(code, 0);

    // Una imagen no guarda la estructura: en estricto, no se escribe.
    let picture = folder.at("estructura.png");
    let (value, _, code) = run(&["export", "--in", &text(&origin), "--out", &text(&picture), "--strict"]);
    assert_eq!(code, 4, "la química se perdería");
    assert_eq!(value["error"]["code"], "picture_has_no_chemistry");
    assert!(!picture.exists(), "y no se ha escrito nada");

    // Sin «--strict», la imagen se escribe como siempre.
    let (_, _, code) = run(&["export", "--in", &text(&origin), "--out", &text(&picture)]);
    assert_eq!(code, 0);
    assert!(picture.exists());

    // Un formato que sí guarda la estructura pasa el modo estricto.
    let molfile = folder.at("estructura.mol");
    let (value, _, code) = run(&["export", "--in", &text(&origin), "--out", &text(&molfile), "--strict"]);
    assert_eq!(code, 0, "un molfile guarda la química");
    assert_eq!(value["result"]["losses"]["stereocenters"], 0);
    assert!(molfile.exists());
}

/// Una composición con ocupación fraccionaria de disolvente no es una
/// especie molecular: tiene masa molar, que es lo que se pesa, pero no masa
/// monoisotópica, que es lo que vería un espectro.
#[test]
fn a_fractional_solvate_has_no_monoisotopic_mass() {
    let (value, _, code) = run(&["elemental", "--formula", "C6H12O6"]);
    assert_eq!(code, 0);
    assert_eq!(value["result"]["discrete_species"], true);
    let mass = value["result"]["monoisotopic"].as_f64().expect("la masa de la glucosa");
    assert!((mass - 180.0634).abs() < 1e-3, "{mass}");

    let (value, _, code) = run(&["elemental", "--formula", "C6H12O6·0.5H2O"]);
    assert_eq!(code, 0, "la fórmula es legítima: un hemihidrato se pesa");
    assert_eq!(value["result"]["discrete_species"], false);
    assert!(value["result"]["monoisotopic"].is_null(), "y no se da una masa que nadie vería");
    assert!(value["result"]["weight"].as_f64().expect("la masa molar") > 189.0);
}

/// Y dice qué configuración declara el dibujo en cada sitio, o por qué no
/// la declara. La L-alanina es S; dibujada sin cuña, no es nada.
#[test]
fn perceive_tells_the_configuration_the_drawing_declares() {
    let (value, _, code) = run(&["perceive", "--smiles", "C[C@H](N)C(=O)O"]);
    assert_eq!(code, 0);
    let sites = value["result"]["possible_stereo"].as_array().expect("los sitios");
    assert_eq!(sites.len(), 1, "la alanina tiene un centro");
    assert_eq!(sites[0]["configuration"], "S", "la L-alanina es S");
    assert!(sites[0]["undecided_because"].is_null());

    // El mismo esqueleto sin declarar nada: el sitio sigue estando, la
    // configuración no, y se dice por qué.
    let (value, _, code) = run(&["perceive", "--smiles", "CC(N)C(=O)O"]);
    assert_eq!(code, 0);
    let sites = value["result"]["possible_stereo"].as_array().expect("los sitios");
    assert_eq!(sites.len(), 1, "el centro está ahí aunque no se declare");
    assert!(sites[0]["configuration"].is_null(), "sin cuña no hay R ni S");
    assert!(sites[0]["undecided_because"].is_string(), "y se dice por qué");
}

/// El catálogo es la puerta de entrada de un programa que no sabe nada de
/// ChemUSON: tiene que decir qué órdenes hay y qué promete el programa.
#[test]
fn the_catalogue_says_what_the_program_does_and_what_it_never_does() {
    let (value, _, code) = run(&["capabilities"]);
    assert_eq!(code, 0);
    assert_eq!(value["ok"], true);
    let result = &value["result"];
    assert_eq!(result["api"], "1.6", "el contrato está versionado");
    let names: Vec<&str> =
        result["commands"].as_array().unwrap().iter().filter_map(|c| c["name"].as_str()).collect();
    for expected in ["capabilities", "draw", "analyze", "validate", "name", "clean2d", "export", "elemental"]
    {
        assert!(names.contains(&expected), "falta la orden {expected}: {names:?}");
    }
    // Las promesas: ni Python, ni internet, ni modelos, ni puertos, ni pisar
    // nada sin permiso. Están en el catálogo para que se puedan comprobar.
    for promise in
        ["offline", "uses_python", "asks_a_language_model", "opens_a_port", "overwrites_without_asking"]
    {
        assert!(result[promise].is_boolean(), "{promise} debería estar en el catálogo");
    }
    assert_eq!(result["offline"], true);
    assert_eq!(result["uses_python"], false);
    assert_eq!(result["asks_a_language_model"], false);
    assert_eq!(result["opens_a_port"], false);
    assert_eq!(result["overwrites_without_asking"], false);
    // Y los códigos de salida, que un guion necesita para decidir.
    let codes: Vec<i64> =
        result["exit_codes"].as_array().unwrap().iter().filter_map(|c| c["code"].as_i64()).collect();
    assert_eq!(codes, vec![0, 1, 2, 3, 4, 5, 6]);
}

/// Dibujar, guardar, volver a leer y analizar: la aspirina pesa lo que pesa.
#[test]
fn a_structure_can_be_drawn_saved_and_analysed_again() {
    let folder = Folder::new("aspirina");
    let file = folder.at("aspirina.cmsn");
    let (value, _, code) = run(&["draw", "--smiles", "CC(=O)Oc1ccccc1C(=O)O", "--out", &text(&file)]);
    assert_eq!(code, 0, "{value}");
    assert_eq!(value["result"]["formula"], "C9H8O4");
    assert_eq!(value["result"]["atoms"], 13, "los hidrógenos no se dibujan");
    assert!(file.exists(), "el documento se escribió");

    let (value, _, code) = run(&["analyze", "--in", &text(&file)]);
    assert_eq!(code, 0);
    let result = &value["result"];
    assert_eq!(result["formula"], "C9H8O4");
    let weight = result["weight"].as_f64().expect("peso");
    assert!((weight - 180.16).abs() < 0.01, "{weight}");
    let mono = result["monoisotopic"].as_f64().expect("monoisotópica");
    assert!((mono - 180.042).abs() < 0.01, "{mono}");
    // Y el análisis de lo leído dice lo mismo que el de lo escrito.
    let (direct, _, _) = run(&["analyze", "--smiles", "CC(=O)Oc1ccccc1C(=O)O"]);
    assert_eq!(direct["result"]["formula"], result["formula"]);
}

/// Nada se pisa sin autorización, y cuando se autoriza, se dice.
#[test]
fn nothing_is_overwritten_without_being_told_to() {
    let folder = Folder::new("pisar");
    let file = folder.at("dibujo.svg");
    std::fs::write(&file, b"lo que ya estaba").expect("escribir");
    let (value, said, code) = run(&["export", "--smiles", "CCO", "--out", &text(&file)]);
    assert_eq!(code, 5, "el código de «ya existe»");
    assert_eq!(value["error"]["code"], "already_exists");
    assert!(said.contains("ya existe"), "y se explica por el error estándar: {said}");
    assert_eq!(std::fs::read(&file).unwrap(), b"lo que ya estaba", "el archivo no se tocó");

    let (value, _, code) = run(&["export", "--smiles", "CCO", "--out", &text(&file), "--force"]);
    assert_eq!(code, 0, "{value}");
    assert_eq!(value["result"]["written"]["replaced"], true);
    let svg = std::fs::read_to_string(&file).unwrap();
    assert!(svg.starts_with("<svg") || svg.contains("<svg"), "ahora hay un SVG");
}

/// Cada manera de equivocarse tiene su código, y el código es el que dice el
/// catálogo. Un guion decide con esto.
#[test]
fn every_way_of_being_wrong_has_its_own_exit_code() {
    let folder = Folder::new("errores");
    let cases: [(&[&str], i32, &str); 6] = [
        (&["pintar"], 1, "unknown_command"),
        (&["analyze", "--smiles", "CCO", "--color", "rojo"], 1, "unknown_option"),
        (&["analyze"], 1, "no_source"),
        (&["analyze", "--in", "no-existe-de-verdad.cmsn"], 2, "cannot_read"),
        (&["elemental", "--formula", "Xx2"], 3, "bad_formula"),
        (&["analyze", "--smiles", "esto no es un smiles"], 3, "bad_smiles"),
    ];
    for (args, expected, name) in cases {
        let (value, said, code) = run(args);
        assert_eq!(code, expected, "{args:?} dio {value}");
        assert_eq!(value["ok"], false);
        assert_eq!(value["error"]["code"], name, "{args:?}");
        assert!(!said.trim().is_empty(), "{args:?} no explicó nada");
    }
    // Un documento que no es un documento.
    let bad = folder.at("roto.cmsn");
    std::fs::write(&bad, b"{ esto no es JSON").expect("escribir");
    let (value, _, code) = run(&["validate", "--in", &text(&bad)]);
    assert_eq!(code, 3, "{value}");
    assert_eq!(value["error"]["code"], "not_a_document");
}

/// Lo que se calla también importa: el resultado va por la salida estándar y
/// las explicaciones por el error estándar, nunca mezclados.
#[test]
fn the_result_and_the_explanations_never_share_a_channel() {
    let (value, said, code) = run(&["analyze", "--smiles", "CCO"]);
    assert_eq!(code, 0);
    assert!(said.trim().is_empty(), "una orden que sale bien no escribe por el error estándar: {said}");
    assert_eq!(value["command"], "analyze");
    assert_eq!(value["chemuson"]["api"], "1.6");
    // Con --quiet, ni siquiera al fallar.
    let (value, said, code) = run(&["elemental", "--formula", "Xx2", "--quiet"]);
    assert_eq!(code, 3);
    assert!(said.trim().is_empty(), "{said}");
    assert_eq!(value["error"]["code"], "bad_formula", "pero el JSON lo sigue diciendo");
}

/// El análisis elemental compara lo calculado con lo medido.
#[test]
fn the_elemental_analysis_compares_what_was_measured() {
    let (value, _, code) = run(&["elemental", "--formula", "C9H8O4", "--found", "C:59.9,H:4.5"]);
    assert_eq!(code, 0);
    let result = &value["result"];
    assert_eq!(result["formula"], "C9H8O4");
    let carbon = result["percentages"][0]["percent"].as_f64().unwrap();
    assert!((carbon - 60.0).abs() < 0.01, "{carbon}");
    let found = result["deviations"].as_array().unwrap();
    assert_eq!(found.len(), 2);
    let difference = found[0]["difference"].as_f64().unwrap();
    assert!((difference + 0.101).abs() < 0.01, "{difference}");
}

/// Limpiar deja el documento en otro archivo y no toca el de partida.
#[test]
fn cleaning_writes_somewhere_else_and_leaves_the_original_alone() {
    let folder = Folder::new("limpiar");
    let (from, into) = (folder.at("antes.cmsn"), folder.at("despues.cmsn"));
    run(&["draw", "--smiles", "CCCCCCO", "--out", &text(&from)]);
    let before = std::fs::read(&from).expect("leer");
    let (value, _, code) = run(&["clean2d", "--in", &text(&from), "--out", &text(&into)]);
    assert_eq!(code, 0, "{value}");
    assert!(value["result"]["moved"].as_u64().unwrap() > 0, "algo se movió");
    assert_eq!(std::fs::read(&from).unwrap(), before, "el de partida sigue igual");
    // Y lo limpiado sigue siendo la misma molécula.
    let (value, _, _) = run(&["analyze", "--in", &text(&into)]);
    assert_eq!(value["result"]["formula"], "C6H14O");
}

/// Una molécula cuya configuración depende de la geometría de dos dobles
/// enlaces —las dos ramas son el mismo but-2-enilo, una Z y otra E— se
/// analizaba con un error: el servicio comprobaba el descriptor guardado del
/// centro **antes** de aplicar la configuración de los dobles enlaces de la
/// que ese descriptor depende, así que ninguna paridad lo reproducía y el
/// documento se rechazaba entero.
#[test]
fn a_centre_that_depends_on_double_bonds_does_not_refuse_the_whole_molecule() {
    let (out, _, code) = run(&["analyze", "--smiles", r"O[C@H](C/C=C\C)C/C=C/C"]);
    assert_eq!(code, 0, "{out}");
    assert_eq!(out["result"]["formula"], "C9H16O");
    // Y los dos dobles enlaces se siguen leyendo.
    let (seen, _, code) = run(&["perceive", "--smiles", r"O[C@H](C/C=C\C)C/C=C/C"]);
    assert_eq!(code, 0, "{seen}");
    let sites = seen["result"]["possible_stereo"].as_array().expect("sitios");
    let sides: Vec<&str> = sites.iter().filter_map(|s| s["configuration"].as_str()).collect();
    assert_eq!(sides, ["Z", "E", "S"], "un doble enlace Z, otro E, y el centro que depende de ellos: {seen}");
}

/// La explicación sale de las decisiones del motor, sólo si se pide, y no cambia nada más.
#[test]
fn explain_cip_tells_why_and_changes_nothing_else() {
    let smiles = r"O[C@H](C/C=C\C)C/C=C/C";
    let (plain, _, code) = run(&["perceive", "--smiles", smiles]);
    assert_eq!(code, 0);
    let (mut told, _, code) = run(&["perceive", "--smiles", smiles, "--explain-cip"]);
    assert_eq!(code, 0);
    let sites = told["result"]["possible_stereo"].as_array_mut().expect("sitios");
    let centre = sites.iter().find(|site| site["kind"] == "dependent").expect("el centro").clone();
    assert_eq!(
        (centre["configuration"].as_str(), centre["status"].as_str()),
        (Some("S"), Some("determined"))
    );
    let ranking = &centre["cip"]["ranking"][0];
    let rules: Vec<_> = ranking["decisions"]
        .as_array()
        .expect("decisiones")
        .iter()
        .map(|one| one["rule"].as_str().expect("una regla"))
        .collect();
    assert_eq!(rules, ["1a", "3", "1a"], "{ranking}");
    let marks: Vec<_> = ranking["auxiliary"]
        .as_array()
        .expect("auxiliares")
        .iter()
        .map(|one| one["descriptor"].as_str().expect("declarado"))
        .collect();
    assert_eq!(marks, ["Z", "E"]);
    assert_eq!(ranking["auxiliary_truncated"], false);
    assert!(centre["cip"]["geometry"].is_object());
    for site in sites {
        site.as_object_mut().expect("objeto").remove("cip").expect("cada sitio se explica");
    }
    assert_eq!(told["result"], plain["result"], "sin la explicación, es la misma respuesta");
}

/// De quince elementos superpesados hay masa molar tabulada pero no masa del
/// isótopo más abundante. Antes, la orden daba la suma de lo que sí tenía:
/// un número con pinta de masa al que le faltaba un elemento entero. Ahora no
/// da masa y dice qué falta.
#[test]
fn an_incomplete_monoisotopic_mass_is_not_given_as_if_it_were_one() {
    // El rutherfordio tiene masa molar: la fórmula es legítima.
    let (value, _, code) = run(&["elemental", "--formula", "C6H6Rf"]);
    assert_eq!(code, 0, "la fórmula se entiende y el análisis elemental se puede hacer");
    assert!(value["result"]["weight"].as_f64().expect("masa molar") > 0.0);
    assert_eq!(value["result"]["discrete_species"], true, "seis, seis y uno: es discreta");
    assert!(
        value["result"]["monoisotopic"].is_null(),
        "la suma de lo que sí se tiene no es la masa monoisotópica de esto"
    );
    assert_eq!(
        value["result"]["monoisotopic_missing"],
        serde_json::json!(["Rf"]),
        "y se dice de qué elemento falta: {:?}",
        value["result"]
    );

    // Con todos los elementos tabulados, la masa sale y no falta nada.
    let (value, _, code) = run(&["elemental", "--formula", "C6H6"]);
    assert_eq!(code, 0);
    assert!((value["result"]["monoisotopic"].as_f64().expect("masa") - 78.0470).abs() < 1e-3);
    assert_eq!(value["result"]["monoisotopic_missing"], serde_json::json!([]));
}

/// Un documento no se guarda con nombre de imagen: se dice qué orden hace eso.
#[test]
fn a_document_is_never_written_under_the_name_of_something_else() {
    let folder = Folder::new("extension");
    let (drawing, picture) = (folder.at("a.cmsn"), folder.at("a.PNG"));
    let (value, _, code) = run(&["draw", "--smiles", "CCO", "--out", &text(&picture)]);
    assert_eq!((code, value["error"]["code"].as_str()), (1, Some("bad_format")), "{value}");
    assert_eq!(run(&["draw", "--smiles", "CCO", "--out", &text(&drawing)]).2, 0);
    let (_, _, code) = run(&["clean2d", "--in", &text(&drawing), "--out", &text(&folder.at("b.mol"))]);
    assert_eq!(code, 1);
    assert!(!picture.exists() && !folder.at("b.mol").exists());
    assert_eq!(run(&["export", "--in", &text(&drawing), "--out", &text(&picture)]).2, 0);
}

#[test]
fn what_is_drawn_lands_on_the_page() {
    let folder = Folder::new("hoja");
    let out = folder.at("a.cmsn");
    assert_eq!(run(&["draw", "--smiles", "CCCCCCc1ccccc1", "--out", &text(&out)]).2, 0);
    let document = chemuson_document::load_file(&out).expect("se abre");
    let page = document.settings();
    for atom in document.graph().atoms() {
        assert!((0.0..page.paper_width).contains(&atom.x) && (0.0..page.paper_height).contains(&atom.y));
    }
}

/// MAN-01, por la orden de verdad: el nombre cuenta la molécula entera y no sólo un brazo.
#[test]
fn the_name_is_that_of_the_whole_molecule() {
    let (answer, _, code) = run(&["name", "--smiles", "NCCCc1ccc(C(C)NCO)cc1"]);
    assert_eq!(code, 0, "{answer}");
    assert_eq!(answer["result"]["name"], "({1-[4-(3-aminopropyl)phenyl]ethyl}amino)methanol", "{answer}");
}

/// Lo que ya leía quien usaba la orden sigue ahí: `source`, `name` y `omits`. Lo añadido no estorba.
#[test]
fn the_name_order_keeps_its_fields_and_says_how_it_went() {
    let ask = |smiles: &str| {
        let (answer, _, code) = run(&["name", "--smiles", smiles]);
        assert_eq!(code, 0, "{answer}");
        answer["result"].clone()
    };
    let whole = ask("CCO");
    assert_eq!(whole["source"], "CCO");
    assert_eq!(whole["name"], "ethanol");
    assert_eq!(whole["omits"], serde_json::json!([]));
    assert_eq!(whole["status"], "complete");

    // A medias: no hay nombre, y lo que se juntó va aparte con lo que le falta.
    let partial = ask("CC(=[18O])O");
    assert!(partial["name"].is_null(), "{partial}");
    assert_eq!(partial["status"], "partial");
    assert_eq!(partial["partial"]["text"], "acetic acid");
    assert_eq!(partial["partial"]["omits"], serde_json::json!(["los isótopos"]));
    assert!(partial["why"].as_str().is_some_and(|why| why.starts_with("No se pudo generar")), "{partial}");

    let none = ask("CCO.CCO");
    assert!(none["name"].is_null(), "{none}");
    assert_eq!(none["status"], "unsupported");
    assert!(none["why"].is_string(), "{none}");
}

/// Lo que las piezas son juntas sale del documento, no se supone.
#[test]
fn the_declared_relations_of_a_document_reach_the_name_and_the_analysis() {
    let folder = std::env::temp_dir().join(format!("chemuson-cli-relaciones-{}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    let path = folder.join("hidrato.cmsn");
    let (answer, _, code) = run(&["draw", "--smiles", "CCO.O", "--out", &text(&path)]);
    assert_eq!(code, 0, "{answer}");
    let (plain, _, _) = run(&["name", "--in", &text(&path)]);
    assert!(plain["result"].get("relations").is_none(), "{plain}");

    let mut saved: Value = serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
    let atoms = &saved["model"]["atoms"];
    let list = atoms.as_array().expect("los átomos");
    let ids: Vec<i64> = list.iter().map(|atom| atom["id"].as_i64().unwrap()).collect();
    saved["component_relations"] = serde_json::json!([{"kind": "hydrate", "members": [[ids[0]], [ids[3]]]}]);
    std::fs::write(&path, saved.to_string()).unwrap();
    let (named, _, code) = run(&["name", "--in", &text(&path)]);
    assert_eq!(code, 0, "{named}");
    assert_eq!(named["result"]["name"], "ethanol—water (1/1)", "{named}");
    let (weighed, _, _) = run(&["analyze", "--in", &text(&path)]);
    assert_eq!(weighed["result"]["relations"]["groups"][0]["formula"], "C2H6O·H2O", "{weighed}");
    std::fs::remove_dir_all(&folder).unwrap();
}

#[test]
fn perceive_tells_the_ligands_of_a_metal_and_why_it_does_not_know_its_state() {
    let ask = |smiles: &str| run(&["perceive", "--smiles", smiles]).0["result"]["coordination"][0].clone();
    let one = ask("N1CCN->[Pt]<-1(Cl)Cl");
    assert_eq!(
        (&one["element"], &one["oxidation_state"], &one["sites"]),
        (&"Pt".into(), &2.into(), &4.into())
    );
    assert!(one["ligands"].as_array().unwrap().iter().any(|ligand| ligand["denticity"] == 2));
    let other = ask("O=[N][Fe](=C=O)(=C=O)=C=O");
    assert!(other["oxidation_state"].is_null() && other["oxidation_undetermined_because"].is_string());
}

#[test]
fn a_name_can_be_asked_for_its_decisions() {
    let (told, _, code) = run(&["name", "--smiles", "OCCC(CCCl)CC(=O)c1ccccc1", "--explain"]);
    assert_eq!(code, 0);
    let one = &told["result"]["explanation"][0];
    assert_eq!(one["name"], told["result"]["name"]);
    assert_eq!(one["groups"]["rule"], "P-41");
    assert_eq!(one["groups"]["found"][0]["function"], "Ketone");
    assert_eq!(one["groups"]["found"][0]["principal"], true);
    assert_eq!(one["parent"]["stages"][0]["rule"], "P-44.1.1");
    let rivals = one["discarded_names"].as_array().expect("los hay");
    assert!(rivals.iter().any(|rival| rival["rule"] == "P-14.4(c)"), "{rivals:?}");
    // Quien no la pide no la recibe.
    let (told, _, _) = run(&["name", "--smiles", "CCO"]);
    assert!(told["result"].get("explanation").is_none());
}

/// Lo que se exporta se puede volver a leer, y dice la misma molécula.
#[test]
fn what_is_exported_as_a_structure_can_be_read_again() {
    let folder = Folder::new("vuelta");
    for (index, smiles) in [
        "C[C@H](N)C(=O)O",
        "C/C=C\\C",
        "[13CH3][N+](C)(C)CC(=O)[O-]",
        "c1ccc2[nH]ccc2c1",
        "[CH3]",
        "[Na+].[Cl-]",
        "CP(C)=O",
    ]
    .into_iter()
    .enumerate()
    {
        let (direct, _, _) = run(&["analyze", "--smiles", smiles]);
        for kind in ["mol", "sdf", "cml"] {
            let file = text(&folder.at(&format!("{index}.{kind}")));
            assert_eq!(run(&["export", "--smiles", smiles, "--out", &file]).2, 0, "{smiles} {kind}");
            let (back, _, code) = run(&["analyze", "--in", &file]);
            assert_eq!(code, 0, "{smiles} {kind}: {back}");
            for field in ["formula", "charge", "inchikey", "monoisotopic"] {
                assert_eq!(back["result"][field], direct["result"][field], "{smiles} {kind} {field}");
            }
            assert_eq!(
                back["result"]["summary"]["smiles"], direct["result"]["summary"]["smiles"],
                "{smiles} {kind}"
            );
        }
    }
}

const V3000: &str = "
  prueba

  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 4 3 0 0 1
M  V30 BEGIN ATOM
M  V30 1 C 0 0 0 0
M  V30 2 F 0 1.5 0 0
M  V30 3 Cl 1.3 -0.75 0 0
M  V30 4 Br -1.3 -0.75 0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2 CFG=1
M  V30 2 1 1 3
M  V30 3 1 1 4
M  V30 END BOND
M  V30 END CTAB
M  END
";

/// V3000 se lee con su configuración, y si dice algo que no cabe en el documento, se avisa.
#[test]
fn a_v3000_block_keeps_its_configuration_and_tells_what_it_drops() {
    let folder = Folder::new("v3000");
    let file = folder.at("a.mol");
    std::fs::write(&file, V3000).unwrap();
    let (value, _, code) = run(&["analyze", "--in", &text(&file)]);
    assert_eq!(code, 0, "{value}");
    assert_eq!(value["result"]["formula"], "CHBrClF");
    assert!(value["result"]["summary"]["smiles"].as_str().unwrap().contains('@'), "{value}");
    assert!(value.get("warnings").is_none(), "{value}");
    let group =
        "M  V30 END BOND\nM  V30 BEGIN COLLECTION\nM  V30 MDLV30/STERAC1 ATOMS=(1 1)\nM  V30 END COLLECTION";
    std::fs::write(&file, V3000.replace("M  V30 END BOND", group)).unwrap();
    let (value, _, code) = run(&["analyze", "--in", &text(&file)]);
    assert_eq!(code, 0, "{value}");
    assert!(value["warnings"][0].as_str().unwrap().contains("racémica"), "{value}");
}

/// De un SDF con varias no se elige ninguna en silencio.
#[test]
fn an_sdf_with_several_structures_asks_which_one() {
    let folder = Folder::new("sdf");
    let (one, file) = (folder.at("una.mol"), folder.at("varias.sdf"));
    let mut all = String::new();
    for smiles in ["CCO", "c1ccccc1"] {
        run(&["export", "--smiles", smiles, "--out", &text(&one), "--force"]);
        all += &format!("{}> <dato>\n7\n\n$$$$\n", std::fs::read_to_string(&one).unwrap());
    }
    std::fs::write(&file, all).unwrap();
    let file = text(&file);
    let (value, _, code) = run(&["analyze", "--in", &file]);
    assert_eq!(
        (code, &value["error"]["code"], &value["result"]["records"]),
        (1, &"several_structures".into(), &2.into())
    );
    let (value, _, code) = run(&["analyze", "--in", &file, "--record", "2"]);
    assert_eq!((code, &value["result"]["formula"]), (0, &"C6H6".into()));
    for which in ["0", "3", "x"] {
        assert_eq!(run(&["analyze", "--in", &file, "--record", which]).0["error"]["code"], "no_such_record");
    }
    assert_eq!(run(&["analyze", "--in", &text(&one), "--record", "1"]).0["error"]["code"], "no_records");
}

/// Un archivo roto no da una molécula, y un documento con otro nombre se sigue leyendo.
#[test]
fn a_broken_structure_is_an_error_and_a_renamed_document_still_opens() {
    let folder = Folder::new("rotos");
    for (name, inside) in [
        ("a.mol", ""),
        ("b.mol", "no soy un MOL\n"),
        ("c.sdf", "$$$$\n"),
        ("d.cml", "<cml/>"),
        ("e.cml", "<cml"),
        ("f.mol", "\n\n\n  0  0  0  0  0  0  0  0  0  0999 V2000\nM  END\n"),
        ("g.mol", "\n\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n"),
    ] {
        let file = folder.at(name);
        std::fs::write(&file, inside).unwrap();
        let (value, _, code) = run(&["analyze", "--in", &text(&file)]);
        assert_eq!((code, &value["error"]["code"]), (3, &"bad_structure".into()), "{name}: {value}");
        assert!(value.get("result").is_none(), "{name}: {value}");
    }
    assert_eq!(run(&["analyze", "--in", "no-existe.mol"]).2, 2);
    let (document, renamed) = (folder.at("x.cmsn"), folder.at("x.mol"));
    run(&["draw", "--smiles", "CCO", "--out", &text(&document)]);
    std::fs::rename(&document, &renamed).unwrap();
    let (value, _, code) = run(&["analyze", "--in", &text(&renamed)]);
    assert_eq!((code, &value["result"]["formula"]), (0, &"C2H6O".into()));
}

/// El catálogo anuncia como lectura exactamente lo que se lee.
#[test]
fn the_catalogue_announces_what_can_be_read() {
    let (value, _, _) = run(&["capabilities"]);
    assert_eq!(
        value["result"]["formats"]["read"],
        serde_json::json!(["cmsn", "smiles", "mol", "sdf", "cml"])
    );
}

/// Un anillo a medio marcar como aromático conserva sus dobles enlaces en CML; una línea de
/// interacción no cabe en MOL, y se dice.
#[test]
fn a_half_marked_ring_keeps_its_formula_and_a_dropped_line_is_told() {
    let folder = Folder::new("medias");
    let (drawn, cml, mol) = (folder.at("a.cmsn"), folder.at("a.cml"), folder.at("a.mol"));
    run(&["draw", "--smiles", "c1ccccc1", "--out", &text(&drawn)]);
    let mut document: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&drawn).unwrap()).unwrap();
    for (index, bond) in document["model"]["bonds"].as_array_mut().unwrap().iter_mut().enumerate() {
        bond["order"] = (1 + index % 2).into();
        bond["is_aromatic"] = (index % 2 == 1 || index == 0).into();
    }
    std::fs::write(&drawn, document.to_string()).unwrap();
    let (value, _, code) = run(&["export", "--in", &text(&drawn), "--out", &text(&cml)]);
    assert_eq!(code, 0, "{value}");
    for file in [&drawn, &cml] {
        assert_eq!(run(&["analyze", "--in", &text(file)]).0["result"]["formula"], "C6H6");
    }
    run(&["draw", "--smiles", "CO.[Pd]", "--out", &text(&drawn), "--force"]);
    let mut document: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&drawn).unwrap()).unwrap();
    let bonds = document["model"]["bonds"].as_array_mut().unwrap();
    let mut line = bonds[0].clone();
    line["id"] = 99.into();
    (line["a1_id"], line["a2_id"]) = (bonds[0]["a2_id"].clone(), document["model"]["atoms"][2]["id"].clone());
    line["style"] = "interaction".into();
    document["model"]["bonds"].as_array_mut().unwrap().push(line);
    std::fs::write(&drawn, document.to_string()).unwrap();
    let (value, _, code) = run(&["export", "--in", &text(&drawn), "--out", &text(&mol)]);
    assert_eq!((code, &value["result"]["losses"]["links"]), (0, &1.into()), "{value}");
    assert!(value["result"]["losses"]["warning"].as_str().unwrap().contains("interacción"));
    let strict = run(&["export", "--in", &text(&drawn), "--out", &text(&mol), "--force", "--strict"]);
    assert_eq!(strict.0["error"]["code"], "would_lose_chemistry");
}
