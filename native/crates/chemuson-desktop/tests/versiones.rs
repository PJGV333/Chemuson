//! La versión del producto vive en un sitio y nadie más la escribe.
//!
//! La comprobación completa, con la entrega armada delante, es
//! `packaging/comprobaciones/versiones.sh`. Esto es la parte que no depende
//! de haber compilado nada y que, por tanto, puede viajar con las pruebas:
//! que lo que anuncia el programa salga del manifiesto del taller y que el
//! empaquetado no vuelva a tener la versión escrita dentro.

use std::fs;
use std::path::PathBuf;

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..").canonicalize().expect("la raíz del taller")
}

fn read(relative: &str) -> String {
    let path = root().join(relative);
    fs::read_to_string(&path).unwrap_or_else(|e| panic!("leer {}: {e}", path.display()))
}

/// La versión que lleva el programa es la del manifiesto, no otra.
#[test]
fn the_program_says_the_version_the_workspace_declares() {
    let manifest = read("Cargo.toml");
    let declared = manifest
        .lines()
        .find_map(|line| line.strip_prefix("version = \"")?.strip_suffix('"'))
        .expect("el manifiesto declara una versión");
    assert_eq!(
        declared,
        env!("CARGO_PKG_VERSION"),
        "el programa dice {} y el manifiesto {declared}",
        env!("CARGO_PKG_VERSION")
    );
}

/// El instalador de Windows no puede llevarla escrita: tiene que recibirla,
/// y negarse si no llega. Un instalador que anuncie una versión distinta de
/// la del programa que lleva dentro es peor que no tener instalador.
#[test]
fn the_windows_installer_is_given_the_version_and_refuses_without_it() {
    let script = read("packaging/windows/chemuson.iss");
    assert!(
        !script.contains("#define Version"),
        "chemuson.iss vuelve a tener la versión escrita dentro:\n{script}"
    );
    assert!(script.contains("#ifndef Version"), "chemuson.iss no comprueba que le llegue la versión");
    assert!(script.contains("#error"), "chemuson.iss no se niega a armarse sin versión");
    let builder = read("packaging/windows/build.ps1");
    assert!(builder.contains("/DVersion="), "build.ps1 no le pasa la versión al instalador");
}

/// El manifiesto de Flatpak busca la entrega por un nombre estable, para no
/// repetir la versión en otro archivo.
#[test]
fn the_flatpak_manifest_does_not_name_a_version() {
    let manifest = read("packaging/flatpak/io.github.PJGV333.ChemusonNative.yml");
    assert!(
        manifest.contains("dist/chemuson-linux-x86_64"),
        "el manifiesto de Flatpak no busca la entrega por su nombre estable"
    );
    for line in manifest.lines() {
        let path = line.trim_start().trim_start_matches("path:").trim();
        assert!(
            !path.starts_with("../../dist/chemuson-0") && !path.starts_with("../../dist/chemuson-1"),
            "el manifiesto de Flatpak nombra una versión concreta: {line}"
        );
    }
    // Y quien deja ese nombre es build.sh.
    let builder = read("packaging/linux/build.sh");
    assert!(
        builder.contains("chemuson-linux-x86_64"),
        "build.sh no deja el enlace estable que busca Flatpak"
    );
}

/// Las versiones de los contratos son suyas y no siguen a la del producto:
/// cambiarlas es cambiar un formato, y eso tiene otro proceso.
#[test]
fn the_contracts_keep_their_own_versions() {
    let cmsn = read("crates/chemuson-document/src/persistence.rs");
    assert!(
        cmsn.contains("const VERSION: &str = \"0.1.0\""),
        "la versión del formato .cmsn ha cambiado: eso no se hace al versionar el producto"
    );
    let cli = read("crates/chemuson-cli/src/salida.rs");
    // 1.2: `name` añade `status`, `alternative` y `partial` (campaña N.1, CLI.md).
    // 1.3: `name` añade `preference` y acepta `--adduct` (campaña N.2, CLI.md).
    // 1.4: `name` acepta `--explain` y añade las decisiones tomadas (campaña N.4, CLI.md).
    // 1.5: `analyze` dice de qué especie son el ion y el patrón isotópico (campaña N.4, CLI.md).
    // 1.6: `--in` lee MOL, SDF y CML, y `export` cuenta las líneas que pierde (campaña N.4.2, CLI.md).
    assert!(cli.contains("pub const API: &str = \"1.6\""), "la versión del contrato de la CLI ha cambiado");
}
