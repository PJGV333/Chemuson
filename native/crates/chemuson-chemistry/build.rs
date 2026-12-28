//! Compila el servicio en C++ y lo une con RDKit en una sola biblioteca.
//!
//! `RDKIT_ROOT` indica dónde está instalado RDKit; véase
//! `docs/rust-migration/NATIVE_ARCHITECTURE.md` para construirlo.

fn main() {
    println!("cargo:rerun-if-changed=csrc/service.cpp");
    println!("cargo:rerun-if-env-changed=RDKIT_ROOT");
    #[cfg(feature = "rdkit")]
    rdkit::build();
}

#[cfg(feature = "rdkit")]
mod rdkit {
    use std::path::{Path, PathBuf};
    use std::process::{Command, Stdio};
    use std::{env, fs, io::Write};

    /// Bibliotecas de Boost que RDKit usa compiladas; el resto son cabeceras.
    const BOOST: [&str; 1] = ["boost_charconv"];

    pub fn build() {
        let root = env::var_os("RDKIT_ROOT").map(PathBuf::from).unwrap_or_else(|| {
            let home = env::var_os("HOME").or_else(|| env::var_os("USERPROFILE")).unwrap_or_default();
            Path::new(&home).join(".cache/chemuson-native/rdkit-install")
        });
        let library = root.join("lib");
        assert!(
            library.is_dir(),
            "No se encuentra RDKit en {}. Constrúyalo con tools/native/build-rdkit.sh, \
             indique RDKIT_ROOT o compile sin la característica `rdkit`.",
            root.display()
        );
        cc::Build::new()
            .cpp(true)
            .std("c++20")
            .file("csrc/service.cpp")
            .includes([root.join("include/rdkit"), root.join("include")])
            .flag_if_supported("-Wno-deprecated-declarations")
            .cargo_metadata(false)
            .compile("chemuson_service");
        let out = PathBuf::from(env::var_os("OUT_DIR").unwrap());
        // Con las herramientas de Microsoft las bibliotecas se llaman de otra
        // forma y no hay que unirlas: su enlazador busca en todas las que se
        // le dan, sin importar el orden, así que basta con nombrarlas.
        //
        // **Esta rama no se ha compilado nunca**: en la máquina donde se
        // escribió no hay ni el objetivo de Windows ni RDKit para Windows.
        // Está escrita porque la rama de GNU —`ar -M` y `g++`— fallaría allí
        // con seguridad, y así al menos hay por dónde empezar. Véase
        // `docs/native-consolidation/REMAINING_WORK.md`.
        if env::var("CARGO_CFG_TARGET_ENV").as_deref() == Ok("msvc") {
            let mut libraries: Vec<PathBuf> = fs::read_dir(&library)
                .unwrap()
                .map(|entry| entry.unwrap().path())
                .filter(|path| path.extension().is_some_and(|end| end == "lib"))
                .collect();
            libraries.sort();
            println!("cargo:rustc-link-search=native={}", out.display());
            println!("cargo:rustc-link-search=native={}", library.display());
            println!("cargo:rustc-link-lib=static=chemuson_service");
            for path in &libraries {
                let name = path.file_stem().unwrap_or_default().to_string_lossy();
                println!("cargo:rustc-link-lib=static={name}");
            }
            return;
        }
        let mut archives = vec![out.join("libchemuson_service.a")];
        let mut found: Vec<PathBuf> = fs::read_dir(&library)
            .unwrap()
            .map(|entry| entry.unwrap().path())
            .filter(|path| path.extension().is_some_and(|end| end == "a"))
            .collect();
        found.sort();
        archives.extend(found);
        let system =
            [root.join("lib"), "/usr/lib".into(), "/usr/lib64".into(), "/usr/lib/x86_64-linux-gnu".into()];
        for name in BOOST {
            let file = format!("lib{name}.a");
            archives.extend(system.iter().map(|folder| folder.join(&file)).find(|path| path.is_file()));
        }
        // Las bibliotecas de RDKit dependen unas de otras en círculo. Unidas en
        // un solo archivo, el enlazador no necesita un orden concreto.
        let merged = out.join("libchemuson_rdkit.a");
        let _ = fs::remove_file(&merged);
        let mut script = format!("CREATE {}\n", merged.display());
        for archive in &archives {
            script += &format!("ADDLIB {}\n", archive.display());
        }
        script += "SAVE\nEND\n";
        let mut ar =
            Command::new("ar").arg("-M").stdin(Stdio::piped()).spawn().expect("falta la herramienta `ar`");
        ar.stdin.take().unwrap().write_all(script.as_bytes()).unwrap();
        assert!(ar.wait().unwrap().success(), "no se pudieron unir las bibliotecas de RDKit");
        println!("cargo:rustc-link-search=native={}", out.display());
        println!("cargo:rustc-link-lib=static=chemuson_rdkit");
        // Estática cuando se puede: la del sistema de destino puede ser anterior.
        let shared = Command::new("g++").arg("-print-file-name=libstdc++.a").output().ok();
        let file = shared.map(|answer| PathBuf::from(String::from_utf8_lossy(&answer.stdout).trim()));
        match file.filter(|path| path.is_absolute() && path.is_file()) {
            Some(path) => {
                println!("cargo:rustc-link-search=native={}", path.parent().unwrap().display());
                println!("cargo:rustc-link-lib=static:-bundle=stdc++");
            }
            None => println!("cargo:rustc-link-lib=stdc++"),
        }
    }
}
