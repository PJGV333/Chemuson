//! Nombre a estructura: primero lo que el programa ya sabe, luego PubChem.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::time::Duration;

use crate::net::{self, Trouble};

/// Nombres habituales, en español e inglés, resueltos sin red.
pub const KNOWN: &[(&str, &str)] = &[
    ("agua", "O"),
    ("water", "O"),
    ("metano", "C"),
    ("methane", "C"),
    ("etano", "CC"),
    ("ethane", "CC"),
    ("propano", "CCC"),
    ("propane", "CCC"),
    ("butano", "CCCC"),
    ("butane", "CCCC"),
    ("etanol", "CCO"),
    ("ethanol", "CCO"),
    ("alcohol etilico", "CCO"),
    ("metanol", "CO"),
    ("methanol", "CO"),
    ("acetona", "CC(=O)C"),
    ("acetone", "CC(=O)C"),
    ("propanona", "CC(=O)C"),
    ("acetaldehido", "CC=O"),
    ("formaldehido", "C=O"),
    ("acido formico", "OC=O"),
    ("acido acetico", "CC(=O)O"),
    ("acetic acid", "CC(=O)O"),
    ("acido benzoico", "OC(=O)c1ccccc1"),
    ("benzoic acid", "OC(=O)c1ccccc1"),
    ("benceno", "c1ccccc1"),
    ("benzene", "c1ccccc1"),
    ("tolueno", "Cc1ccccc1"),
    ("toluene", "Cc1ccccc1"),
    ("fenol", "Oc1ccccc1"),
    ("phenol", "Oc1ccccc1"),
    ("anilina", "Nc1ccccc1"),
    ("aniline", "Nc1ccccc1"),
    ("naftaleno", "c1ccc2ccccc2c1"),
    ("naphthalene", "c1ccc2ccccc2c1"),
    ("piridina", "c1ccncc1"),
    ("pyridine", "c1ccncc1"),
    ("cafeina", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
    ("caffeine", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
    ("aspirina", "CC(=O)Oc1ccccc1C(=O)O"),
    ("aspirin", "CC(=O)Oc1ccccc1C(=O)O"),
    ("acido acetilsalicilico", "CC(=O)Oc1ccccc1C(=O)O"),
    ("paracetamol", "CC(=O)Nc1ccc(O)cc1"),
    ("acetaminofen", "CC(=O)Nc1ccc(O)cc1"),
    ("ibuprofeno", "CC(C)Cc1ccc(cc1)C(C)C(=O)O"),
    ("ibuprofen", "CC(C)Cc1ccc(cc1)C(C)C(=O)O"),
    ("glucosa", "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O"),
    ("glucose", "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O"),
    ("sacarosa", "OC[C@H]1O[C@@](CO)(O[C@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)[C@@H](O)[C@@H]1O"),
    ("glicina", "NCC(=O)O"),
    ("glycine", "NCC(=O)O"),
    ("alanina", "C[C@@H](N)C(=O)O"),
    ("alanine", "C[C@@H](N)C(=O)O"),
    ("urea", "NC(=O)N"),
    ("amoniaco", "N"),
    ("ammonia", "N"),
    ("dioxido de carbono", "O=C=O"),
    ("carbon dioxide", "O=C=O"),
    ("acido sulfurico", "OS(=O)(=O)O"),
    ("sulfuric acid", "OS(=O)(=O)O"),
    ("acido nitrico", "O[N+](=O)[O-]"),
    ("cloroformo", "ClC(Cl)Cl"),
    ("chloroform", "ClC(Cl)Cl"),
    ("diclorometano", "ClCCl"),
    ("acetonitrilo", "CC#N"),
    ("dimetilsulfoxido", "CS(C)=O"),
    ("eter dietilico", "CCOCC"),
    ("acetato de etilo", "CCOC(C)=O"),
    ("ethyl acetate", "CCOC(C)=O"),
    ("colesterol", "C[C@H](CCCC(C)C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C"),
    ("cholesterol", "C[C@H](CCCC(C)C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C"),
    ("nicotina", "CN1CCC[C@H]1c1cccnc1"),
    ("nicotine", "CN1CCC[C@H]1c1cccnc1"),
    ("vainillina", "COc1cc(C=O)ccc1O"),
    ("vanillin", "COc1cc(C=O)ccc1O"),
];

/// De dónde salió una estructura.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Source {
    /// La lista que lleva el programa.
    Known,
    /// Guardado de una consulta anterior.
    Cache,
    PubChem,
}

impl Source {
    pub fn name(self) -> &'static str {
        match self {
            Source::Known => "lista interna",
            Source::Cache => "consulta anterior guardada",
            Source::PubChem => "PubChem",
        }
    }
}

#[derive(Clone, Debug)]
pub struct Found {
    pub smiles: String,
    /// Nombre con el que lo conoce la fuente.
    pub name: String,
    pub source: Source,
}

/// Nombres que la gente escribe de otra manera.
fn plain(name: &str) -> String {
    let mut text = String::new();
    for c in name.trim().to_lowercase().chars() {
        text.push(match c {
            'á' => 'a',
            'é' => 'e',
            'í' => 'i',
            'ó' => 'o',
            'ú' | 'ü' => 'u',
            other => other,
        });
    }
    text.split_whitespace().collect::<Vec<_>>().join(" ")
}

/// Consultas guardadas, para no repetir una visita a la red.
#[derive(Default)]
pub struct Cache {
    path: Option<PathBuf>,
    entries: BTreeMap<String, (String, String)>,
}

impl Cache {
    pub fn at(folder: &Path) -> Cache {
        let path = folder.join("nombres.json");
        let mut entries = BTreeMap::new();
        if let Ok(text) = std::fs::read_to_string(&path) {
            if let Ok(serde_json::Value::Object(map)) = serde_json::from_str(&text) {
                for (key, value) in map {
                    let smiles = value["smiles"].as_str().unwrap_or_default().to_owned();
                    let name = value["nombre"].as_str().unwrap_or_default().to_owned();
                    if !smiles.is_empty() {
                        entries.insert(key, (smiles, name));
                    }
                }
            }
        }
        Cache { path: Some(path), entries }
    }

    fn keep(&mut self, key: &str, found: &Found) {
        self.entries.insert(key.to_owned(), (found.smiles.clone(), found.name.clone()));
        let Some(path) = &self.path else { return };
        let map: serde_json::Map<String, serde_json::Value> = self
            .entries
            .iter()
            .map(|(key, (smiles, name))| (key.clone(), serde_json::json!({"smiles": smiles, "nombre": name})))
            .collect();
        let text = serde_json::to_string_pretty(&map).unwrap_or_default();
        if let Some(folder) = path.parent() {
            let _ = std::fs::create_dir_all(folder);
        }
        let _ = std::fs::write(path, text);
    }
}

const LONGEST: usize = 160;
const MOST_BYTES: usize = 256 * 1024;

/// Busca un nombre. Con `online`, y sólo entonces, puede salir a la red:
/// se envía el nombre y nada más.
pub fn find(
    name: &str,
    online: bool,
    cache: &mut Cache,
    server: &str,
    timeout: Duration,
) -> Result<Found, String> {
    let key = plain(name);
    if key.is_empty() {
        return Err("Escribe el nombre de un compuesto.".to_owned());
    }
    if key.len() > LONGEST {
        return Err("Ese nombre es demasiado largo.".to_owned());
    }
    if let Some((_, smiles)) = KNOWN.iter().find(|(known, _)| *known == key) {
        return Ok(Found {
            smiles: (*smiles).to_owned(),
            name: name.trim().to_owned(),
            source: Source::Known,
        });
    }
    if let Some((smiles, found)) = cache.entries.get(&key) {
        let name = if found.is_empty() { name.trim().to_owned() } else { found.clone() };
        return Ok(Found { smiles: smiles.clone(), name, source: Source::Cache });
    }
    if !online {
        return Err(format!(
            "«{}» no está en la lista interna. Permite la consulta a PubChem para buscarlo.",
            name.trim()
        ));
    }
    let found = ask_pubchem(&key, server, timeout)?;
    cache.keep(&key, &found);
    Ok(found)
}

/// Codifica el nombre para que viaje dentro de la dirección.
fn encoded(name: &str) -> String {
    let mut text = String::new();
    for byte in name.as_bytes() {
        match byte {
            b'A'..=b'Z' | b'a'..=b'z' | b'0'..=b'9' | b'-' | b'_' | b'.' | b'~' => {
                text.push(char::from(*byte))
            }
            other => text.push_str(&format!("%{other:02X}")),
        }
    }
    text
}

pub const PUBCHEM: &str = "https://pubchem.ncbi.nlm.nih.gov/rest/pug";

fn ask_pubchem(name: &str, server: &str, timeout: Duration) -> Result<Found, String> {
    let url = format!(
        "{server}/compound/name/{}/property/SMILES,IsomericSMILES,ConnectivitySMILES,IUPACName/JSON",
        encoded(name)
    );
    let answer = net::send(&url, &[("Accept", "application/json")], None, timeout, MOST_BYTES)
        .map_err(|trouble| trouble.message())?;
    if answer.status == 404 {
        return Err(format!("PubChem no conoce «{name}»."));
    }
    if answer.status >= 300 {
        return Err(Trouble::Status(answer.status, String::new()).message());
    }
    let body: serde_json::Value = serde_json::from_slice(&answer.body)
        .map_err(|_| "PubChem contestó algo que no se entendió.".to_owned())?;
    let first = &body["PropertyTable"]["Properties"][0];
    let smiles = ["SMILES", "IsomericSMILES", "ConnectivitySMILES", "CanonicalSMILES"]
        .iter()
        .find_map(|key| first[*key].as_str())
        .map(str::trim)
        .filter(|smiles| !smiles.is_empty())
        .ok_or_else(|| format!("PubChem no dio una estructura para «{name}»."))?;
    let found = first["IUPACName"].as_str().unwrap_or(name).trim();
    Ok(Found {
        smiles: smiles.to_owned(),
        name: if found.is_empty() { name.to_owned() } else { found.to_owned() },
        source: Source::PubChem,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn known_names_need_no_network() {
        let mut cache = Cache::default();
        let found = find("Ácido  Acético", false, &mut cache, "https://no.se.usa", Duration::ZERO).unwrap();
        assert_eq!(found.smiles, "CC(=O)O");
        assert_eq!(found.source, Source::Known);
        let error = find("tetrandrina", false, &mut cache, "https://no.se.usa", Duration::ZERO).unwrap_err();
        assert!(error.contains("PubChem"), "{error}");
    }

    #[test]
    fn the_name_travels_encoded() {
        assert_eq!(encoded("ácido acético"), "%C3%A1cido%20ac%C3%A9tico");
        assert_eq!(encoded("2-methyl-1,3-butadiene"), "2-methyl-1%2C3-butadiene");
    }
}
