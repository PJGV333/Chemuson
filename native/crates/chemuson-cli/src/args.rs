//! Lectura de los argumentos. Sin biblioteca de por medio: las órdenes son
//! pocas y las opciones, todas de la forma `--nombre valor`.

use std::collections::BTreeMap;

pub struct Args {
    pub order: String,
    values: BTreeMap<String, String>,
    flags: Vec<String>,
}

pub enum Trouble {
    /// `--algo` que esta orden no conoce.
    Unknown(String),
    /// `--entrada` sin nada detrás.
    Missing(String),
}

impl Trouble {
    pub fn message(&self) -> String {
        match self {
            Trouble::Unknown(name) => format!("No conozco la opción «{name}»."),
            Trouble::Missing(name) => format!("A «{name}» le falta su valor."),
        }
    }
}

/// Opciones sin valor, que se escriben solas. `--strict` sólo lo mira
/// `export`, pero se lee aquí para que no se confunda con un `--nombre
/// valor` al que le falta el valor.
const GENERAL: [&str; 7] =
    ["--force", "--pretty", "--quiet", "--strict", "--explain-cip", "--adduct", "--explain"];

impl Args {
    pub fn read(mut raw: impl Iterator<Item = String>) -> Result<Args, Trouble> {
        let order = raw.next().unwrap_or_default();
        let mut values = BTreeMap::new();
        let mut flags = Vec::new();
        while let Some(item) = raw.next() {
            if GENERAL.contains(&item.as_str()) {
                flags.push(item);
            } else if item.starts_with("--") {
                let value = raw.next().ok_or_else(|| Trouble::Missing(item.clone()))?;
                values.insert(item, value);
            } else {
                return Err(Trouble::Unknown(item));
            }
        }
        Ok(Args { order, values, flags })
    }

    pub fn text(&self, name: &str) -> Option<&str> {
        self.values.get(name).map(String::as_str)
    }

    pub fn has(&self, name: &str) -> bool {
        self.flags.iter().any(|flag| flag == name)
    }

    /// Avisa de una opción escrita que esta orden no usa: callarse sería
    /// dejar que alguien crea que hizo algo que no hizo.
    pub fn only(&self, known: &[&str]) -> Result<(), Trouble> {
        match self.values.keys().find(|name| !known.contains(&name.as_str())) {
            Some(name) => Err(Trouble::Unknown(name.clone())),
            None => Ok(()),
        }
    }
}
