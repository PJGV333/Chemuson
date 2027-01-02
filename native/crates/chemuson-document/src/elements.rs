//! Tablas de elementos y valencias de `chemuson.core.model`.

/// Símbolos ordenados por número atómico (el índice 0 es el hidrógeno).
pub const SYMBOLS: [&str; 118] = [
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K",
    "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr",
    "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe",
    "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu",
    "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra",
    "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db",
    "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
];

pub fn atomic_number(symbol: &str) -> Option<i32> {
    SYMBOLS.iter().position(|s| *s == symbol).map(|i| i as i32 + 1)
}

pub fn is_element(symbol: &str) -> bool {
    atomic_number(symbol).is_some()
}

/// Elementos que completan su valencia con hidrógenos implícitos.
pub fn completes_with_hydrogen(symbol: &str) -> bool {
    matches!(symbol, "B" | "C" | "N" | "O" | "Si" | "P" | "S")
}

/// Los halógenos. Dibujados solos y sin estado, no dicen si son el hidrácido,
/// el haluro o el radical, y ChemUSON no lo decide por su cuenta.
pub fn is_halogen(symbol: &str) -> bool {
    matches!(symbol, "F" | "Cl" | "Br" | "I" | "At" | "Ts")
}

fn has_unlimited_valence(symbol: &str) -> bool {
    // Metales d y f hasta el Lr; Al, Ga, In, Sn, Tl, Pb y Bi quedan fuera.
    atomic_number(symbol).is_some_and(|z| matches!(z, 21..=30 | 39..=48 | 57..=71 | 72..=80 | 89..=103))
}

/// Valencias permitidas de un elemento con una carga formal.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Valences {
    /// Elemento sin regla conocida: no se valida ni recibe hidrógenos.
    Unknown,
    /// Centros metálicos y de coordinación.
    Unlimited,
    /// Valencias admitidas en orden creciente.
    Allowed(&'static [i32]),
}

pub fn valences(symbol: &str, charge: i32) -> Valences {
    if has_unlimited_valence(symbol) {
        return Valences::Unlimited;
    }
    match (symbol, charge) {
        // Un tiolato es S⁻ y un fosfanodiuro P²⁻, sin hidrógeno: tienen la capa del cloro. El resto de
        // valencias se admiten, pero no se completan. La edición de Python prefería 2 y 3, y ponía SH⁻.
        ("P", -2) => return Valences::Allowed(&[1, 3, 5]),
        ("S", -1) => return Valences::Allowed(&[1, 2, 3, 5, 6, 7]),
        _ => {}
    }
    // La tabla de Python acaba en Lr: los transactínidos no tienen regla.
    let Some(z) = atomic_number(symbol).filter(|z| *z <= 103) else {
        return Valences::Unknown;
    };
    let allowed: &[i32] = match z - charge {
        1 | 3 | 9 | 11 | 19 => &[1],
        // Capa cerrada: los gases nobles y los aniones isoelectrónicos con
        // ellos, como el bromuro (36) o el yoduro (54), no comparten nada.
        2 | 10 | 18 | 36 | 86 => &[0],
        4 | 12 | 20 => &[2],
        5 | 13 => &[3],
        6 | 14 => &[4],
        7 | 15 | 33 | 51 => &[3, 5],
        8 => &[2],
        16 | 34 | 52 => &[2, 4, 6],
        17 | 35 | 53 => &[1, 3, 5, 7],
        54 => &[0, 2, 4, 6, 8],
        iso if iso <= 0 => return Valences::Unknown,
        _ => match symbol {
            "H" | "F" | "Cl" | "Br" | "I" => &[1],
            "C" => &[4],
            "N" | "P" => &[3],
            "O" | "S" => &[2],
            _ => return Valences::Unknown,
        },
    };
    Valences::Allowed(allowed)
}

/// Etiquetas sencillas que equivalen a un átomo con hidrógenos asignados.
pub fn hydrogen_group(label: &str) -> Option<(&'static str, i32)> {
    let label = label.trim();
    let find = |text: &str| match text {
        "NH2" | "H2N" => Some(("N", 2)),
        "NH" | "HN" => Some(("N", 1)),
        "OH" | "HO" => Some(("O", 1)),
        "SH" | "HS" => Some(("S", 1)),
        _ => None,
    };
    // El rodeo por mayúsculas es para aceptar «oh» o «nh2» escritos a la
    // ligera, pero no puede comerse un elemento de verdad: el holmio (Ho) se
    // leía como hidroxilo, el hasio (Hs) como tiol y el nihonio (Nh) como
    // amina. Un símbolo de elemento escrito tal cual es ese elemento.
    find(label).or_else(|| {
        if is_element(label) {
            return None;
        }
        find(&label.to_uppercase())
    })
}

#[cfg(test)]
mod tests {
    #[test]
    fn an_element_is_never_read_as_a_group() {
        // El holmio no es un hidroxilo, el hasio no es un tiol y el nihonio
        // no es una amina, por mucho que se parezcan al escribirlos en
        // mayúsculas.
        for symbol in ["Ho", "Hs", "Nh", "No", "Os", "Sh"] {
            if super::is_element(symbol) {
                assert_eq!(super::hydrogen_group(symbol), None, "{symbol}");
            }
        }
        // Y las etiquetas de grupo siguen funcionando, escritas de cualquier
        // manera, porque no son símbolos de elemento.
        assert_eq!(super::hydrogen_group("OH"), Some(("O", 1)));
        assert_eq!(super::hydrogen_group("oh"), Some(("O", 1)));
        assert_eq!(super::hydrogen_group("nh2"), Some(("N", 2)));
        assert_eq!(super::hydrogen_group("H2N"), Some(("N", 2)));
    }
}
