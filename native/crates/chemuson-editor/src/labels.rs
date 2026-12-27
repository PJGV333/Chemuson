//! Etiquetas escritas por el usuario: elementos, isótopos y abreviaturas.

use chemuson_document::elements::{hydrogen_group, is_element};
use chemuson_document::Atom;

/// Abreviaturas que ChemUSON sabe convertir en estructura.
pub const GROUPS: [&str; 60] = [
    "Me", "CH3", "Et", "C2H5", "nPr", "iPr", "nBu", "iBu", "tBu", "Cy", "Ph", "Bn", "CH2OH", "CF3", "CN",
    "CHO", "COOH", "CO2H", "CO2Me", "CO2Et", "CONH2", "Ac", "Bz", "Boc", "Cbz", "Bpin", "NO2", "NH2", "NHMe",
    "NMe2", "NHAc", "NHBoc", "N3", "OH", "OMe", "MeO", "OCH3", "CH3O", "OEt", "EtO", "OtBu", "OPh", "OBn",
    "OAc", "OMs", "OTs", "OTf", "OTMS", "OTBS", "SH", "SO3H", "Ms", "Ts", "Tf", "TMS", "TBS", "TIPS", "MOM",
    "PMB", "R",
];

pub const COMMON_ELEMENTS: [&str; 12] = ["C", "N", "O", "S", "P", "F", "Cl", "Br", "I", "H", "B", "Si"];

/// Interpreta lo escrito; `None` si contiene signos que no caben en una etiqueta.
pub fn normalize(text: &str) -> Option<String> {
    let text = text.trim();
    if text.is_empty() || !text.chars().all(|c| c.is_ascii_alphanumeric() || "+-()_^=*'".contains(c)) {
        return None;
    }
    if let Some(group) = GROUPS.iter().find(|g| g.eq_ignore_ascii_case(text)) {
        return Some((*group).to_owned());
    }
    let element = capitalized(text);
    if text.len() <= 2 && is_element(&element) && (text == element || text == text.to_lowercase()) {
        return Some(element);
    }
    Some(text.to_owned())
}

fn capitalized(text: &str) -> String {
    let mut chars = text.chars();
    chars
        .next()
        .map(|c| c.to_ascii_uppercase().to_string() + &chars.as_str().to_ascii_lowercase())
        .unwrap_or_default()
}

/// Isótopo escrito delante del símbolo: «13C», «2H» o «D».
fn isotope(text: &str) -> Option<(i32, String)> {
    match text {
        "D" => return Some((2, "H".into())),
        "T" => return Some((3, "H".into())),
        _ => {}
    }
    let digits = text.chars().take_while(char::is_ascii_digit).count();
    let element = capitalized(&text[digits..]);
    let mass: i32 = text[..digits].parse().ok()?;
    (is_element(&element) && (1..=300).contains(&mass)).then_some((mass, element))
}

/// Carga escrita al final: «N+», «O-», «Ca2+», «NH4+».
fn charge(text: &str) -> Option<(String, i32)> {
    let sign = match text.chars().last()? {
        '+' => 1,
        '-' => -1,
        _ => return None,
    };
    let body = text.trim_end_matches(['+', '-']);
    let signs = (text.len() - body.len()) as i32;
    if body.is_empty() {
        return None;
    }
    let digits = body.chars().rev().take_while(char::is_ascii_digit).count();
    let (name, number) = body.split_at(body.len() - digits);
    if digits > 0 && signs == 1 && is_element(&capitalized(name)) {
        return Some((capitalized(name), sign * number.parse::<i32>().ok()?));
    }
    Some((body.to_owned(), sign * signs))
}

/// Pone en el átomo lo que dice la etiqueta.
pub fn assign(atom: &mut Atom, label: &str) {
    let mut text = label.trim().to_owned();
    if let Some((body, value)) = charge(&text) {
        if is_element(&capitalized(&body)) || hydrogen_group(&body).is_some() || isotope(&body).is_some() {
            text = body;
            atom.charge = value;
        }
    }
    if let Some((mass, element)) = isotope(&text) {
        atom.isotope = Some(mass);
        text = element;
    }
    let text = normalize(&text).unwrap_or(text);
    if let Some((element, hydrogens)) = hydrogen_group(&text) {
        atom.element = element.into();
        atom.group_h_cap = Some(hydrogens);
        atom.no_implicit = true;
    } else {
        atom.element = text;
    }
}

/// Texto con el que se edita la etiqueta de un átomo.
pub fn editable(atom: &Atom) -> String {
    let mut text = match (&*atom.element, atom.group_h_cap) {
        ("N", Some(2)) => "NH2".to_owned(),
        ("N", Some(1)) => "NH".to_owned(),
        ("O", Some(1)) => "OH".to_owned(),
        ("S", Some(1)) => "SH".to_owned(),
        _ => atom.element.clone(),
    };
    if let Some(mass) = atom.isotope {
        text = format!("{mass}{text}");
    }
    match atom.charge {
        0 => {}
        1 => text.push('+'),
        -1 => text.push('-'),
        charge => {
            text += &format!("{}{}", charge.abs(), if charge > 0 { '+' } else { '-' });
        }
    }
    text
}

/// Símbolos de una abreviatura por los que puede unirse al resto.
pub fn attachment_choices(label: &str) -> Vec<String> {
    let chars: Vec<char> = label.chars().collect();
    let mut found: Vec<String> = Vec::new();
    let mut i = 0;
    while i < chars.len() {
        let one = chars[i].to_string();
        let two: String = chars[i..chars.len().min(i + 2)].iter().collect();
        let symbol =
            if two.len() == 2 && is_element(&two) { Some(two) } else { Some(one).filter(|s| is_element(s)) };
        i += symbol.as_ref().map_or(1, String::len);
        if let Some(symbol) = symbol {
            if !found.contains(&symbol) {
                found.push(symbol);
            }
        }
    }
    found
}
