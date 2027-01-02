//! Las palabras de los grupos que salen de un ácido, con lo que ocupa el sitio de cada oxígeno dicho
//! por un infijo: la nomenclatura de reemplazo funcional (P-35.2, P-43 y tabla 4.4).
//!
//! No hay una tabla de sufijos: «carboximidotioato», «sulfonohidrazida» o «tioilo» se componen aquí de
//! la familia del ácido, los infijos en orden alfabético y la terminación.

use chemuson_cpe::characteristic::{Doubled, Family, Joined, Swap};

/// Qué se hace del ácido.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Ending {
    Acid,
    Ate,
    Acyl,
    Amide,
    Amido,
    /// «Amidio», «amidilio», «amidilo», «amidilideno».
    Amidium,
    Amidylium,
    Amidyl,
    Amidylidene,
    Hydrazide,
    Hydrazido,
    Aldehyde,
}

/// Las palabras de una terminación: en la cadena que tiene su carbono, fuera de ella, y en el benceno.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Words {
    pub inner: String,
    pub outer: String,
    pub benzene: Option<&'static str>,
}

impl Words {
    pub fn both(word: &str, benzene: Option<&'static str>) -> Words {
        Words { inner: word.into(), outer: word.into(), benzene }
    }
}

pub fn chalcogen(what: Doubled) -> Option<&'static str> {
    Some(match what {
        Doubled::Oxygen => "O",
        Doubled::Sulfur => "S",
        Doubled::Selenium => "Se",
        Doubled::Tellurium => "Te",
        Doubled::Imido | Doubled::Hydrazono => return None,
    })
}

pub fn letter(what: Joined) -> &'static str {
    match what {
        Joined::Oxygen | Joined::Peroxy => "O",
        Joined::Sulfur => "S",
        Joined::Selenium => "Se",
        Joined::Tellurium => "Te",
    }
}

fn double_infix(what: Doubled) -> Option<&'static str> {
    Some(match what {
        Doubled::Oxygen => return None,
        Doubled::Sulfur => "thio",
        Doubled::Selenium => "seleno",
        Doubled::Tellurium => "telluro",
        Doubled::Imido => "imido",
        Doubled::Hydrazono => "hydrazono",
    })
}

fn single_infix(what: Joined) -> Option<&'static str> {
    Some(match what {
        Joined::Oxygen => return None,
        Joined::Peroxy => "peroxo",
        Joined::Sulfur => "thio",
        Joined::Selenium => "seleno",
        Joined::Tellurium => "telluro",
    })
}

/// Los infijos juntos, en orden alfabético y con su multiplicador: «selenotio», «ditio».
pub fn infixes(all: impl Iterator<Item = &'static str>) -> String {
    let mut all: Vec<&str> = all.collect();
    all.sort_unstable();
    let mut out = String::new();
    for (index, one) in all.iter().enumerate() {
        if index > 0 && all[index - 1] == *one {
            continue;
        }
        let count = all.iter().filter(|other| *other == one).count();
        out = close(&out, &format!("{}{one}", super::words::times(count)));
    }
    out
}

/// Los del doble y del sencillo de un carbono, para los ácidos que no tienen esqueleto.
pub fn of(double: Doubled, singles: &[Joined]) -> impl Iterator<Item = &'static str> + use<'_> {
    double_infix(double).into_iter().chain(singles.iter().copied().filter_map(single_infix))
}

/// Une los infijos con lo que sigue: «imido» e «hidrazono» pierden la «o» ante vocal; «tio» no.
pub fn close(infixes: &str, end: &str) -> String {
    let yields = infixes.ends_with("ido") || infixes.ends_with("azono");
    let kept = match infixes.strip_suffix('o') {
        Some(short) if yields && end.starts_with(['a', 'i']) => short,
        // «Carbamotioílo»: dos oes seguidas son una.
        Some(short) if end.starts_with('o') => short,
        _ => infixes,
    };
    format!("{kept}{end}")
}

/// Une una raíz con los infijos: «sulfono» + «tio», pero «sulfon» + «imido».
pub fn open(stem: &str, rest: &str) -> String {
    let vowel = rest.starts_with(['a', 'e', 'i', 'o', 'u']);
    format!("{stem}{}{rest}", if vowel { "" } else { "o" })
}

/// Si hay que decir en cuál de los calcógenos está el ácido o el éster: «S-ácido», «O-metil».
pub fn needs_letter(swap: &Swap) -> bool {
    let own = letter(swap.single);
    swap.single != Joined::Peroxy && swap.doubles().filter_map(chalcogen).any(|other| other != own)
}

/// Las palabras de una terminación para el ácido que dice `swap`.
pub fn words(swap: &Swap, ending: Ending) -> Words {
    // Lo que va en el sitio del «–OH» sólo cuenta mientras está.
    let single = match ending {
        Ending::Acid | Ending::Ate => single_infix(swap.single),
        _ => None,
    };
    let body = infixes(swap.doubles().filter_map(double_infix).chain(single));
    let acid = if needs_letter(swap) { format!("ic {}-acid", letter(swap.single)) } else { "ic acid".into() };
    let end = match ending {
        Ending::Acid => acid.as_str(),
        Ending::Ate => "ate",
        Ending::Acyl => "yl",
        Ending::Amide => "amide",
        Ending::Amido => "amido",
        Ending::Amidium => "amidium",
        Ending::Amidylium => "amidylium",
        Ending::Amidyl => "amidyl",
        Ending::Amidylidene => "amidylidene",
        Ending::Hydrazide => "hydrazide",
        Ending::Hydrazido => "hydrazido",
        Ending::Aldehyde => "al",
    };
    let stem = match swap.family {
        Family::Carboxylic => return carboxylic(&body, ending, end),
        Family::Sulfonic => "sulfon",
        Family::Sulfinic => "sulfin",
        Family::Selenonic => "selenon",
        Family::Seleninic => "selenin",
        Family::Telluronic => "telluron",
        Family::Tellurinic => "tellurin",
    };
    let word = match body.as_str() {
        // «Sulfonohidrazida», pero «sulfonilo».
        "" if end.starts_with('h') => open(stem, end),
        "" => format!("{stem}{end}"),
        _ => open(stem, &close(&body, end)),
    };
    Words::both(&word, None)
}

fn carboxylic(body: &str, ending: Ending, end: &str) -> Words {
    if body.is_empty() {
        let (inner, outer, benzene) = match ending {
            Ending::Acid => ("oic acid", "carboxylic acid", "benzoic acid"),
            Ending::Ate => ("oate", "carboxylate", "benzoate"),
            Ending::Acyl => ("oyl", "carbonyl", "benzoyl"),
            Ending::Amide => ("amide", "carboxamide", "benzamide"),
            Ending::Amido => ("amido", "carboxamido", "benzamido"),
            Ending::Amidium => ("amidium", "carboxamidium", "benzamidium"),
            Ending::Amidylium => ("amidylium", "carboxamidylium", "benzamidylium"),
            Ending::Amidyl => ("amidyl", "carboxamidyl", "benzamidyl"),
            Ending::Amidylidene => ("amidylidene", "carboxamidylidene", "benzamidylidene"),
            Ending::Hydrazide => ("hydrazide", "carbohydrazide", "benzohydrazide"),
            Ending::Hydrazido => ("hydrazido", "carbohydrazido", "benzohydrazido"),
            Ending::Aldehyde => ("al", "carbaldehyde", "benzaldehyde"),
        };
        return Words { inner: inner.into(), outer: outer.into(), benzene: Some(benzene) };
    }
    if ending == Ending::Aldehyde {
        // «Tial» y «carbotialdehído».
        let short = body.strip_suffix('o').unwrap_or(body);
        return Words { inner: format!("{short}al"), outer: format!("carbo{short}aldehyde"), benzene: None };
    }
    let inner = close(body, end);
    let joint = if inner.starts_with('i') { "carbox" } else { "carbo" };
    Words { outer: format!("{joint}{inner}"), inner, benzene: None }
}

/// Las letras de un ácido con los hidrógenos en sitios distintos. El oxígeno se calla si hay otro calcógeno:
/// «HS–CO–OH, carbonotioico S-ácido» (P-65.2.1.2, P-67.1.2.4.1.1).
pub fn acid_letters(acids: &[Joined]) -> String {
    let mut letters: Vec<&str> = acids.iter().map(|one| letter(*one)).collect();
    if letters.iter().any(|one| *one != "O") {
        letters.retain(|one| *one != "O");
    }
    letters.sort_unstable();
    letters.join(",")
}

/// Si repetida o sola pide paréntesis, porque su «di» o su «tio» se leerían de otra manera:
/// «bis(tioico)», «(ditioico)» (P-65.1.5.1).
pub fn guarded(word: &str, count: usize) -> bool {
    // «Etanoditioperoxol», pero «bis(ditioperoxol)».
    if let Some(front) = word.strip_suffix("peroxol") {
        return count > 1 && !front.is_empty();
    }
    if word.ends_with("peroxolate") {
        return count > 1 || word.len() > "peroxolate".len();
    }
    let twice = ["dithio", "diseleno", "ditelluro"].iter().any(|start| word.starts_with(start));
    let once = ["thio", "seleno", "telluro"].iter().any(|start| word.starts_with(start));
    let suffix = !matches!(
        word,
        "thiol" | "selenol" | "tellurol" | "thiolate" | "thione" | "thioamide" | "selenoamide"
    );
    // Los sufijos que ya llevan otro dentro: «bis(olato)», «bis(aminio)», «bis(ilio)» (P-70.3.2).
    let inner = ["ylium", "aminium", "iminium", "diazonium", "amidium", "nitrilium", "aminide", "iminide"];
    let more = ["aminyl", "iminyl", "amidyl", "aminylidene", "amidylidene"];
    let cumulative = inner.iter().chain(&more).any(|end| word.ends_with(end))
        || ["olate", "thiolate", "selenolate", "tellurolate"].contains(&word);
    (suffix && (twice || (once && count > 1))) || (cumulative && count > 1)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Cada palabra de las de la tabla 4.4 y de los ejemplos de P-65 y P-66.
    #[test]
    fn the_words_of_table_4_4_come_out_of_their_parts() {
        let of = |family, double, second, single| Swap { family, double, second, single };
        use {Doubled as D, Ending as E, Family as F, Joined as J};
        let carbon = |double, single| of(F::Carboxylic, double, None, single);
        for (swap, ending, inner, outer) in [
            (carbon(D::Oxygen, J::Peroxy), E::Acid, "peroxoic acid", "carboperoxoic acid"),
            (carbon(D::Sulfur, J::Peroxy), E::Acid, "peroxothioic acid", "carboperoxothioic acid"),
            (carbon(D::Sulfur, J::Oxygen), E::Acid, "thioic O-acid", "carbothioic O-acid"),
            (carbon(D::Oxygen, J::Selenium), E::Acid, "selenoic Se-acid", "carboselenoic Se-acid"),
            (carbon(D::Sulfur, J::Sulfur), E::Acid, "dithioic acid", "carbodithioic acid"),
            (carbon(D::Imido, J::Oxygen), E::Acid, "imidic acid", "carboximidic acid"),
            (carbon(D::Imido, J::Sulfur), E::Acid, "imidothioic acid", "carboximidothioic acid"),
            (carbon(D::Hydrazono, J::Oxygen), E::Acid, "hydrazonic acid", "carbohydrazonic acid"),
            (
                carbon(D::Hydrazono, J::Peroxy),
                E::Acid,
                "hydrazonoperoxoic acid",
                "carbohydrazonoperoxoic acid",
            ),
            (carbon(D::Sulfur, J::Oxygen), E::Amide, "thioamide", "carbothioamide"),
            (carbon(D::Imido, J::Oxygen), E::Amide, "imidamide", "carboximidamide"),
            (carbon(D::Hydrazono, J::Oxygen), E::Amide, "hydrazonamide", "carbohydrazonamide"),
            (carbon(D::Imido, J::Oxygen), E::Hydrazide, "imidohydrazide", "carboximidohydrazide"),
            (carbon(D::Sulfur, J::Oxygen), E::Hydrazide, "thiohydrazide", "carbothiohydrazide"),
            (carbon(D::Sulfur, J::Oxygen), E::Acyl, "thioyl", "carbothioyl"),
            (carbon(D::Imido, J::Oxygen), E::Acyl, "imidoyl", "carboximidoyl"),
            (carbon(D::Sulfur, J::Oxygen), E::Aldehyde, "thial", "carbothialdehyde"),
            (carbon(D::Selenium, J::Oxygen), E::Aldehyde, "selenal", "carboselenaldehyde"),
        ] {
            let words = words(&swap, ending);
            assert_eq!((words.inner.as_str(), words.outer.as_str()), (inner, outer));
        }
        let (o, n) = (D::Oxygen, D::Imido);
        for (swap, ending, word) in [
            (of(F::Sulfonic, o, Some(o), J::Peroxy), E::Acid, "sulfonoperoxoic acid"),
            (of(F::Sulfonic, o, Some(o), J::Sulfur), E::Acid, "sulfonothioic S-acid"),
            (of(F::Sulfonic, o, Some(n), J::Oxygen), E::Acid, "sulfonimidic acid"),
            (of(F::Sulfonic, n, Some(n), J::Oxygen), E::Acid, "sulfonodiimidic acid"),
            (of(F::Sulfonic, o, Some(D::Sulfur), J::Oxygen), E::Amide, "sulfonothioamide"),
            (of(F::Sulfonic, o, Some(o), J::Oxygen), E::Hydrazide, "sulfonohydrazide"),
            (of(F::Sulfinic, n, None, J::Oxygen), E::Amide, "sulfinimidamide"),
            (of(F::Sulfinic, D::Hydrazono, None, J::Oxygen), E::Amide, "sulfinohydrazonamide"),
            (of(F::Selenonic, o, Some(o), J::Oxygen), E::Acyl, "selenonyl"),
        ] {
            assert_eq!(words(&swap, ending).outer, word);
        }
    }
}
