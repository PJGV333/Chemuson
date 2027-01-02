//! Las palabras: números, raíces, localizadores y paréntesis.

use std::fmt;

/// Los términos numéricos de P-14.2, hasta 9999.
pub fn number(count: usize) -> String {
    const UNITS: [&str; 10] = ["", "hen", "do", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona"];
    const TENS: [&str; 10] = [
        "",
        "deca",
        "icosa",
        "triaconta",
        "tetraconta",
        "pentaconta",
        "hexaconta",
        "heptaconta",
        "octaconta",
        "nonaconta",
    ];
    match count {
        0 => String::new(),
        1 => "mono".into(),
        2 => "di".into(),
        3..=9 => UNITS[count].into(),
        11 => "undeca".into(),
        21 => "henicosa".into(),
        // Detrás de una vocal, «icosa» pierde la i: docosa, tricosa.
        22..=29 => format!("{}cosa", UNITS[count - 20]),
        10..=99 => format!("{}{}", UNITS[count % 10], TENS[count / 10]),
        // De las unidades a los millares: «henhecta», «dicta», «docosatricta», «kilia» (P-14.2.1.2).
        _ => {
            const HUNDREDS: [&str; 10] = [
                "", "hecta", "dicta", "tricta", "tetracta", "pentacta", "hexacta", "heptacta", "octacta",
                "nonacta",
            ];
            const THOUSANDS: [&str; 10] = [
                "", "kilia", "dilia", "trilia", "tetralia", "pentalia", "hexalia", "heptalia", "octalia",
                "nonalia",
            ];
            let low = match count % 100 {
                one @ 1..=2 => UNITS[one].to_owned(),
                rest => number(rest),
            };
            format!("{low}{}{}", HUNDREDS[count / 100 % 10], THOUSANDS[(count / 1000).min(9)])
        }
    }
}

/// La raíz de un hidrocarburo: `but`, `dodec`.
pub fn root(length: usize) -> String {
    match length {
        1 => "meth".into(),
        2 => "eth".into(),
        3 => "prop".into(),
        4 => "but".into(),
        _ => number(length).trim_end_matches('a').to_owned(),
    }
}

/// `di`, `tri`… para lo sencillo.
pub fn times(count: usize) -> String {
    if count < 2 {
        String::new()
    } else {
        number(count)
    }
}

/// Si `di`, `tri`… delante de este prefijo se leerían como otro número —«tridecilo» es un trece— y
/// hay que encerrarlo: «tri(decilo)».
pub fn misread(text: &str) -> bool {
    ["dec", "undec", "dodec", "tridec", "tetradec", "pentadec", "hexadec", "heptadec", "octadec", "nonadec"]
        .iter()
        .any(|one| text.starts_with(one))
        || text.starts_with("icos")
}

/// Los que con «di» serían un hidruro de dos átomos: «disulfanilo» son dos azufres seguidos, y dos
/// veces uno es «bis(sulfanilo)».
pub fn paired(text: &str) -> bool {
    let whole = ["sulfanyl", "selanyl", "tellanyl", "phosphanyl", "boranyl", "silanyl", "germanyl"];
    whole.contains(&text) || matches!(text, "stannanyl" | "arsanyl" | "diazenyl" | "azanyl")
}

/// `bis`, `tris`, `tetrakis`… para lo que ya lleva algo dentro (P-14.2.3).
pub fn times_complex(count: usize) -> String {
    match count {
        0 | 1 => String::new(),
        2 => "bis".into(),
        3 => "tris".into(),
        _ => format!("{}kis", number(count)),
    }
}

/// Un localizador, en el orden de P-14.3.5: la N va antes que los números, 4 antes que 4a, y sin prima
/// antes que con ella.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Default)]
pub struct Label {
    /// 0 si es de un nitrógeno del sufijo.
    skeletal: bool,
    /// El número del anillo en un conjunto de tres o más, que va delante: «2^{4}» (P-28.3.1).
    ring: usize,
    number: usize,
    letter: String,
    /// Los enlaces que separan a un átomo interior del que le da el número: «3a^1» (P-25.3.3.3).
    inner: usize,
    /// Las primas de la posición: la segunda mitad de un bifenilo.
    primes: usize,
    /// Las de la N, si hay más de una en el mismo sitio.
    own: usize,
}

impl Label {
    pub fn new(number: usize) -> Label {
        Label { skeletal: true, number, ..Label::default() }
    }

    /// La N de una terminación, con la posición a la que pertenece si hay más de una.
    pub fn nitrogen(place: Option<&Label>, own: usize) -> Label {
        Label { skeletal: false, own, ..place.cloned().unwrap_or_default() }
    }

    /// `4a`, `10b`.
    pub fn read(text: &str) -> Label {
        let digits = text.trim_end_matches(|c: char| c.is_ascii_alphabetic());
        Label {
            skeletal: true,
            number: digits.parse().unwrap_or(0),
            letter: text[digits.len()..].to_owned(),
            ..Label::default()
        }
    }

    /// El carbono de fusión número `letters` detrás de ese número: `4b`.
    pub fn fusion(number: usize, letters: usize) -> Label {
        let mut letter = String::new();
        let mut left = letters;
        while left > 0 {
            letter.insert(0, (b'a' + ((left - 1) % 26) as u8) as char);
            left = (left - 1) / 26;
        }
        Label { letter, ..Label::new(number) }
    }

    pub fn inside(&self, bonds: usize) -> Label {
        Label { inner: bonds, ..self.clone() }
    }

    /// Una letra de un grupo que no se numera: la O de un ácido.
    pub fn lettered(letter: &str) -> Label {
        Label { skeletal: true, letter: letter.to_owned(), ..Label::default() }
    }

    /// El mismo localizador en otra copia del progenitor: «4'», «N1'»; una N sin número sigue la cuenta
    /// de las de su grupo: «N,N'», y en una hidracida «N',N'''» (P-16.9).
    /// `own` son las primas que gasta cada copia: «1,1''-(etano-1,2-diil)bis(1'-metilrutenoceno)».
    pub fn repeated(&self, copy: usize, step: usize, own: usize) -> Label {
        let mut out = self.clone();
        if self.is_nitrogen() && self.number == 0 {
            out.own += copy * step.max(1);
        } else {
            out.primes += copy * own;
        }
        out
    }

    /// El mismo en el anillo número `ring` de un conjunto.
    pub fn in_ring(self, ring: usize) -> Label {
        Label { ring, ..self }
    }

    /// Cuántas series de números gasta una copia con este átomo: dos, si lleva prima.
    pub fn series(&self) -> usize {
        if self.ring > 0 {
            1
        } else {
            self.primes + 1
        }
    }

    pub fn primed(self) -> Label {
        self.prime(1)
    }

    pub fn unprimed(mut self) -> Label {
        self.primes = 0;
        self
    }

    pub fn prime(mut self, count: usize) -> Label {
        self.primes += count;
        self
    }

    /// Una N sin decir de qué posición; los demás, igual.
    pub fn without_place(&self) -> Label {
        if self.skeletal {
            self.clone()
        } else {
            Label { ring: 0, number: 0, letter: String::new(), primes: 0, ..self.clone() }
        }
    }

    pub fn is_nitrogen(&self) -> bool {
        !self.skeletal
    }

    /// Si es de un heteroátomo de la terminación, y no de una posición numerada.
    pub fn is_letter(&self) -> bool {
        !self.skeletal || (self.number == 0 && !self.letter.is_empty())
    }

    /// Si detrás de éste va aquél, sin nada en medio.
    pub fn next_is(&self, other: &Label) -> bool {
        self.letter.is_empty()
            && other.letter.is_empty()
            && self.inner + other.inner == 0
            && (self.ring, self.primes) == (other.ring, other.primes)
            && self.number + 1 == other.number
    }

    /// Si es de un carbono de fusión.
    pub fn is_fusion(&self) -> bool {
        self.skeletal && self.number > 0 && (!self.letter.is_empty() || self.inner > 0)
    }

    /// El número, sin letras ni primas.
    pub fn value(&self) -> usize {
        self.number
    }

    pub fn is_one(&self) -> bool {
        self == &Label::new(1)
    }
}

impl fmt::Display for Label {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        if !self.skeletal {
            // La primera prima es de la N, y el número el de su posición: «N'1» (P-62.2.4.1.2).
            write!(f, "N{}", "'".repeat(self.own))?;
        }
        if self.ring > 0 {
            let own = Label { ring: 0, primes: 0, skeletal: true, ..self.clone() };
            return write!(f, "{}^{{{own}}}{}", self.ring, "'".repeat(self.primes));
        }
        if self.number > 0 {
            write!(f, "{}", self.number)?;
        }
        f.write_str(&self.letter)?;
        if self.inner > 0 {
            write!(f, "^{{{}}}", self.inner)?;
        }
        f.write_str(&"'".repeat(self.primes))
    }
}

pub fn listed(labels: &[Label]) -> String {
    labels.iter().map(Label::to_string).collect::<Vec<_>>().join(",")
}

/// Encierra según lo que ya lleva dentro: `( )`, `[ ]`, `{ }` y vuelta a empezar (P-16.5.4).
pub fn enclosed(text: &str, depth: usize) -> String {
    let (open, close) = [('(', ')'), ('[', ']'), ('{', '}')][depth % 3];
    format!("{open}{text}{close}")
}

/// Junta dos trozos: hace falta guion si el segundo empieza por un localizador.
pub fn joined(left: &str, right: &str) -> String {
    let located = right.starts_with(|c: char| c.is_ascii_digit())
        || right.starts_with("N-")
        || right.starts_with("N'")
        || right.starts_with("N,")
        || (right.starts_with('N') && right[1..].starts_with(|c: char| c.is_ascii_digit()))
        || right.starts_with('λ')
        // «4-Metil-s-indaceno».
        || right.starts_with("s-")
        || right.starts_with("as-");
    let dash = !left.is_empty() && !right.is_empty() && located && !left.ends_with('-');
    format!("{left}{}{right}", if dash { "-" } else { "" })
}

/// Pone un sufijo con sus localizadores: la «e» final cae ante vocal, y la «a» del multiplicador ante
/// otra «a» o una «o» (P-16.7.1).
/// Sin la «e» final, aunque detrás se cierre un corchete: «espiro[…piperidin]», «[1,1'-bi(ciclohexan)]».
pub fn without_e(stem: &str) -> String {
    let close =
        if stem.contains("-bi") || stem.contains("spiro[") || stem.contains("-ter") || stem.contains("-qu") {
            ["e]", "e)]"].into_iter().find(|end| stem.ends_with(end))
        } else {
            None
        };
    match close {
        Some(end) => format!("{}{}", &stem[..stem.len() - end.len()], &end[1..]),
        None => stem.strip_suffix('e').unwrap_or(stem).to_owned(),
    }
}

pub fn suffixed(stem: &str, at: Option<&[Label]>, count: usize, word: &str) -> String {
    let mut multiplier = times(count);
    if multiplier.ends_with('a') && word.starts_with(['a', 'o']) {
        multiplier.pop();
    }
    let word = if super::affixes::guarded(word, count) {
        format!("{}({word})", if count > 1 { times_complex(count) } else { String::new() })
    } else {
        format!("{multiplier}{word}")
    };
    // La vocal que cuenta es la del sufijo: el «octa» de «ciclooctano-1,2,3,4,5,6,7,8-octol» multiplica, y no la quita.
    let stem = if count == 1 && word.starts_with(['a', 'e', 'i', 'o', 'u', 'y']) {
        // También dentro del corchete de un espirano: «espiro[indeno-1,4'-piperidin]-3-ol».
        without_e(stem)
    } else {
        stem.to_owned()
    };
    match at {
        Some(labels) => format!("{stem}-{}-{word}", listed(labels)),
        // «Metano-SO-tioperoxol»: los símbolos de los átomos van entre guiones.
        None if word.starts_with(|c: char| c.is_ascii_uppercase()) => format!("{stem}-{word}"),
        None => format!("{stem}{word}"),
    }
}

/// Lo que cuenta para ordenar alfabéticamente (P-14.5): las letras. Ni localizadores, ni signos, ni
/// lo que va en cursiva —el H indicado, `tert`—, ni el símbolo de un isótopo.
pub fn alphabetical(text: &str) -> String {
    let mut symbol = false;
    let letters = text.replace("tert-", "");
    // Los descriptores van en cursiva: la «r» de un centro pseudoasimétrico no ordena.
    let letters = without_descriptors(&letters);
    let counts = letters.chars().filter(|c| {
        let kept = c.is_ascii_lowercase() && !symbol;
        symbol = c.is_ascii_uppercase();
        kept
    });
    counts.collect()
}

/// El texto sin sus «(2R,4E)-».
fn without_descriptors(text: &str) -> String {
    let (mut out, mut rest) = (String::new(), text);
    while let Some(open) = rest.find('(') {
        let Some(close) = rest[open..].find(")-").map(|at| open + at) else { break };
        let inside = &rest[open + 1..close];
        if !inside.contains('(') && !descriptors(&rest[open..close + 2]).is_empty() {
            out.push_str(&rest[..open]);
            rest = &rest[close + 2..];
        } else {
            out.push_str(&rest[..=open]);
            rest = &rest[open + 1..];
        }
    }
    out + rest
}

/// Los descriptores que hay escritos, sin su localizador y en orden: «(2R,4E)-…» son la E y la R.
pub fn descriptors(text: &str) -> Vec<char> {
    let of = |inside: &str| -> Vec<char> {
        // El sitio es un número con su letra y sus primas, o nada: «3a'R», «S», «aR». Sin esto,
        // «(metanosulfonil)-» pasaba por una configuración, y tapaba la que faltaba.
        let letter = |one: &str| {
            // «(32P)» es el fósforo marcado.
            if matches!(one, "32P" | "33P") {
                return false;
            }
            let Some(place) = one.strip_suffix(['R', 'S', 'E', 'Z', 'r', 's', 'M', 'P']) else {
                return false;
            };
            // Un carbono interior lleva además los enlaces que lo separan del contorno: «3a^{1}R».
            let place = match place.split_once("^{") {
                Some((place, rest)) if rest.trim_end_matches('\'').ends_with('}') => place,
                _ => place,
            };
            let after = place.trim_end_matches('\'').trim_start_matches(|c: char| c.is_ascii_digit());
            let numbered = place.starts_with(|c: char| c.is_ascii_digit());
            after.is_empty()
                || (after.len() == 1 && after.starts_with(|c: char| c.is_ascii_lowercase()) && numbered)
        };
        let all: Vec<&str> = inside.split(',').collect();
        if all.iter().all(|one| letter(one)) {
            all.iter().filter_map(|one| one.chars().last()).collect()
        } else {
            Vec::new()
        }
    };
    let blocks = text.split(")-").filter_map(|before| before.rsplit_once('('));
    let mut all: Vec<char> = blocks.flat_map(|(_, inside)| of(inside)).collect();
    all.sort_unstable();
    all
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_numbers_are_those_of_the_rule() {
        for (count, word) in [
            (101, "henhecta"),
            (102, "dohecta"),
            (111, "undecahecta"),
            (122, "docosahecta"),
            (200, "dicta"),
            (363, "trihexacontatricta"),
            (486, "hexaoctacontatetracta"),
            (1000, "kilia"),
        ] {
            assert_eq!(number(count), word);
        }
        let written: Vec<String> = [5, 10, 11, 12, 13, 19, 20, 21, 22, 23, 30, 31, 32, 44, 100, 112]
            .into_iter()
            .map(|n| format!("{}ane", root(n)))
            .collect();
        assert_eq!(
            written.join(" "),
            "pentane decane undecane dodecane tridecane nonadecane icosane henicosane docosane tricosane \
             triacontane hentriacontane dotriacontane tetratetracontane hectane dodecahectane"
        );
        assert_eq!([times(2), times_complex(3), times_complex(4)], ["di", "tris", "tetrakis"]);
    }

    #[test]
    fn the_locants_sort_as_the_rule_says() {
        let mut labels = [
            Label::read("4a"),
            Label::new(4),
            Label::nitrogen(None, 0),
            Label::new(2).primed(),
            Label::new(2),
        ];
        labels.sort();
        assert_eq!(listed(&labels), "N,2,2',4,4a");
    }

    #[test]
    fn vowels_fall_where_they_must() {
        let one = [Label::new(1)];
        assert_eq!(suffixed("butane", Some(&one), 1, "ol"), "butan-1-ol");
        assert_eq!(suffixed("butane", Some(&[Label::new(1), Label::new(4)]), 2, "ol"), "butane-1,4-diol");
        assert_eq!(suffixed("benzene", Some(&one), 4, "ol"), "benzene-1-tetrol");
        assert_eq!(suffixed("ethane", None, 1, "thiol"), "ethanethiol");
        let eight: Vec<Label> = (1..=8).map(Label::new).collect();
        assert_eq!(suffixed("octane", Some(&eight), 8, "ol"), "octane-1,2,3,4,5,6,7,8-octol");
    }

    #[test]
    fn the_descriptors_written_are_read() {
        assert_eq!(descriptors("(2R,3S)-2-amino-3-(methylamino)-[(2E)-but-2-en-1-yl]"), ['E', 'R', 'S']);
        assert_eq!(descriptors("[(S)-methanesulfinyl]benzene"), ['S']);
        assert!(descriptors("2-(propan-2-yl)-3-(4a)-furan-2(3H)-one").is_empty());
        // Un prefijo en minúsculas con una «s» no es una configuración.
        assert_eq!(descriptors("(1R,3a'S)-1-(methanesulfonyl)-2-(phenyls)-x"), ['R', 'S']);
    }

    #[test]
    fn an_isotope_does_not_move_a_prefix() {
        assert_eq!(alphabetical("(81Br)bromo"), "bromo");
        assert_eq!(alphabetical("4-methylphenyl"), "methylphenyl");
    }
}
