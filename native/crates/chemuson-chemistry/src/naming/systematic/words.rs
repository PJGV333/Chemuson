//! Las palabras: números, raíces, localizadores y paréntesis.

use std::fmt;

/// Los términos numéricos de P-14.2, hasta donde llega el tope de átomos.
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
        _ => format!("{}hecta", number(count - 100)),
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

/// Si `di`, `tri`… delante de este prefijo se leerían como otro número: «tridecilo» es un trece.
pub fn misread(text: &str) -> bool {
    // Y «diselanilo» son dos selenios seguidos, no dos veces uno.
    let paired = ["sulfanyl", "selanyl", "phosphanyl", "boranyl", "silanyl", "germanyl", "stannanyl"];
    text.starts_with("dec") || text.starts_with("icos") || paired.contains(&text)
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
    number: usize,
    letter: String,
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
            primes: 0,
            own: 0,
        }
    }

    pub fn primed(mut self) -> Label {
        self.primes += 1;
        self
    }

    /// Una N sin decir de qué posición; los demás, igual.
    pub fn without_place(&self) -> Label {
        if self.skeletal {
            self.clone()
        } else {
            Label { number: 0, letter: String::new(), primes: 0, ..self.clone() }
        }
    }

    pub fn is_nitrogen(&self) -> bool {
        !self.skeletal
    }

    /// Si detrás de éste va aquél, sin nada en medio.
    pub fn next_is(&self, other: &Label) -> bool {
        self.letter.is_empty() && other.letter.is_empty() && self.number + 1 == other.number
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
        if self.number > 0 {
            write!(f, "{}", self.number)?;
        }
        f.write_str(&self.letter)?;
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
        || right.starts_with('λ');
    let dash = !left.is_empty() && !right.is_empty() && located && !left.ends_with('-');
    format!("{left}{}{right}", if dash { "-" } else { "" })
}

/// Pone un sufijo con sus localizadores: la «e» final cae ante vocal, y la «a» del multiplicador ante
/// otra «a» o una «o» (P-16.7.1).
pub fn suffixed(stem: &str, at: Option<&[Label]>, count: usize, word: &str) -> String {
    let mut multiplier = times(count);
    if multiplier.ends_with('a') && word.starts_with(['a', 'o']) {
        multiplier.pop();
    }
    let word = format!("{multiplier}{word}");
    let stem = if word.starts_with(['a', 'e', 'i', 'o', 'u', 'y']) {
        stem.strip_suffix('e').unwrap_or(stem)
    } else {
        stem
    };
    match at {
        Some(labels) => format!("{stem}-{}-{word}", listed(labels)),
        None => format!("{stem}{word}"),
    }
}

/// Lo que cuenta para ordenar alfabéticamente (P-14.5): las letras. Ni localizadores, ni signos, ni
/// lo que va en cursiva —el H indicado, `tert`—, ni el símbolo de un isótopo.
pub fn alphabetical(text: &str) -> String {
    let mut symbol = false;
    let letters = text.replace("tert-", "");
    let counts = letters.chars().filter(|c| {
        let kept = c.is_ascii_lowercase() && !symbol;
        symbol = c.is_ascii_uppercase();
        kept
    });
    counts.collect()
}

/// Cuántos descriptores hay escritos: «(2R,4E)-…» son dos.
pub fn descriptors(text: &str) -> usize {
    let of = |inside: &str| {
        let letter = |one: &str| {
            let place = one.trim_end_matches(['R', 'S', 'E', 'Z', 'r', 's', 'M', 'P', 'a', 'p']);
            one.contains(['R', 'S', 'E', 'Z', 'r', 's', 'M', 'P'])
                && place.chars().all(|c| c.is_ascii_digit() || c.is_ascii_lowercase() || c == '\'')
        };
        let all: Vec<&str> = inside.split(',').collect();
        if all.iter().all(|one| letter(one)) {
            all.len()
        } else {
            0
        }
    };
    text.split(")-").filter_map(|before| before.rsplit_once('(')).map(|(_, inside)| of(inside)).sum()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_numbers_are_those_of_the_rule() {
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
    }

    #[test]
    fn the_descriptors_written_are_counted() {
        assert_eq!(descriptors("(2R,3S)-2-amino-3-(methylamino)-[(2E)-but-2-en-1-yl]"), 3);
        assert_eq!(descriptors("[(S)-methanesulfinyl]benzene"), 1);
        assert_eq!(descriptors("2-(propan-2-yl)-3-(4a)-furan-2(3H)-one"), 0);
    }

    #[test]
    fn an_isotope_does_not_move_a_prefix() {
        assert_eq!(alphabetical("(81Br)bromo"), "bromo");
        assert_eq!(alphabetical("4-methylphenyl"), "methylphenyl");
    }
}
