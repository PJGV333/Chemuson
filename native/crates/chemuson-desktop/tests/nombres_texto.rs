//! La segunda comprobación de un nombre: la que lee el **texto** que se va a enseñar.
//!
//! La primera compara con la molécula lo que cada trozo declara; si un trozo declara un deuterio y no lo
//! escribe, no se entera. Aquí se estropea a propósito el nombre correcto, de una sola cosa cada vez, y
//! se mira qué se nota. Las proporciones mínimas son las medidas: lo que esta capa no ve está dicho en
//! `docs/cpe/NAMING_VALIDATION.md`.
#![cfg(feature = "rdkit")]

use std::collections::BTreeMap;
use std::sync::Mutex;

use chemuson_chemistry::client::Cancel;
use chemuson_chemistry::naming::{describe, reread, Reading, Status};
use chemuson_chemistry::{formats, worker, Service};

fn service() -> Service {
    Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()])
}

/// `(qué se cambió, nombre estropeado)`.
type Spoiled = (&'static str, String);

fn letter(c: Option<char>) -> bool {
    c.is_some_and(|c| c.is_ascii_lowercase())
}

/// Cambia la primera aparición de `old` que no siga a una letra, si la hay.
fn first(name: &str, old: &str, new: &str, what: &'static str, out: &mut Vec<Spoiled>) {
    let found = name.match_indices(old).find(|(at, _)| !letter(name[..*at].chars().last()));
    if let Some((at, _)) = found {
        out.push((what, format!("{}{new}{}", &name[..at], &name[at + old.len()..])));
    }
}

/// Dónde acaba el paréntesis que empieza en `from`.
fn closing(name: &str, from: usize) -> usize {
    from + name[from..].find(')').expect("se cierra")
}

fn spoil(name: &str) -> Vec<Spoiled> {
    let mut out = Vec::new();
    let simple =
        ["methyl", "chloro", "bromo", "fluoro", "hydroxy", "methoxy", "nitro", "amino", "ethyl", "oxo"];
    for one in simple {
        // «…-2-metil…»: sin el sustituyente, con su localizador o sin él.
        if let Some((at, _)) = name.match_indices(one).find(|(at, _)| !letter(name[..*at].chars().last())) {
            let rest = &name[at + one.len()..];
            let front = name[..at].trim_end_matches(|c: char| c.is_ascii_digit() || c == '-' || c == ',');
            if letter(rest.chars().next()) {
                out.push(("un sustituyente menos", format!("{front}{rest}")));
            }
            // «2-metil» → «3-metil».
            let digits = name[..at].strip_suffix('-').map(|text| {
                let from = text
                    .rfind(|c: char| !c.is_ascii_digit())
                    .map_or(0, |at| at + text[at..].chars().next().map_or(0, char::len_utf8));
                (from, &text[from..])
            });
            if let Some((from, number)) =
                digits.and_then(|(from, text)| Some((from, text.parse::<usize>().ok()?)))
            {
                let more = format!("{}{}{}", &name[..from], number + 1, &name[at - 1..]);
                out.push(("otro localizador de prefijo", more));
            }
        }
        for (old, new) in [("di", "tri"), ("tri", "tetra"), ("tetra", "tri")] {
            first(name, &format!("{old}{one}"), &format!("{new}{one}"), "otro multiplicador", &mut out);
        }
    }
    for (old, new) in [("bis(", "tris("), ("tris(", "bis("), ("bis[", "tris["), ("bis{", "tris{")] {
        if let Some((front, rest)) = name.split_once(old) {
            out.push(("otro multiplicador", format!("{front}{new}{rest}")));
        }
    }
    for suffix in ["ol", "one", "amine", "thiol", "carboxylic acid", "en", "yn"] {
        let place = format!("-{suffix}");
        let found =
            name.match_indices(&place).find(|(at, _)| !letter(name[at + place.len()..].chars().next()));
        let Some((at, _)) = found else { continue };
        let from = name[..at]
            .rfind(|c: char| !c.is_ascii_digit())
            .map_or(0, |at| at + name[at..].chars().next().map_or(0, char::len_utf8));
        if let Ok(number) = name[from..at].parse::<usize>() {
            out.push((
                "otro localizador de sufijo",
                format!("{}{}{}", &name[..from], number + 1, &name[at..]),
            ));
        }
    }
    // Configuraciones: «(2R,3S)-», «(E)-».
    let config = |inside: &str| {
        !inside.is_empty()
            && inside
                .split(',')
                .all(|one| one.ends_with(['R', 'S', 'E', 'Z', 'r', 's']) && !one.contains('H'))
    };
    for (at, _) in name.match_indices('(') {
        let end = closing(name, at);
        let inside = &name[at + 1..end];
        if config(inside) && name[end + 1..].starts_with('-') {
            out.push(("sin una configuración", format!("{}{}", &name[..at], &name[end + 2..])));
            for (old, new, what) in [
                ('R', 'S', "R por S"),
                ('S', 'R', "R por S"),
                ('E', 'Z', "E por Z"),
                ('Z', 'E', "E por Z"),
                ('R', 'r', "R por r"),
                ('S', 's', "R por r"),
            ] {
                if let Some(place) = inside.rfind(old) {
                    let place = at + 1 + place;
                    out.push((what, format!("{}{new}{}", &name[..place], &name[place + 1..])));
                }
            }
            break;
        }
    }
    // Isótopos: «(2-13C)», «(2H3)».
    for (at, _) in name.match_indices('(') {
        let end = closing(name, at);
        let inside = &name[at + 1..end];
        let last = inside.rsplit('-').next().unwrap_or(inside);
        let mass = last.find(|c: char| c.is_ascii_uppercase()).filter(|at| *at > 0);
        let known = ["13C", "14C", "15N", "18O", "2H", "3H"].iter().any(|one| last.starts_with(one));
        if mass.is_some() && known && !(inside.ends_with('H') && !inside.contains('-')) {
            out.push(("sin un isótopo", format!("{}{}", &name[..at], &name[end + 1..])));
            let heavier = last.replacen("13C", "14C", 1).replacen("2H", "3H", 1);
            if heavier != last {
                let from = end - last.len();
                out.push(("otro isótopo", format!("{}{heavier}{}", &name[..from], &name[end..])));
            }
            break;
        }
    }
    for (old, new) in [
        ("ylium", "ium"),
        ("azanium", "azane"),
        ("-ium", "-ylium"),
        ("-ide", "-uide"),
        ("olate", "ol"),
        ("aminium", "amine"),
    ] {
        if name.ends_with(old) {
            out.push(("otra carga", format!("{}{new}", &name[..name.len() - old.len()])));
            break;
        }
    }
    for (old, new) in [("hydroxy", "sulfanyl"), ("-one", "-thione"), ("-ol", "-thiol"), ("chloro", "bromo")] {
        first(name, old, new, "otro grupo", &mut out);
    }
    // «N-metil» → «2-metil», «N'-metil» → «N-metil».
    let free = |at: usize| !name[..at].ends_with(|c: char| c.is_ascii_alphanumeric());
    if let Some((at, _)) = name.match_indices("N-").find(|(at, _)| free(*at)) {
        out.push(("otro localizador N", format!("{}2{}", &name[..at], &name[at + 1..])));
    }
    if let Some((at, _)) = name.match_indices("N'-").find(|(at, _)| free(*at)) {
        out.push(("sin una prima", format!("{}N{}", &name[..at], &name[at + 2..])));
    }
    // «(4-clorofenil)» → «4-clorofenil», o «(4-cloro)fenil».
    if let Some((front, rest)) = name.split_once('(') {
        let inside = rest.split(')').next().unwrap_or_default();
        let compound = inside.contains('-') && inside.ends_with("yl") && !inside.contains(['(', '[', ',']);
        if compound && inside.starts_with(|c: char| c.is_ascii_digit()) {
            let after = &rest[inside.len() + 1..];
            out.push(("sin sus paréntesis", format!("{front}{inside}{after}")));
            if let Some(short) = inside.strip_suffix("phenyl") {
                out.push(("el paréntesis corrido", format!("{front}({short})phenyl{after}")));
            }
        }
    }
    for (old, new) in [
        ("1,3-thiazol", "1,2-thiazol"),
        ("1,2-oxazol", "1,3-oxazol"),
        ("1,3-oxazol", "1,2-oxazol"),
        ("1,3,5-triazin", "1,2,4-triazin"),
        ("1,4-dioxan", "1,3-dioxan"),
        ("1-benzofuran", "2-benzofuran"),
    ] {
        if name.contains(old) {
            out.push(("otro sitio del heteroátomo", name.replacen(old, new, 1)));
        }
    }
    // «Acetato de metilo» → «metil … ácido acético».
    if let Some(front) = name.strip_suffix("oate").filter(|front| front.contains("yl ")) {
        out.push(("un éster como ácido", format!("{front}oic acid")));
    }
    out.retain(|(_, text)| text != name);
    out
}

#[test]
fn a_spoiled_name_does_not_read_back() {
    let rows: Vec<(&str, &str)> = include_str!("datos/nombres.tsv")
        .lines()
        .filter(|line| !line.starts_with('#'))
        .filter_map(|line| line.split_once('\t')?.1.split_once('\t'))
        .collect();
    // Por cambio: cuántos se probaron y cuántos se notaron.
    let seen: Mutex<BTreeMap<&'static str, (usize, usize)>> = Mutex::default();
    let plain: Mutex<(usize, usize)> = Mutex::default();
    let wrong: Mutex<Vec<String>> = Mutex::default();
    std::thread::scope(|scope| {
        for part in rows.chunks(rows.len().div_ceil(6)) {
            let (seen, plain, wrong) = (&seen, &plain, &wrong);
            scope.spawn(move || {
                let service = service();
                let none = Cancel::default();
                for (smiles, _) in part {
                    let graph = formats::from_smiles(&service, smiles).expect("se lee");
                    let report = describe(&service, &graph, &none).expect("el motor contestó");
                    if report.status != Status::Complete {
                        wrong
                            .lock()
                            .expect("sin pánicos")
                            .push(format!("{smiles}: {}", report.why.as_deref().unwrap_or_default()));
                    }
                    let (Some(name), Some(reading)) = (report.name, report.reading) else { continue };
                    let known = matches!(reading, Reading::Agrees { .. });
                    {
                        let mut plain = plain.lock().expect("sin pánicos");
                        *plain = (plain.0 + 1, plain.1 + usize::from(known));
                    }
                    for (what, text) in spoil(&name.text) {
                        let answer = reread(&service, &graph, &text, &none).expect("contestó");
                        let Some((reading, misplaced)) = answer else { continue };
                        // Que no sepa leerlo no es notarlo: eso también pasa con nombres correctos.
                        let noticed = matches!(reading, Reading::Differs(_)) || !misplaced.is_empty();
                        let garbled = known && matches!(reading, Reading::Unread(_));
                        let mut seen = seen.lock().expect("sin pánicos");
                        let count = seen.entry(what).or_default();
                        *count = (count.0 + 1, count.1 + usize::from(noticed || garbled));
                        if std::env::var_os("CHEMUSON_MUTACIONES").is_some() && !(noticed || garbled) {
                            println!("{what}\t{}\t{text}", name.text);
                        }
                    }
                }
            });
        }
    });
    let wrong = wrong.into_inner().expect("sin pánicos");
    assert!(wrong.is_empty(), "no se dan por completos: {wrong:#?}");
    let (names, read) = plain.into_inner().expect("sin pánicos");
    println!("nombres {names}, releídos {read}");
    let seen = seen.into_inner().expect("sin pánicos");
    for (what, (tried, noticed)) in &seen {
        println!("{what}: {noticed} de {tried}");
    }
    assert!(read * 100 >= names * 85, "{read} de {names}");
    for (what, percent) in LEAST {
        let (tried, noticed) = seen.get(what).copied().unwrap_or_default();
        assert!(tried > 0, "no se probó «{what}»");
        assert!(noticed * 100 >= tried * percent, "{what}: {noticed} de {tried}");
    }
}

/// Lo que se ha de notar, en tanto por ciento.
const LEAST: [(&str, usize); 18] = [
    ("un sustituyente menos", 99),
    ("otro localizador de prefijo", 96),
    ("otro localizador de sufijo", 96),
    ("otro multiplicador", 97),
    ("sin una configuración", 100),
    ("R por S", 100),
    ("E por Z", 100),
    ("R por r", 100),
    ("sin un isótopo", 100),
    ("otro isótopo", 100),
    ("otra carga", 97),
    ("otro grupo", 100),
    ("otro localizador N", 94),
    ("sin una prima", 38),
    ("sin sus paréntesis", 84),
    ("el paréntesis corrido", 100),
    ("otro sitio del heteroátomo", 90),
    ("un éster como ácido", 100),
];
