//! Windows: los formatos se calculan al copiar, fuera del hilo de la interfaz.

use std::time::{Duration, Instant};

use clipboard_win::{formats, options, raw, Clipboard};

use crate::{is_text, Content, Offer};

/// Nombre con el que cada formato se conoce en Windows.
fn registered(mime: &str) -> Option<&str> {
    Some(match mime {
        "image/png" => "PNG",
        "image/svg+xml" => "image/svg+xml",
        "chemical/x-mdl-molfile" => "MDLCT",
        "chemical/x-cdx" => "ChemDraw Interchange Format",
        "text/html" => return None,
        other => other,
    })
}

fn open(limit: Duration) -> Result<Clipboard, String> {
    let deadline = Instant::now() + limit;
    loop {
        // Otra aplicación puede tenerlo abierto un instante.
        match Clipboard::new() {
            Ok(clipboard) => return Ok(clipboard),
            Err(error) if Instant::now() >= deadline => return Err(error.to_string()),
            Err(_) => std::thread::sleep(Duration::from_millis(15)),
        }
    }
}

pub fn serial() -> u32 {
    raw::seq_num().map_or(0, |n| n.get())
}

pub fn copy(offer: &Offer) -> Result<(), String> {
    // Se calcula todo antes de abrir: mientras está abierto nadie más puede usarlo.
    let ready: Vec<(&str, &[u8])> = offer.formats.iter().filter_map(|f| Some((f.mime, f.data()?))).collect();
    let _clipboard = open(Duration::from_secs(2))?;
    raw::empty().map_err(|e| e.to_string())?;
    let mut errors = Vec::new();
    for (mime, data) in ready {
        let result = match mime {
            "image/x-emf" => raw::EnhMetafileInput::new(data)
                .and_then(|emf| raw::set_enh_metafile_with(emf, options::NoClear)),
            "text/html" => match formats::Html::new() {
                Some(html) => {
                    raw::set_html_with(html.code(), &String::from_utf8_lossy(data), options::NoClear)
                }
                None => continue,
            },
            _ if is_text(mime) => raw::set_string_with(&String::from_utf8_lossy(data), options::NoClear),
            "chemical/x-mdl-molfile" => match raw::register_format("MDLCT") {
                Some(format) => raw::set_without_clear(format.get(), &crate::pack_lines(data)),
                None => continue,
            },
            _ => match registered(mime).and_then(raw::register_format) {
                Some(format) => raw::set_without_clear(format.get(), data),
                None => continue,
            },
        };
        if let Err(error) = result {
            errors.push(format!("{mime}: {error}"));
        }
    }
    if errors.is_empty() {
        Ok(())
    } else {
        Err(errors.join("; "))
    }
}

pub fn read(wanted: &[&str], limit: Duration) -> Result<Option<Content>, String> {
    let _clipboard = open(limit)?;
    for mime in wanted {
        let mut data = Vec::new();
        let found = match *mime {
            "text/html" => formats::Html::new().is_some_and(|h| raw::get_html(h.code(), &mut data).is_ok()),
            _ if is_text(mime) => raw::get_string(&mut data).is_ok(),
            _ => registered(mime)
                .and_then(raw::register_format)
                .is_some_and(|f| raw::is_format_avail(f.get()) && raw::get_vec(f.get(), &mut data).is_ok()),
        };
        if found && *mime == "chemical/x-mdl-molfile" {
            data = crate::unpack_lines(&data);
        }
        if found && !data.is_empty() {
            return Ok(Some(Content { mime: (*mime).to_owned(), data }));
        }
    }
    Ok(None)
}
