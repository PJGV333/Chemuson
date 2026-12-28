//! Lo que ChemUSON ofrece al portapapeles y en qué orden.
#![cfg(feature = "rdkit")]

use std::sync::Arc;

use chemuson_chemistry::{worker, Service};
use chemuson_document::{Atom, Bond, Document, Fragment, Selection};

fn service() -> Service {
    Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()])
}

/// Un trozo de molécula cualquiera, con un heteroátomo para que el dibujo
/// tenga rótulo y la imagen no sea sólo líneas.
fn piece() -> Arc<Fragment> {
    let mut d = Document::new();
    let a = d.add_atom(Atom::new("C", 0.0, 0.0));
    let b = d.add_atom(Atom::new("C", 34.6, 20.0));
    let c = d.add_atom(Atom::new("O", 69.2, 0.0));
    d.add_bond(Bond::new(a, b));
    let mut double = Bond::new(b, c);
    double.order = 2;
    d.add_bond(double);
    let all = Selection { atoms: d.graph().atoms().map(|atom| atom.id).collect(), ..Default::default() };
    Arc::new(Fragment::capture(&d, &all).expect("se pudo copiar"))
}

#[test]
fn the_offer_keeps_the_order_that_works() {
    // El propietario comprobó a mano que con este orden LibreOffice Writer y
    // ONLYOFFICE reciben el dibujo como imagen. Cambiarlo es arriesgar lo
    // que funciona, así que el orden está escrito aquí.
    let offer = chemuson_desktop::clipboard::offer(piece(), Some(service()));
    let mimes: Vec<&str> = offer.formats.iter().map(|format| format.mime).collect();
    assert_eq!(
        mimes,
        [
            "application/x-chemuson-fragment+json",
            "chemical/x-mdl-molfile",
            "image/svg+xml",
            "image/png",
            "image/x-emf",
        ]
    );
    for format in &offer.formats {
        let data = format.data().unwrap_or_default();
        assert!(!data.is_empty(), "{} salió vacío", format.mime);
    }
}

#[test]
fn copying_as_one_image_offers_that_image_and_nothing_else() {
    // Para los programas que eligen mal entre los formatos ofrecidos: si sólo
    // hay uno, no tienen nada que elegir.
    let cases = [
        ("image/png", "png", &b"\x89PNG"[..]),
        ("image/svg+xml", "svg", &b"<?xm"[..]),
        ("image/x-emf", "emf", &[0x01, 0x00, 0x00, 0x00][..]),
    ];
    for (mime, format, signature) in cases {
        let offer = chemuson_desktop::clipboard::image_offer(&piece(), mime, format);
        assert_eq!(offer.formats.len(), 1, "{mime} no viene solo");
        let data = offer.formats[0].data().expect("la imagen").to_vec();
        assert!(data.len() > 100, "{mime} salió de {} bytes", data.len());
        let head = &data[..signature.len().min(data.len())];
        assert_eq!(head, signature, "{mime} no empieza como debe");
    }
}
