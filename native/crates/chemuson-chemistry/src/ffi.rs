//! Frontera con el servicio en C++. Todo el `unsafe` del crate está aquí.

#![allow(unsafe_code)]

use std::ffi::{c_char, c_void, CStr};

type Event = extern "C" fn(*mut c_void, *const c_char, usize);

extern "C" {
    fn chemuson_rdkit_request(
        data: *const c_char,
        length: usize,
        event: Event,
        context: *mut c_void,
    ) -> *mut c_char;
    fn chemuson_rdkit_free(text: *mut c_char);
}

extern "C" fn forward(context: *mut c_void, text: *const c_char, length: usize) {
    // SAFETY: `context` es la referencia que pasa `request`, viva durante la
    // llamada; `text` señala `length` bytes que el servicio mantiene mientras
    // dura este aviso.
    let (emit, bytes) = unsafe {
        (&mut *context.cast::<&mut dyn FnMut(&str)>(), std::slice::from_raw_parts(text.cast::<u8>(), length))
    };
    // Un pánico no puede atravesar C++: se pierde el aviso, no el proceso.
    let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| emit(&String::from_utf8_lossy(bytes))));
}

/// Atiende una petición JSON en este proceso. Un fallo nativo lo terminaría:
/// la aplicación usa [`crate::Service`], que lo ejecuta aparte.
pub fn request(text: &str, mut emit: &mut dyn FnMut(&str)) -> Option<String> {
    // SAFETY: el servicio sólo lee `text` durante la llamada, no deja escapar
    // excepciones y devuelve nulo o un texto terminado en cero que es nuestro
    // hasta liberarlo con su propia función.
    unsafe {
        let answer = chemuson_rdkit_request(
            text.as_ptr().cast(),
            text.len(),
            forward,
            std::ptr::from_mut(&mut emit).cast(),
        );
        if answer.is_null() {
            return None;
        }
        let copy = CStr::from_ptr(answer).to_string_lossy().into_owned();
        chemuson_rdkit_free(answer);
        Some(copy)
    }
}
