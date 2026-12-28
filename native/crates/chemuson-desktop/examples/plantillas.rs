//! `plantillas <carpeta>`
//!
//! Dibuja cada plantilla incluida con el motor de verdad, una por archivo,
//! para poder mirarlas todas y ver cuáles están mal trazadas.

fn main() {
    let folder = std::path::PathBuf::from(std::env::args().nth(1).expect("hace falta la carpeta de salida"));
    std::fs::create_dir_all(&folder).expect("la carpeta");
    let mut count = 0;
    for (index, template) in chemuson_desktop::templates::included().iter().enumerate() {
        let document = template.fragment.document();
        let scene = chemuson_render::build(document);
        let Some(bounds) = scene.bounds() else { continue };
        let scale = 3.0;
        let margin = 16.0;
        let area = bounds.grown(margin);
        let Some(pixmap) = chemuson_render::png::image(&scene, area, scale, None) else { continue };
        let bytes = chemuson_render::png::encode(&pixmap, scale).expect("png");
        let clean: String =
            template.name.chars().map(|c| if c.is_alphanumeric() { c } else { '-' }).collect();
        let path = folder.join(format!("{index:02}-{}-{clean}.png", template.category));
        std::fs::write(&path, bytes).expect("escribir");
        count += 1;
    }
    println!("{count} plantillas en {}", folder.display());
}
