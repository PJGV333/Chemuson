# Trabajo pendiente

## Sin verificar
- **Windows.** No se ha compilado ni ejecutado. `test.yml` tiene un trabajo que lo haría, sin lanzar.
- **Equipo mínimo** (i3-3220, 4 GB). No se usan instrucciones especiales, pero no se ha medido.
- **AppImage y Flatpak con la extensión.** Sí se ha probado el ejecutable que AppImage envuelve.
- **Pegado real en Office, LibreOffice o Inkscape.** Se ha validado el SVG y su conversión con
  LibreOffice sin ventana, que no es lo mismo que pegar.

## Para publicar con Rust
Los flujos `release.yml` y `build-preview.yml` no se han tocado: hoy producirían paquetes sin la
extensión, que funcionan con Python. Para incluirla, antes de PyInstaller:
1. `python -m pip install "maturin>=1.9,<2"` y `maturin build` como en [build-native.md](build-native.md);
2. instalar la extensión y exportar `CHEMUSON_REQUIRE_NATIVE=1`;
3. tras construir, `CHEMUSON_BACKEND=rust Chemuson --backend-diagnostics informe.json`.

Flatpak necesita además las dependencias de Cargo como fuentes, porque compila sin red.

## Siguientes mejoras, por beneficio
1. **Pegar e insertar muchos átomos** (1,8 s con 500). Cada enlace nuevo rehace etiquetas y repasa
   vecinos. No basta con agruparlo: cambia la posición de algunos H. Hay que fijar antes esa regla.
2. **Etiquetas**: guardar los contornos de texto de Qt, hoy recalculados.
3. **PNG**: el dibujo y la copia de memoria ya cuestan tanto como la compresión.
4. **EMF** para aplicaciones de Windows que no aceptan SVG. LibreOffice lo genera a partir de
   nuestro SVG, así que es viable; no está implementado.

## Defectos conocidos, anteriores a la campaña
1. Girar una selección con flechas crea dos pasos de deshacer.
2. No se leen moléculas de más de 999 átomos o enlaces (MOL V3000). Se avisa.
3. RDKit escribe «bond already exists» en la consola al buscar plantillas de nombres.
4. La posición de una etiqueta puede variar 0,008 px según a qué escala se dibujó antes.
5. Clean 2D convierte algunos hexágonos en anillos irregulares (mentol, morfina). El resultado es
   idéntico en R0, Python y Rust; corregirlo es un cambio de criterio de dibujo, no de backend.
