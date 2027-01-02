# Auditoría del cambio de nombre: ChemUSON

El nombre oficial es **ChemUSON** (Química + Universidad de Sonora) y el repositorio, <https://github.com/PJGV333/ChemUSON>. Antes se llamaba `Chemuson`.

**Estado: hecha el 1 de enero de 2027 (campaña N.4.1)**, salvo lo que necesita publicar algo. Se comprueba con `native/packaging/comprobaciones/nombre.sh`.

## Lo que el cambio de nombre rompió

**El canal de Flatpak.** GitHub Pages sí distingue mayúsculas y no redirige: `https://pjgv333.github.io/Chemuson/…` contesta 404. Ahí apuntan el remoto de quien ya instaló desde
el canal y los `.flatpakref` publicados, también el que se sirve hoy en la dirección nueva. Comprobado con un Flatpak aislado: con la dirección vieja, el remoto no carga; cambiándola
con `flatpak remote-modify --url=…` vuelve a ver la aplicación. Está explicado en [la guía de Linux](linux-distribution.md).

**Reparado en N.4.2, pendiente de subir.** La rama local `gh-pages` tiene un commit que corrige siete archivos de texto: los dos `.flatpakref`, los dos `.flatpakrepo`, la configuración de
los dos repositorios y el índice. No cambia ningún objeto, resumen ni firma, así que no hace falta una versión nueva. Con ese árbol servido en local, un Flatpak aislado instala y verifica los
dos canales. Lo que no arregla:

- **las instalaciones hechas**: necesitan la orden de la guía, una vez. Las que vienen de un `.flatpak` suelto llaman al remoto `chemuson-origin`;
- **los adjuntos de las versiones publicadas**, que llevan la dirección anterior y no se tocan;
- **la página del proyecto que enseña Flatpak**: va dentro del resumen firmado y se corrige sola con la próxima publicación;
- **`main`**: su flujo toma la dirección del nombre del repositorio, así que no volvería a escribir la vieja, pero sus validadores aún esperan `Chemuson` y pararían la publicación. Hay tres
  parches ensayados sobre una copia en las evidencias de N.4.2.

Una copia del canal en `/Chemuson/`, desde un repositorio `PJGV333.github.io` que hoy no existe, arreglaría también las instalaciones hechas. No está probado: lo decide la persona responsable.

**La siguiente publicación.** El flujo toma el nombre de `GITHUB_REPOSITORY`, que ya es `ChemUSON`, y el validador exigía `Chemuson` en los metadatos de actualización del AppImage: habría
rechazado la entrega. Corregido junto con los valores por omisión de los guiones.

## Lo que sigue funcionando

- **La API y las descargas de GitHub no distinguen mayúsculas.** La dirección antigua contesta directamente, sin redirección, y nadie puede crear otro repositorio que sólo cambie en eso.
- **La edición en Python ya instalada** (0.3.0-beta.4, con su código publicado) lee la respuesta actual, elige el archivo de su sistema y encontraría una 0.4.0-beta.2, tanto si los archivos se
  llaman `Chemuson-v…` como `ChemUSON-v…`.
- **Los AppImage** buscan `Chemuson-v*…zsync` en el repositorio: por eso los archivos de las publicaciones **conservan ese nombre**. Cambiarlo dejaría a los instalados sin actualización incremental.

## Lo que fallaba sin tener que ver con el nombre

La edición nativa no anunciaba un prelanzamiento posterior: con la 0.4.0-beta.1 instalada, la 0.4.0-beta.2 le parecía igual; y como preguntaba por «la última», que en GitHub no incluye prelanzamientos, tampoco la habría
visto. Ahora consulta la lista, compara como SemVer y ofrece pruebas sólo a quien ya usa una.

## Qué se cambió y qué no

| Parte | Decisión |
|---|---|
| README (español e inglés), manuales, guías, arquitectura, módulos | grafía y enlaces al día |
| Ficha de Flatpak, guiones de empaquetado, validadores de publicación y sus pruebas | enlaces y nombre del repositorio al día |
| Actualizador nativo | dirección nueva y comparación corregida |
| Ventanas, menús, «Acerca de», accesos directos, instalador de Windows | ya decían ChemUSON |
| Metadatos de Cargo, `chemuson`, `chemuson-cli`, crates y módulos | identificadores: no cambian. Cargo no declara dirección del repositorio |
| `io.github.PJGV333.Chemuson`, `Chemuson.exe`, `ChemusonMainMutex`, `{autopf}\Chemuson`, `~/.config/Chemuson` | identificadores y rutas de instalaciones existentes: **no** se tocan |
| Campo `"application": "Chemuson"` de los `.cmsn` y de la procedencia | formato: no cambia |
| Edición en Python (`src/`) | histórica: pregunta por la dirección antigua, que funciona |
| `AGENT_REPORT.md`, OpenSpec, notas de versiones, pruebas de aceptación, campañas CPE | evidencia: se dejan como se escribieron |
| macOS | no hay paquete publicado ni nada que revisar |
| Archivo de citación | [`CITATION.cff`](../CITATION.cff), desde N.4.2 |
