# Validación

Todo en local, en Linux x86_64. Nada de esto lo ha ejecutado GitHub. Resultados y tabla de idas y vueltas: [campaña N.4.2](../../../docs/cpe/CAMPAIGN_N4_2.md).

| Parte | Comprobado | Sin comprobar |
|---|---|---|
| A. Canal | un Flatpak aislado instala y verifica los dos canales con el árbol corregido, y recupera una instalación con la dirección vieja | la dirección pública, hasta que se suba `gh-pages` |
| B. Lectura | 10 933 estructuras por seis caminos, 25 documentos reales, 28 pruebas de la CLI | Windows; ficheros de otros programas que no sean RDKit |
| C. Citación | esquema oficial 1.2.0 y cffconvert | cómo lo enseña GitHub: lo lee de `main` |
| D. Pages | dos publicaciones a la vez, versiones congeladas y ensayo con el canal real de 13 917 archivos | los flujos en GitHub |
| E. Ejemplos | compilación y clippy sin el aviso | — |
| G. Aviso | canales `stable` y `beta`, de usuario y de sistema, con tres nombres de remoto: detectar, corregir y actualizar conservando la aplicación instalada. En un espacio aislado, contra una copia local del canal | la petición de contraseña de una instalación de sistema real |

Base: `a7857e23`. Línea base de las pruebas: 754 de Rust en N.4.1.
