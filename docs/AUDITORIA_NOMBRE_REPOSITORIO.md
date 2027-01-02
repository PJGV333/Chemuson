# Pendiente: auditoría del cambio de nombre del repositorio

El repositorio oficial es <https://github.com/PJGV333/ChemUSON>. Antes se llamaba `Chemuson`. El nombre es la contracción de Química y Universidad de Sonora.

**Estado: pendiente.** Aquí sólo está el inventario. Nada de la lista se ha cambiado todavía.

## Regla desde ahora

Las referencias públicas y la documentación nueva dicen **ChemUSON**. No se renombran por su cuenta crates, módulos, ejecutables, identificadores internos ni formatos de archivo.

## Por revisar

| Parte | Dónde | Qué mirar |
|---|---|---|
| Actualizador | `native/crates/chemuson-desktop/src/updates.rs` y `tests/actualizaciones.rs` | consulta la dirección antigua de la API; comprobar si sigue la redirección y qué pasa con las versiones ya instaladas |
| Publicación | `packaging/release/validate_release_artifacts.py` y las pruebas `tests/test_release_*.py` | compara direcciones de descarga con la antigua |
| Flatpak | `packaging/flatpak/io.github.PJGV333.Chemuson.metainfo.xml`, `packaging/linux/build_flatpak.sh` | enlaces de la ficha. El identificador `io.github.PJGV333.Chemuson` **no** se toca sin una decisión: cambiarlo es otra aplicación para quien ya la tiene |
| Nombres de los paquetes | `.github/workflows/build-preview.yml`, `release.yml`, `packaging/windows/Chemuson.iss` | ejecutables e instaladores `Chemuson-v…`: necesitan decisión |
| Documentación viva | `README.md`, `README.en.md`, `docs/manual_usuario.md`, `docs/MANUAL_USUARIO.md`, `docs/distribution-plan.md`, `docs/release/PREVIEW_BUILDS.md` | enlaces y grafía |
| Registro histórico | `AGENT_REPORT.md`, `openspec/changes/*/validation.md`, notas de versiones publicadas | son evidencia de lo que se hizo: proponer dejarlos como están |

Mientras exista la redirección de GitHub, los enlaces antiguos llevan al sitio nuevo. Se perdería si alguien creara otro repositorio con el nombre anterior.
