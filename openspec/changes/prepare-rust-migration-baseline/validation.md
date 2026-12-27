# Validation — prepare-rust-migration-baseline

Todo es local, en el equipo de `baseline.md`. No se ha ejecutado GitHub Actions. Código de
`src/` validado: `10a33d4c`. Pruebas: `efd4a3d0`.

## Suite
| Comprobación | Resultado |
|---|---|
| Suite completa, **un proceso por archivo** (280), RDKit aislado | 3.540 pasan, 84 omitidas, 0 fallan |
| Suite completa en **seis procesos**, unos 47 archivos cada uno | 3.540 pasan, 84 omitidas, 0 abortos |
| Suite completa en **un solo proceso**, RDKit directo | 3.614 pasan, 10 omitidas, 0 fallan (18 min) |
| Arquitectura | 283 pasan |
| Manifiesto de CI | 3.624 ID, idéntico a la colección (+63/−0) |
| Ruff focal, `compileall src tests tools packaging`, `git diff --check` | Correctos |
| OpenSpec en modo estricto | Válido |

## Matriz científica
60 archivos por combinación, con las 38 identidades en todos los formatos y operaciones.

| RDKit | Directo | Aislado |
|---|---|---|
| 2026.03.6 | 1.175 pasan | 1.105 pasan, 70 omitidas |
| 2026.09.1 | 1.175 pasan | 1.105 pasan, 70 omitidas |
| 2026.09.3 | 1.175 pasan | 1.105 pasan, 70 omitidas |

## Omisiones
De las 84 del modo aislado, 74 comprueban RDKit dentro del proceso y **pasan en modo directo**. Quedan
diez, todas anteriores a esta fase:
- Cinco casos de `test_chemname_acceptance.py`: el proceso auxiliar rechaza la entrada.
- Tres de Clean 2D: RDKit ya no genera el dibujo defectuoso que se quería corregir.
- Una necesita Open Babel y otra, un escritorio con OpenGL.

## R0.1 — Empaquetado
La prueba buscaba una línea literal que otro cambio había reescrito; el paquete no tenía defecto.
Once pruebas nuevas ejecutan el spec. Quitar las plantillas o los iconos las hace fallar.
PyInstaller 6.22.3 construye el ejecutable final (322 MiB) y pasan sus validadores de iconos, RDKit,
ChemName y flujo de geometría.

## R0.2 — Perfil de CI
El perfil histórico y su prueba suponían que ningún archivo cambiaría de nombre ni se añadiría. Se
conservan los datos medidos y se añaden 25 archivos con medida local declarada.
**Riesgo abierto:** ocho grupos de unos 302 s estimados, con 300 s de límite, y Actions fue unas 2,1
veces más lento que este equipo. Lo más probable es que el workflow agote el tiempo. No se cambió:
hace falta decidir entre más grupos o un perfil nuevo.

## R0.3 — Bloqueo del asistente
| Prueba | Antes | Después |
|---|---|---|
| Bloqueos en 200 procesos, 48 a la vez | 12 | 0 |
| Salir de la aplicación con un cálculo en marcha: 60 antes y 120 después | 11 bloqueos y 8 violaciones de segmento | 0 |
| Destruir la ventana con los seis hilos activos | Aborta | Correcto |
| Cerrar una pestaña con un análisis activo | Aborta | Correcto |

La causa se confirmó con `gdb`. Hay nueve escenarios deterministas en
`tests/test_worker_thread_lifetime.py`.

## R0.4 — CML
Once de las pruebas de paridad fallan con el código anterior, que se quedaba con la última
declaración. Hay 27 pruebas nuevas.

## Interferencias entre archivos
La primera ejecución agrupada abortó, igual que el código original. `conftest.py` pedía destruir las
ventanas entre pruebas, pero la orden no llegaba a ejecutarse. Corregido sin tocar aserciones.

## Correcciones durante la validación
- La regla de hilos fallaba al exportar SMILES sin ventana dueña. Lo detectó la suite; corregido.
- `test_startup_success_order` incorpora el paso nuevo de destruir la ventana.

## No comprobado
- Escritorio real, lector de pantalla y pegado en otros programas.
- Smoke gráfico del paquete (no hay Xvfb), AppImage, Flatpak y Windows.
- Python 3.11, que usa CI, y GitHub Actions.
- Compilación de una extensión PyO3.
