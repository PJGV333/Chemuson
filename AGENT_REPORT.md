# AGENT_REPORT — cierre de higiene del repositorio

## Alcance y decisiones

- Rama `maintenance/repository-hygiene-closure`, creada desde `origin/main`
  `1db4f63b52af79247745b3a8a220fb728348218c`, publicada mediante push normal.
- `origin/main` permanece en el mismo SHA. No se hizo merge, force-push,
  rebase, cherry-pick, `git gc --prune` ni reescritura de historia.
- OpenSpec: `openspec/changes/repository-hygiene-closure-2026-10-03/`;
  checklist completo. Memoria y decisiones en
  [`docs/history/CAMPAIGNS.md`](docs/history/CAMPAIGNS.md), política en
  [`docs/history/REPOSITORY_POLICY.md`](docs/history/REPOSITORY_POLICY.md) y
  métricas/refs/prune en
  [`docs/history/REPOSITORY_CLEANUP_2026-10-03.md`](docs/history/REPOSITORY_CLEANUP_2026-10-03.md).

## Cambios

- Se retiraron `src/sys`, `src/repro_v2.png`, dos parches sueltos ya históricos,
  124 outputs orbitales bajo `tests/archive`, prototipo UI ejecutable y
  capturas/generadores intermedios, scripts F7 one-shot y cuatro informes
  redundantes. OpenSpec Markdown/specs, tests y fixtures vigentes, cinco
  capturas UI finales, tres capturas KDE/Wayland, siete evidencias F7 selectas
  y el `theme.py` normativo se conservan.
- Se corrigieron enlaces absolutos `file://` del manual, se acortaron las
  fichas UI/known issues y comentarios de tema que apuntaban a prototipos
  retirados. Ningún archivo test de código ni módulo `src/chemuson/clean2d/`
  fue modificado; tampoco se cambiaron química, geometría, serialización o
  versión.
- Los previews orbitales ahora escriben fuera del árbol por defecto. El
  `render_orbital_family_preview.py` pasó smoke; el `orbital_fit_report.py`
  falla por un bug ya existente (`PiBondingParams.ring` inexistente en
  `_family_metric_strings`), dejando salidas parciales solo en temp. Se
  documenta y no se arregla fuera de alcance.
- Se borraron 23 ramas remotas y tres locales solo tras verificar SHA y
  ancestro de `origin/main`; quedaron intactas ocho ramas únicas/activas,
  incluida `gh-pages` y ambas Clean2D. Inventario final: 10 remotas reales,
  cuatro locales.

## Verificación

- `python -m compileall src tests tools packaging`: PASS.
- `pytest --collect-only -q`: 1816.
- `pytest -q tests/architecture`: 269 passed.
- UI dirigida: 299 passed.
- `pytest -q`: 1760 passed, 55 skipped, 1 fallo de baseline persistente:
  `tests/test_compchem3d_dock.py::test_compchem_controller_generates_async_with_fake_backend`.
  Fue el único fallo en baseline y en ambos full runs del cierre; no se cambió.
- Ruff scoped `F401,F811,F821,E722,E741`: un F401 histórico en el test
  Clean2D `tests/test_clean2d_para_disubstituted_aromatic_layout_v1.py`; no se
  toca fuera de alcance.
- `openspec validate --all --strict`: 43 passed, 0 failed.
- Smoke Qt offscreen 100%/HiDPI 200%: PASS (temas claro/oscuro, 1440×900,
  980×600, DPR 2, tabs, rail/flyout, SidePanel, paleta y onboarding).
- `git diff --check`: PASS; escaneo de 350 Markdown: cero links relativos
  rotos. `git status --short`: limpio después del commit/push final.

Una primera invocación del smoke Qt olvidó `PYTHONPATH=src`; se repitió con
`PYTHONPATH` y `XDG_CONFIG_HOME` temporales y pasó, sin tocar preferencias del
usuario. Un primer `diff --check` encontró tres espacios finales en el baseline
OpenSpec; se corrigieron antes del push.

## Integridad final

Los tamaños, el alcance exacto de archivos, SHAs previos/posteriores y la
estimación de compactación histórica están en el reporte enlazado arriba. Los
objetos Flatpak activos publicados por `gh-pages` se preservan. No se inició
otra fase de producto.

## Continuación ChemUSON — Phase 4.5/5 (2026-10-07)

- Rama `ai/molecular-assistant-foundation`, base `6d4fca961cc7695ed01d78ae8f0a1ad769388384`. `c0233eb` (funcional) y `6d36e3a` (higiene/dependencias) se publicaron con pushes normales. No hubo merge, rebase ni force-push. El commit de cierre de este informe/tasks se publicará también mediante push normal.
- Se cerró el contrato tipado de transformación M23, Insert Variant/Replace undoable, controles y perfiles runtime sin secretos, verificación conservadora de identidad con ChemIO aislado y resumen seguro del evaluador Clean2D. No se modificó `src/chemuson/clean2d/`, persistencia `.cmsn` ni dependencias runtime.
- Tests: colección actual 1946; shards cubrieron 1922 passed, 20 skipped, 4 fallidos. Los fallos son el test Clean2D ya registrado en baseline y tres aserciones de importación estereoquímica bajo RDKit 2026.03.6. Suite de arquitectura 278 passed; OpenSpec estricto 52 passed. Ruff de archivos cambiados PASS; Ruff global conserva solo el F401 `math` histórico.
- No se repitió la suite monolítica: su referencia histórica es 19:26 y el límite activo es 10 minutos. El par CompChem→Assistant pasó 5/5 en ambos órdenes; el bloque ordenado Assistant→transform→UI pasó 99. No se reprodujo SIGSEGV en los shards, pero tampoco se afirma que el aborto monolítico histórico esté descartado ni se encontró un segundo trigger de producción.
- Smoke local únicamente contra Qwen 3.8 27B en `127.0.0.1:8081`: etanol/cafeína pasaron ChemIO e identidad offline; colesterol, vancomicina y eritromicina devolvieron `invalid_json`. No se usó red externa ni se guardó salida cruda. Evidencia detallada: `openspec/changes/stabilize-ai-molecular-assistant-integration/validation.md` y `/tmp/chemuson-qwen-local-smoke/`.

## Cierre documental y autorización de integración Molecular Assistant (2026-10-07)

La rama `ai/molecular-assistant-foundation` parte de `b4e0e661c0062e5e7bb69d5ea0dd712ea7e8e38e`, con `origin/main` en `4068319e9a1deee7dbf239872191a8f509c8b641`, 23 commits ahead y 0 behind; el árbol estaba limpio y el fast-forward era posible. OpenSpec estricto, arquitectura (280), compileall y diff-check pasaron; no hay diff de Clean2D. El propietario confirmó que `origin/main:pyproject.toml` ya declara Pillow y que `6d36e3a` reconcilió `requirements.txt` con esa declaración; conservar Pillow no constituye una dependencia nueva del proyecto. No se modifican dependencias ni código de producto. El bloqueo queda levantado y la microfase continúa con los gates de integración autorizados.

Como captura baseline obligatoria, se ejecutó una sola vez `timeout 10m pytest -q` antes de los cambios documentales: emitió dos marcadores `F` y abortó cerca del 63% en teardown Qt con SIGSEGV/exit 139 (`QUndoStack`/`QWidget`, worker `chemuson-3d_0`), sin resumen final. Se documenta como compatible con la deuda Qt/SIGSEGV histórica ya conocida; no se repitió ni se afirma que esté resuelta. Ruff global volvió a encontrar únicamente el F401 histórico `math` en el test Clean2D. Evidencia y comandos registrados en `openspec/changes/integrate-ai-reference-structure-resolution/baseline.md` y `validation.md`.

## Preparación ChemUSON v0.3.0-beta.1 + Actions preview (2026-10-08)

### Decisiones y cambios

- Rama local `release/v0.3.0-beta.1-prep`, creada desde `origin/main` `8640bed18f0961ef9582f8376e98e9a33dbc3c01`. Se preparó `_version.py` en `0.3.0-beta.1` y AppStream con fecha `2026-10-08`; Pillow y `pyproject.toml` dinámico se conservan. No se creó tag.
- Se endurecieron `release.yml` (tag-only, validación tag/versión/AppStream/SHA/API, gate acotado del mismo SHA, permisos read-only por defecto, `contents: write` sólo en jobs de publicación, no overwrite, colisiones de artifacts bloqueadas y procedencia/checksums). Se mantienen los builders y verificaciones oficiales; `test.yml` no se modificó.
- Nuevo `build-preview.yml` (local) con `workflow_dispatch` y push filtrado a `release/**-prep`. Los jobs verifican el mismo SHA/version canónico y producen cuatro grupos Actions con nombres distintos de release, checksum SHA-256 y `preview-provenance.json`. `contents: read`; sin secrets, tags/releases, `git push`, manifests públicos, remoto Chemuson ni `gh-pages`. El preview Linux omite sidecars públicos; Flatpak usa rama local `preview-<sha>`.
- Inno ahora exige `CHEMUSON_VERSION`; el smoke Windows existente conserva su valor explícito. Los scripts release validan la pareja versión/canal; no se altera lógica química, Clean2D, Molecular Assistant, dependencias ni `.cmsn`.
- Documentación: `docs/release/VERSIONING_POLICY.md`, `0.3.0-beta.1.md`, `manual-acceptance-0.3.0.md` (70 casos `NOT TESTED`), `PREVIEW_BUILDS.md`, catálogo exacto de excepciones, README, guías Linux/Windows/hotfix, OpenSpec y esta validación.

### Verificación

- OpenSpec estricto: `openspec validate prepare-chemuson-0-3-0-beta-1 --strict` PASS.
- Arquitectura: 280 passed. Suites enfocadas release/version/updater/package/preview/workflow: 104 passed en 1.76s. Colecta total: 2072 tests.
- `python -m compileall -q src tests tools packaging`, Ruff scoped, `bash -n`, parseo de AppStream XML/Flatpak YAML/workflows y `git diff --check`: PASS.
- Ruff global sigue fallando sólo por el F401 histórico `math` de `tests/test_clean2d_para_disubstituted_aromatic_layout_v1.py:3`; no se tocó. Suite monolítica no ejecutada. `actionlint`, PyInstaller, flatpak-builder, appimagetool e Inno Setup no están disponibles localmente.
- `gh auth status`: sin sesión. El workflow no está en GitHub; no se inició un run. Builds reales: NOT BUILT; los smoke locales usan un ejecutable stub. Matriz manual: no ejecutada.
- No se realizaron operaciones de tag, Release, canal, remoto Flatpak o `gh-pages`; no hay cambios de Clean2D, dependencias ni persistencia. No hubo commit, push, merge, rebase ni force-push. El propietario debe revisar el árbol local y autorizar por separado cualquier push/ejecución.

### Estado

- `PREVIEW BUILD INFRASTRUCTURE: NOT READY` para ejecución remota: contratos estáticos locales pasan, pero la rama/workflow no está publicada ni probada en runners.
- `PREVIEW ARTIFACTS: NOT BUILT` (ninguno de los cuatro paquetes se compiló realmente).
- `RELEASE READINESS: NOT READY TO PUBLISH`; `MERGE READINESS: NOT READY`. Pendientes: disponibilidad autorizada del workflow en GitHub, builds reales, aceptación manual, revisión Qt/documentación y decisión del propietario.

## Addendum final: AppImage Type 2, CI PyYAML y P1 SVG (2026-10-08)

Este addendum supersede únicamente los estados de “builds reales NOT BUILT” y “test.yml no se modificó” de la captura anterior; los demás límites de publicación/aceptación continúan vigentes.

- Packaging local en `release/v0.3.0-beta.1-prep`: `ca7f89e` (`fix(packaging): build Type 2 AppImages and retain SVG assets`), `ec20a70` (`fix(ci): install development test dependencies`) y `46af127` (`fix(packaging): validate AppStream metadata for AppImage`). El spec común recoge los 69 SVG explícitamente; el smoke congelado valida QtSvg/`sys._MEIPASS`, DPR 2, iconos de ambos temas y dibujo visible en QToolButton. Preview/release Linux son AppImage Type 2 auténticos, no el PyInstaller renombrado. El primero pasó sin updater público; el release local validó update-information, `.updateinfo`, `.update.json` y `.zsync`. No se publicaron.
- Causa del P1 confirmada en el mismo spec usado por Windows/Linux: `collect_all("chemuson")` no detectaba los recursos porque ChemUSON no está instalado como paquete durante PyInstaller; el archive baseline tenía cero SVG. Los casos históricos Windows/Linux permanecen FAILED y el retest visual propietario está pendiente; el smoke no es aceptación gráfica.
- AppImageKit inicialmente falló la validación AppStream por developer ID con mayúsculas; se normalizó el ID y se usó `.appdata.xml`, con validación exitosa posterior. El único aviso AppStream final fue `redundante: 1` (exit 0). PyInstaller también reportó dependencias Qt opcionales ausentes en este host; los smoke/startup requeridos pasaron y no se afirma cobertura de esos módulos.
- CI: `test.yml` instala requirements runtime + dev y el editable, sin PyYAML duplicado ni dependencias Python runtime nuevas. No hay ejecución remota verificada.
- Verificación: 280 arquitectura; 42 pruebas packaging/workflow/CI; 43 UI SVG + versión; 52 versión/updater; 2086 recolectados; compileall, OpenSpec estricto, Ruff scoped, shell/YAML/XML/AppStream y diff checks pasaron. Ruff global conserva sólo el F401 histórico `math` en el test Clean2D. No se corrió la suite monolítica.
- AppImage preview local SHA-256 `c4d03edffa289118245c45bd165bff8cfe49ba5d171392b4297d05ed1beb21bb`; release local SHA-256 `688ac7bd866a676b8d0a78d2b9cdb3ae45f29d874d087f15e469abf4b25a8d11`; ambos se validaron contra source SHA `46af127e6790d62b713453475eabedf4513f7afb`. Evidencia detallada: `openspec/changes/prepare-chemuson-0-3-0-beta-1/{baseline,validation}.md`.
- `gh auth status` sigue sin sesión. El único `git push` normal no interactivo falló antes de actualizar remoto (`could not read Username`); no se usó contraseña. Push por GitHub Desktop/sesión normal autenticada y run de Actions quedan pendientes. Windows, artifacts remotos y retest visual no verificados. No se creó tag/Release, no se modificó `main`, `gh-pages` ni los canales públicos. El P1 bloquea publicación beta; deuda Qt/SIGSEGV no resuelta.

## Addendum: ChemName refresh and Qt/CI diagnosis (2026-10-09)

- Baseline at branch `release/v0.3.0-beta.1-prep`, clean HEAD `c973829a8a236efbff07d7be3af307bd6a4a8f62`. No native Windows manual test was run. Latest Build Preview `37867439066` remains automation-only and the owner retest is pending.
- **Blocked probe recorded accurately:** one GUI check was launched without an external timeout and remained blocked for over one hour. It was interrupted, is not a pass, and process inspection confirmed no test/ChemUSON child remained. Flushed instrumentation localized it to `window.close()` after an edit: the undo stack was dirty and Qt waited on an offscreen discard dialog. Marking the stack clean made the bounded integration pass. All further tests used real external timeouts ≤600s (Qt 30–120s).
- ChemName is synchronous and uncached: the active window slot recomputes from the current graph on `QUndoStack.indexChanged`; annotations use the same name function. A bounded real `AddBondCommand` integration verified status updates `ethane` → `ethan-1-ol` → Undo → `ethane` → Redo → `ethan-1-ol`. No stale callback path was found. Existing acceptance group baseline: **106 passed, 5 skipped in 23.61s**. A probe of C=C returned `eth-1-ene` where the handwritten check expected `ethene`; because that expected form was not validated against a current authoritative reference, this remains a candidate for the deferred `chemname/iupac-robustness` campaign, not a confirmed defect. No naming rule or scientific-presentation code was changed.
- **Qt SIGSEGV root cause:** the test `test_drag_clears_live_state_before_undo_stack_index_changes` left a lambda connected to `QUndoStack.indexChanged`; it captured a canvas and was invoked by `QUndoStack::clear()` during Qt deferred deletion in the next lifecycle test. The ordered drag/lifecycle shard reproduced the crash before the edit; the lifecycle file alone passed 9 tests. Replaced the lambda with a named slot disconnected in `finally`. After the fix, the same ordered shard passes **12 tests in 2.56s**, and drag tests pass **3 in 0.21s**. No production lifecycle changes.
- CI test run `37867439026` (Python 3.11, Ubuntu 24.04) had two `F`s before the same teardown SIGSEGV. Exact nodes from 2,119-item collection: `tests/test_clean2d_engine_candidates.py::test_generate_candidates_attempts_rdkit_for_cyclic_graphs` and `tests/test_compchem3d_dock.py::test_compchem_controller_generates_async_with_fake_backend`. The Clean2D test fails locally because it expects source `rdkit_isolated` while current outputs expose `rdkit_direct`; Clean2D source/tests were not altered. The CompChem test passes isolated and paired locally; CI result remains unexplained and is not waived. The monolithic suite was not rerun locally.
- Source focused validation before editing: ChemName/UI group **106 passed, 5 skipped**; Clean2D regression corpus **35 passed**; document-controller tests **6 passed**; command palette + CompChem shard **31 passed**. The exact Clean2D candidate expectation remains a blocker; no test was skipped or deleted. Updated OpenSpec, manual matrix and roadmap record the deferred robustness campaign and pending retests.
- Final bounded validation after edits: combined ChemName/UI/drag/lifecycle shard **119 passed, 5 skipped in 26.06s** (external cap 120s); architecture **280 passed in 9.69s**; `compileall`, strict OpenSpec, changed-file Ruff and `git diff --check` all PASS. No full-suite command was run.
- `gh auth status` is authenticated in this continuation (supersedes the prior dated unauthenticated note); any remote update remains restricted to this preparation branch. Commit messages use `[skip ci]` because the existing push workflow unconditionally starts the >10-minute monolithic suite, which this campaign must not run. No preview rebuild is necessary for test/documentation-only changes; the four package artifacts remain attributable to exact source SHA `c973829…`.
- Changes made this continuation: `tests/test_drag_move_undo.py`, `tests/test_iupac_ui.py`, OpenSpec baseline/design/proposal/tasks/validation/manual-acceptance spec, release manual matrix, roadmap, and this report. No production chemistry, Clean2D, persistence, worker, installer identity, `main`, `gh-pages`, tags, releases or public channels changed. Beta acceptance/publication remains **BLOCKED** pending owner artifact retest and resolution/reclassification of CI failures.

## P0 MOL export-safety gate — integration attempt (2026-10-14)

- Before integration, source `fix/beta-mol-roundtrip-qt-shutdown` was verified at `370f9f968070b96c1a8497155e735eab34b6eb9f`; target `release/v0.3.0-beta.1-prep` at `c75026d5656972e0ee3f002f615d80060113bc68`. Both remote SHAs matched the requested values, working tree initially clean, ancestry count `0 5`; FF was initially possible.
- P0 review found actual false-save/data-loss behavior: the MOL branch serialized only `canvas.graph`, then updated the document path, called `undo_stack.setClean()` and cleaned/reassociated autosave. Text annotations and arrows are not represented by the MOL CTAB. Existing test asserted that unsafe behavior. This blocks integration until corrected and pushed.
- Added an explicit `Archivo > Exportar como > Estructura molecular (MOL)...` route, leaving `.cmsn` as native document save. The MOL route adds `.mol` once, reports that text/arrows are excluded, and leaves native route, undo dirty state, autosave path/cleanup and recents untouched. Save rejects a `.mol` destination; Save on an imported MOL prompts for a native `.cmsn`. MOL text is generated before opening the destination so a writer failure does not leave an empty file.
- Added a real-canvas regression with one molecule (two atoms/one bond), a text annotation and an arrow; added UI, Save rejection/imported-MOL, writer failure and shutdown-probe tests. Updated the source OpenSpec, beta-preparation OpenSpec, acceptance matrix and exact pytest node-ID manifest. `DATA-11` is recorded PASS only for owner-confirmed `(2S)-2-fluoropropan-1-ol`; the artifact SHA/file was not supplied. DATA-13 for molecule+text+arrow remains manual `NOT TESTED`. Opposite enantiomer, amino acid, E/Z and other stereo cases remain unaccepted.
- Baseline before editing: `git status --short` clean; compileall PASS; pytest collection 2145; global Ruff only baseline `F401 math` at `tests/test_clean2d_para_disubstituted_aromatic_layout_v1.py:3`; targeted existing MOL/persistence/autosave tests 40 passed. No pytest monolith was run.
- Final bounded runs: MOL/round-trip **45 passed, 4 skipped (23.35s)**; native save/persistence/autosave **49 passed (12.42s)**; Qt close/destruction/lifecycle **13 passed (11.24s)**; CI node-ID contract **4 passed**; architecture **280 passed (16.32s)**; final collection **2147 IDs** over eight shards. Both affected OpenSpecs validate strict. Ruff on changed Python, compileall, `git diff --check` pass. `openspec validate --all --strict` returns 27 pass / 33 existing failures in unrelated specs due placeholder Purpose text; no unrelated spec was edited. Full local pytest was intentionally not run.
- One initial Qt lifecycle attempt timed out after 25s because the existing probe still invoked the old Save→MOL filter and displayed the new rejection dialog. The probe was updated to use the dedicated export action; rerun passed 13/13. The first focal test pass also exposed two obsolete expectations (writer failure had created an empty destination due open-before-serialize, and SDF copy still said “Guardar”); code/tests were corrected and all reruns passed.
- `gh auth status` reports no GitHub login. Anonymous `git ls-remote` confirms current refs but gives no push permission. The local source branch contains two unpushed commits: functional P0 fix `6df2ac01fabb29122e603278b239412208a2e64b` and a documentation/validation follow-up; `origin/fix/beta-mol-roundtrip-qt-shutdown` remains `370f9f968070b96c1a8497155e735eab34b6eb9f`, while the destination remains `c75026d5656972e0ee3f002f615d80060113bc68`. Per owner instruction, no push was attempted. The P0 correction is not remotely integrated; do not claim remote CI, new preview artifacts or final DATA-13 manual acceptance. Ask owner to push the corrective source branch via GitHub Desktop, then revalidate CI, ancestry/FF and only afterward the exact-SHA prep Build Preview.
- No tag/Release, force-push, squash, rebase, `main`, `gh-pages`, update channel, Clean2D, ChemName, independent chiral-center campaign or `.cmsn` format changes. **Final status: BLOCKED pending authenticated push and downstream CI/preview.**

## Molecular Depiction Visual Lab — campaign start (2026-10-16)

- Fetched `origin/feat/molecular-depiction-excellence`; remote HEAD `ee5294800c5779f7451e625d8089025e8e6632ab`; verified the starting checkout was clean and created `feat/molecular-depiction-visual-lab` directly from that SHA. No merge, rebase, cherry-pick, protected branch update or working-tree carryover.
- Read `architecture/modules.yml`, active depiction/junction OpenSpecs and formal contracts, production `DrawingStyle`/`AtomItem`/`BondItem`/canvas label trimming, existing visual galleries/tests, and orbital verification utility. Reusable bond gallery uses the real canvas; no standalone orbital calibration GUI was found.
- New proposal is `openspec/changes/add-molecular-depiction-visual-lab/`. Exact baseline transcript is `baseline-command-output.txt`. With repository `.venv` active: compileall passed; pytest collected 2,285; pytest full run exceeded 600s at ~34% (externally terminated); Ruff found only the known unrelated `F401 math` in `tests/test_clean2d_para_disubstituted_aromatic_layout_v1.py:3`. Historical shard-4 Qt ordering failure and unrun shards 5–8 are recorded, not attributed to this work.
- Before implementation, implementation design restricts itself to tools/visual plus optional `DrawingStyle` overrides that default to `None` and exactly preserve current production behavior. Current/Working graph snapshots and export evidence are required. No visual preset is approved.

## Molecular Depiction Visual Lab — implementación y validación (2026-10-16)

- Se implementó la aplicación Qt aislada bajo `tools/visual/depiction_lab_app/`, con 12 casos estables A1–C4, dos `ChemusonCanvas` reales desde copias independientes, controles de renderer efectivos, modo de diagnóstico, perfiles JSON estrictos/migración v0→v1 y exportación reproducible. B4 está marcado como fixture geométrico, no como molécula. El README de herramienta documenta controles y exclusiones.
- `Current` es de solo lectura e iguala `CHEMDOODLE_LIKE`; los cinco overrides añadidos a `DrawingStyle` usan defaults `None`. No cambian el comportamiento previo y nunca se cargan en la aplicación principal. El adaptador detectó que la validación del canvas escribe `implicit_h` como caché; restaura los campos del clon inmediatamente tras reconstruir para cumplir la invariante de grafo.
- OpenSpec completo en `openspec/changes/add-molecular-depiction-visual-lab/`, incluida baseline exacta, propuesta/diseño/spec/tareas/validación. El manifiesto CI se actualizó, tras revisión, con 41 node IDs nuevos (2326 total). No hay import/dependencia nueva en producción ni cambios en `architecture/modules.yml`.
- Verificación focal final: **41 passed**; UI/offscreen, apertura/cierre, todos los controles, export de galería y perfiles en timeouts externos. `compileall src tests tools packaging`, Ruff focal, `git diff --check` y `openspec validate add-molecular-depiction-visual-lab --strict` pasan. Ruff global sigue con sólo el F401 histórico `math` de `tests/test_clean2d_para_disubstituted_aromatic_layout_v1.py:3`.
- Se ejecutaron los 8 shards: 2306 passed, 19 skipped y un fallo heredado `tests/test_compchem3d_dock.py::test_compchem_controller_generates_async_with_fake_backend` (el orden de reparto actual lo ubica en shard 3; baseline lo registró en shard 4). El nodo pasa aislado 1/1; el verificador confirma cobertura JUnit exacta de los 2326 IDs. No se repitió pytest monolítico: baseline había agotado 600 s.
- `gh auth status` no tiene sesión; no se hizo ni intentó push. Sólo se permitirá push normal, autenticado, a `feat/molecular-depiction-visual-lab`; no merge, protected branches, beta, tag, canal o `gh-pages`. Se generaron artefactos reproducibles en `openspec/changes/add-molecular-depiction-visual-lab/evidence/` bajo SHA renderer `e5b9771c5118be51f3061d80210a97e26b7e7388`; la rama está `READY FOR OWNER VISUAL REVIEW`, **no visualmente aprobada**. El perfil de muestra es explícitamente un experimento no aprobado.

## Stabilize Visual Lab CI and projection contracts — local closeout

- Se completó `openspec/changes/stabilize-visual-lab-ci-and-projections/`: LPT por duración con perfil versionado, JSONL incremental de timings, verifier fail-closed y límite externo intacto de 300 s; viewport local aislado; geometría Haworth con política por vértice; descriptores tipados Haworth/Fischer/silla; validación chair parity sin `BondStereo` inventado. No se cambió `.cmsn` ni el preset Editorial AB3 aprobado.
- El plan LPT final tiene 2.358 IDs, hash `a55f94c1035aed5641188abeb7a986a9694e2d4311ba15c1a89dfaff92f08d1f`, y reparte cargas previstas en 145,427–145,618 s. Los ocho shards locales se ejecutaron bajo 300 s: 2.337 passed, 20 skipped y un fallo. JUnit y timings cubren exactamente los 2.358 node IDs; el verifier falla como debe porque el shard 5 tuvo exit 1.
- Falla no prevista: `tests/test_molecular_assistant_reference_resolution.py::test_ai_success_with_equivalent_nonidentical_smiles_is_verified` excede `QSignalSpy.wait(8000)` después de las suites UI beta compact/save. El nodo pasa aislado; el prefijo ordenado reproduce 69 passed/1 failed en el SHA basal limpio `87e298c` y 69 passed/1 failed en el código actual. Controller/test no modificados. No se ocultó ni se corrigió fuera de alcance; se documenta en baseline/validation y se solicita tratar el lifecycle/orden Qt mediante decisión/OpenSpec separado si el owner quiere eliminarlo.
- Verificación restante: foco 118 passed; arquitectura 283 passed; compileall, Ruff scoped, OpenSpec estricto y `git diff --check` pasan. Ruff global conserva únicamente el F401 histórico del test Clean2D. Comparación Haworth 87e→0f501cc a escala idéntica, viewport real y galería tipada están en `openspec/changes/stabilize-visual-lab-ci-and-projections/evidence/`; no implican aceptación estética.
- Se publicó con push normal `feat/molecular-depiction-visual-lab`; SHA local/remoto `9e7e92a5fd5e31168632b79226ae3f9ac4b26da8`, worktree limpio. GitHub Actions run `39002887955` terminó **failure**: planificación, smoke Windows/Flatpak y siete shards pasaron; shard 5 falló en el mismo `QSignalSpy.wait(8000)` basal del test de Molecular Assistant. Los 2.358 IDs fueron asignados, ejecutados y cubiertos en JUnit/timings; el verificador fail-closed rechazó la matriz por exit 1, no por omisiones. Evidencia: `openspec/changes/stabilize-visual-lab-ci-and-projections/validation.md` y https://github.com/PJGV333/Chemuson/actions/runs/39002887955. No se corrigió la falla fuera de alcance, no se ajustó timeout y no se hizo merge.

## Disposición visual N–H — validación beta.1 (2026-10-18)

- Rama local aislada `fix/amide-urea-nh-label-layout-beta1`, basada en `release/v0.3.0-beta.1-prep` (`409581dc685fd166428bde47d8355633a8eb05da`). Implementación y evidencia están en `openspec/changes/fix-amide-urea-nh-label-layout-beta1/`; no se cambió química, Clean2D, coordenadas, persistencia, estilos ni dependencias.
- Tests dirigidos: **32 passed**; matriz visual/funcional focal previa: **444 passed**. `compileall`, Ruff focal, OpenSpec estricto y `git diff --check`: PASS. Evidencia clara/oscura offscreen para urea, acetanilida y aminas; no representa aceptación nativa de escritorio.
- Se ejecutaron los 2.597 node IDs en ocho shards limitados a 300 s. Cobertura JUnit/timings exacta, sin timeout en la ejecución final: **2.572 passed, 22 skipped, 3 failed**. Dos causas basales independientes explican los tres IDs: (a) `test_compchem_controller_generates_async_with_fake_backend`, reproducido con los primeros 125 IDs ordenados en el worktree base exacto (123 passed, 1 skipped, 1 failed; aislado pasa); (b) el mock `HeldCompChemWorker` de `test_close_waits_for_all_descendant_worker_families_and_suppresses_late_ui` omite la señal `progress_ready` que conecta el controller. El wrapper `test_existing_async_worker_shutdown_contract_in_isolated_pytest_process` duplica el mismo error. La segunda falla también se reprodujo directamente en el worktree base. Esos tests/controllers no se tocaron. Detalles: OpenSpec `validation.md`.
- Una corrida paralela inicial agotó el límite de shard 5 y tuvo una falla UI transitoria por contención; serializados bajo 300 s, shard 5 terminó en 247,669 s y la prueba UI pasó.
- Los fallos de suite son preexistentes, reproducidos en baseline y permanecen intactos. Tras revisar y autorizar expresamente el cierre, el propietario indicó commit y push normal de esta rama pese a esos resultados; no autorizó merge, PR, tag ni Release. No se modificó el catálogo de excepciones para enmascararlos. El commit/push no cambia el estado reportado de la suite.

## Estabilización beta.1 — continuación local (2026-10-21)

- Rama local `stabilize/v0.3.0-beta.1` desde `61f7647b683db3eca19ea06e5ec82ab2897d640a`; sin commit/push/tag/PR/Release. OpenSpec: `openspec/changes/final-stabilization-chemuson-0-3-0-beta-1/`.
- Se actualizó el doble `HeldCompChemWorker` con `progress_ready`. La causa funcional del estado de señal CompChem se aisló: `thread.quit` AutoConnection quedaba encolado al hilo GUI. El test red falló al esperar QThread sin bombear el event loop, aunque `worker.finished` ya había llegado. Se conectó `thread.quit` con `Qt.ConnectionType.DirectConnection`; el límite preexistente de 3 s no se amplió. La regresión nueva y los tests focales pasan. El run remoto #39679607676 pertenece al SHA base y aún está rojo; no se ha solicitado/ejecutado un nuevo Actions run.
- Se corrieron los ocho shards locales serialmente con 2.598 IDs: siete pasaron (2.205 passed, 20 skipped), pero shard 6 abortó con SIGABRT durante `tests/test_ui_polish.py::test_onboarding_close_releases_overlay`, en una pila `QUndoStack::~QUndoStack`/`cleanChanged` durante teardown de QWidget. Shard 6 repetido una vez aborta igual; `tests/test_ui_polish.py` aislado pasa 38. El verifier rechaza la matriz (JUnit ausente, 65 IDs incompletos). No se atribuye a CompChem sin evidencia ni se arregla oportunísticamente; queda un bloqueo Qt separado que requiere decisión y OpenSpec/diagnóstico propio.
- Focales: CompChem/cierre/P0 **62 passed, 1 skipped**; arquitectura **283 passed**; contrato de workflow **4 passed**; compileall, OpenSpec estricto y diff-check PASS. Ruff global conserva el F401 basal `math` del test Clean2D.
- Una corrida del wrapper de workflows con la venv temporal Python3.11 falló porque `tests/test_p0_qt_shutdown_subprocess.py` añade `chem/lib/python3.14/site-packages` a `PYTHONPATH` (ABI RDKit incompatible); el mismo test con el Python3.14 del repo pasó. No se cambió el helper.
- Skips exactos, JUnit/timings, red/green, incompatibilidad temporal y estado de aceptación están en `validation.md`. **NO-GO**: falta resolver/autorizar diagnóstico del SIGABRT, ejecutar CI/preview sobre SHA nuevo, auditar cuatro paquetes y aportar evidencia de aceptación manual. La matriz manual no se alteró ni se marcó PASS.

## Diagnóstico independiente Qt/QUndoStack — fix de aislamiento del test (2026-10-21)

- OpenSpec separado: `openspec/changes/diagnose-qt-qundostack-shard6-beta1/`. La reproducción A/B exacta de los mismos 372 IDs en snapshots `git archive` de `61f7647b` y `aff565a`, con Python 3.11.15/PyQt6 6.11.0/Qt 6.11.2, abortó en el mismo `test_onboarding_close_releases_overlay` en ambos árboles. El fallo era basal al orden del shard, no regresión del cambio CompChem.
- Causa confirmada: el test enviaba `DeferredDelete` a `None` y procesaba deletes de toda la aplicación cuando sólo necesitaba liberar su overlay. Al restringir el receiver al `overlay`, ambos snapshots completan 372 IDs (**370 passed, 2 skipped**) y JUnit/timings completos. No se modificó producción, planner, asserts, skips, timeouts ni excepciones.
- Cambio local de una línea + comentario en `tests/test_ui_polish.py`. Verificación actual: foco UI/workflow **42 passed**, arquitectura **283 passed**, ocho shards secuenciales con **2.598 IDs: 2.576 passed, 22 skipped, 0 failed/errors**; el verifier valida JUnit/timings exactos. `compileall`, OpenSpec estricto y Ruff focal pasan. Ruff global conserva el F401 basal `math` en el test Clean2D.
- Evidencia A/B con logs, JUnit y timings está en el OpenSpec nuevo. La suite monolítica no se repitió: baseline agotó 480 s sin resumen. Actions `39697199469` sobre el SHA final confirmó `windows-smoke` y `flatpak-smoke` PASS, y el test de onboarding ya no aborta; sin embargo, shards 5 y 6 agotaron el límite existente de 300 s, sin JUnit completo, por lo que `pytest-summary` queda FAIL. No se aumentó el límite ni se movieron tests. Pendientes de beta: auditar cuatro paquetes y completar aceptación manual; matriz remota completa sigue no verde. **NO-GO para publicar**; no se modificó la matriz manual y no se hizo merge, tag ni Release.

## Addendum — receiver-scoping shard 5 y cierre del perfil CI (2026-10-21)

- Antes de editar se confirmó rama `stabilize/v0.3.0-beta.1`, HEAD `3f800c715ee937d9ac72385d8189bb9d96902ea3`; el diff preexistente se guardó fuera del repo en `/tmp/chemuson-beta1-pre-diagnostic-3f800c7.patch` (SHA-256 `47a8a5e1f3aadcfe3735034ecf0aec9501d183cba74a0c7899f10a56d6019083`). Los tres cambios del perfil y `.tmp-beta1-readiness/` se conservaron.
- El shard 5 de 349 IDs, reproducido en el mismo orden en snapshot limpio de `3f800c7`, abortó antes del fix en el lifecycle de Molecular Assistant: 272 timings, sin JUnit, `QUndoStack::~QUndoStack`/`cleanChanged`. En el snapshot receiver-scoped el mismo shard terminó 341 passed, 8 skipped, 349 JUnit/timings completos en 151.017 s. Confirmado también en checkout. Causa: flush global DeferredDelete desde test helper compartido; proceso guiado al QObject objetivo antes de `processEvents`. Sin cambios de producción ni aserciones debilitadas. Helpers P0 equivalentes de probes aislados también se scopearon y sus 16 pruebas focales pasaron.
- El perfil candidate `d2d7db19…5341e` se conserva y valida, no se descarta: proviene de Actions #39697199469 y runs suplementarios #39679607676/#38996089270; cubre 253 archivos y conserva fallback 0.2. Contratos de perfil/workflow: 10 passed. La matriz final fue 2.576 passed, 22 skips, cero fallos/errors; ocho shards exactos, todos bajo 300 s, máximo 177.566 s; el verifier confirma cobertura 2.598/2.598.
- Push normal completado sólo a `stabilize/v0.3.0-beta.1`: `9ced6c341f673e7e1512d6ba9e1afb97f327543c` y `5ca26395a125acbabb38573d38c0605504b57cb2`. No se cambió `main` (remoto `f0fde603371255902bf0e630ca1ce032b8f16ad3`) ni `release/v0.3.0-beta.1-prep` (`61f7647b683db3eca19ea06e5ec82ab2897d640a`); sin merge, PR, tag, Release ni publicación.
- Archivos modificados: `tests/probes/p0_open_mol.py`, `tests/probes/p0_shutdown_workflow.py`, `tests/test_molecular_assistant_lifecycle.py`, `tests/ci/pytest_file_durations.json`, `tests/test_ci_pytest_shards.py`, `tests/test_test_workflow_contract.py`, `openspec/changes/diagnose-qt-qundostack-shard6-beta1/{.openspec.yaml,design.md,proposal.md,tasks.md,validation.md,specs/qt-teardown/spec.md}`, `openspec/changes/final-stabilization-chemuson-0-3-0-beta-1/{tasks.md,validation.md}` y `AGENT_REPORT.md`. No se cambió producción ni se añadieron dependencias o módulos de arquitectura.
- Actions [#39723284720](https://github.com/PJGV333/Chemuson/actions/runs/39723284720), SHA `5ca26395a125acbabb38573d38c0605504b57cb2`: **success** en plan, ocho shards, resumen, Windows y Flatpak. JUnit/timings cubren 2.598/2.598 IDs: 2.576 passed, 22 skipped, cero fallos/errors/timeouts. Shard 5 completó 349 IDs en 247.689 s; máximo shard 7: 293.063 s (<300 s, margen 6.937 s). El dictamen de publicación sigue NO-GO por la auditoría de cuatro paquetes y aceptación manual pendientes.
- Evidencia completa (360 archivos, más el manifiesto) y artifacts de ambos runs de Actions están fuera del repositorio en `/tmp/chemuson-beta1-readiness-3f800c7/`; SHA-256 de `EVIDENCE-MANIFEST.sha256`: `61046269db7c8bd4f53a648eebd809f84deebdc96d62a2ac5a93d0a333f3475a` (360/360 checksums verificados). Snapshots temporales eliminados tras preservar evidencia; patch previo preservado en `/tmp/chemuson-beta1-pre-diagnostic-3f800c7.patch`, SHA-256 `47a8a5e1f3aadcfe3735034ecf0aec9501d183cba74a0c7899f10a56d6019083`.

## Follow-up de CI y perfil — 2026-10-22

- Baseline antes del experimento de reprofile en `a67c9152`: worktree limpio, `compileall` PASS, colección **2.598**, focales de perfil/workflow **10 passed**, Ruff scoped conserva únicamente el F401 basal `math`. No se repitió `pytest -q` monolítico: la referencia previa agotó 480 s sin resumen; se usa la matriz acotada de shards.
- Push normal del informe `a67c915275d407ff0a8081f1f7ee1a8ef9dbcaa2` a `stabilize/v0.3.0-beta.1`; sólo actualizó documentación (`AGENT_REPORT.md` y validaciones/tareas OpenSpec). Actions #39724355063 terminó failure aunque el mismo código/perfil había pasado en #39723284720: shards 5 y 7 excedieron 300 s (302.047/302.071), exit SIGTERM, 346/349 y 335/395 timings respectivamente, sin JUnit; plan y Windows/Flatpak PASS. No se observó fallo pytest en los nodos completados; hay 63 IDs no cubiertos. El Actions head actual es `a67c9152`; no afirmar CI completo verde sobre él.
- Se probó un rebalanceo conservador con medias por archivo de #39723284720 y timings concluidos de #39724355063. Perfil candidato `fdb58a09032176c33ada647cc4200ff092bb41b80e8b205807b3f7cfdfb3254e`, estimación 268.74 s, 253 archivos; los contratos pasan 10/10. Pero la matriz local candidata agotó 300 s en shard 2 (365/388 timings, sin JUnit), última prueba iniciada `tests/test_ui_theme_foundation.py::TestApplyTheme::test_apply_theme_on_application`; la prueba y el archivo UI pasan aislados (1 y 28). Causa de orden todavía sin determinar; no se aceptó el perfil ni se movieron tests para ocultar el timeout.
- El árbol se restauró al perfil publicado `d2d7db19…5341e`; se preservaron el candidato, patch, plan, JUnit/log/timings y node IDs incompletos bajo `/tmp/chemuson-beta1-readiness-3f800c7/`. No se volvió a ejecutar ninguno de los shards exactos que agotaron el límite. Se solicita decisión antes de abrir un diagnóstico de orden Qt separado o un nuevo rebalanceo. **NO-GO para publicación**; paquetes y aceptación manual siguen pendientes.

## Auditoría CI #422 y distribución beta.1 (2026-10-22)

- El owner identifica como **CI #422** el Actions run [#39782991976](https://github.com/PJGV333/Chemuson/actions/runs/39782991976), workflow `test`, SHA `f0151cf09a7200acc53cb6b371105e79fd3cac1d`, conclusión `success`, duración 6:25. JUnit/timings confirman 2.598/2.598 IDs únicos: 2.576 passed, 22 skipped, cero fallos/errores. El shard 1 duró 299.398 s del límite 300; un run anterior sobre el mismo código funcional agotó shards 5/7. Sin aumentar límite/perfil experimental.
- Se auditó la matriz automática química/gráfica del mismo CI: 417 tests relacionados con Clean2D; 19 amida/urea; 14 MOL P0; 12 stereo SMILES; 13 Live MM; 5 proyección estéreo; 58/59 CompChem; 35/36 geometry service; 71/76 ChemName acceptance; 41 SVG, 28 tema y 6 dibujo en bordes. Las 22 skips y sus razones se detallan en `openspec/changes/final-stabilization-chemuson-0-3-0-beta-1/validation.md`; OpenGL y aceptación manual permanecen separadas.
- Build Preview [#39679607716](https://github.com/PJGV333/Chemuson/actions/runs/39679607716) generó cuatro grupos completos y `publication=false`, pero para SHA `61f7647b683db3eca19ea06e5ec82ab2897d640a`, no el SHA actual `f0151cf…`. Paquetes: Windows portable `178e27bf444ef088a9386a79c36349640c7fb1c7f96b4d7451d4024f5a1169a2`; Inno `cfedeaf05d65c9a27193736f80562ec2a50c15e86bcfaef1404a89f5a344c113`; AppImage Type 2 `07f5cb0639336c0c120fc2671537ff645db66bbb49d735a030731182379e7a0f`; Flatpak `4fe0d0a94989f45cb92751651d3b12d0ccd9251a5ce17ad4d4876fdf526b7f26`. Hashes de provenance y ZIP, artifact IDs y evidencia por formato se registran en la validación OpenSpec.
- Los checks remotos congelados del SHA `61f` pasaron iconos (69 SVG, dos temas, DPR2), ChemName (9 templates, seis nombres), RDKit (extensiones, descriptores, SMILES, 3D), AppImage Type 2/extracción y Flatpak package data. Localmente se extrajo AppImage sin FUSE y ejecutó `AppRun --version`; el bundle Flatpak se importó a OSTree temporal y contiene 9/9 templates. Inno fue compilado, no instalado; Flatpak no se instaló en la sesión. El validator AppImage completo local no pudo inspeccionar el CArchive por ausencia del lector PyInstaller.
- El diff de source entre `61f` y `f0151cf` incluye cambio de producción en `src/chemuson/gui/controllers/compchem3d_controller.py`; los paquetes anteriores no son artefactos del candidato. La rama `stabilize/v0.3.0-beta.1` no cumple el filtro `release/**-prep`; no se creó alias ni se eludió el gate. Cuatro paquetes exactos para `f0151cf`: **NOT BUILT**.
- Archivos cambiados: `AGENT_REPORT.md`, `docs/release/0.3.0-beta.1.md`, `docs/release/PREVIEW_BUILDS.md`, `openspec/changes/final-stabilization-chemuson-0-3-0-beta-1/tasks.md` y `validation.md`. Sólo documentación; sin cambios de código, dependencias o arquitectura.
- `docs/release/manual-acceptance-0.3.0.md` no se modificó. Casos P0/P1 sin evidencia siguen `NOT TESTED`. OpenSpec, notas beta y guía Preview registran IDs/hashes, limitaciones y **NO-GO**. No hubo tag/Release, merge/PR ni cambios a `main`, `gh-pages` o canales públicos.

## Build Preview RC de cuatro formatos — 2026-10-22

- Baseline previo documentado en `openspec/changes/final-stabilization-chemuson-0-3-0-beta-1/baseline.md`: HEAD `a38fa8045c858f8ff4b6002950f57e50292aea81`, status limpio, origen sincronizado, no worktrees adicionales, `compileall` exit 0, colección 2.598 en 0.68 s, preflight `preview_build.py verify` aprobado. No se repitió `pytest -q`: ya existe el monolítico 8-min que expiró sin resumen; el código/tests/packaging no difieren del SHA `f0151cf` del CI verde #39782991976. Ruff mantiene sólo el F401 basal `math`.
- Push normal sin `--force` creó `origin/release/v0.3.0-beta.1-rc-prep` apuntando exactamente al SHA candidato, sin commit adicional. El HEAD activo de la carpeta permaneció en `stabilize/v0.3.0-beta.1`/`a38fa804`; no se crearon worktrees.
- El push no produjo run (el mensaje del commit lleva `[skip ci]`). Se ejecutó el evento `workflow_dispatch` que el mismo workflow admite, seleccionado para la rama RC. [Build Preview #39789295451](https://github.com/PJGV333/Chemuson/actions/runs/39789295451) validó branch/SHA/version y terminó **success** en source validation, Windows portable+Inno, Linux AppImage Type 2, Flatpak y report; provenance: SHA `a38fa804…`, versión `0.3.0-beta.1`, `publication=false`.
- Package SHA-256: portable Windows `816cce117e97dd4593e2980c9decaf70e7f10152cf019a3e74928d54f16418f4`; Inno `9550d40341401a1c1ef8c419b81790513281b84690cc647976c62610fb2b482d`; AppImage Type 2 `5559e28117d576b1b52249dc395aa42abd48b9cbc4bb2f84c483efdf8a643ea1`; Flatpak `8d83724b1795fc6d344bc2db162133b004a2498ff648b67454278ae1ee3d42d9`. Artifact IDs/provenance/checksum file hashes and URLs están en la tabla de `validation.md`.
- Smokes exactos: Windows portable 69 SVG en dos temas/DPR2; RDKit worker y ChemName 9/9 templates + 6/6 names. Inno compile exit0 (21.578 s). AppImage validator completo pasó remotamente; el paquete real descargado también pasó extracción sin FUSE, `AppRun --version`, icons/RDKit/ChemName y comprobación Type2/ausencia de updater metadata. Flatpak build smoke en `/app` pasó; bundle descargado importado a OSTree temporal verificó ref/metadata y 9/9 `.mol`.
- No se instaló setup ni Flatpak, no se probó Windows interactivo ni se realizó aceptación gráfica/química del propietario. La matriz manual no se alteró; P0/P1 manuales siguen `NOT TESTED`. Sólo documentación actualizada; arquitectura/código/workflows/dependencias sin cambios. `openspec validate --strict`, compileall y `git diff --check` pasan; Ruff conserva el F401 basal. Evidencia de paquetes/logs en `/tmp/chemuson-beta1-candidate-a38fa804/`; `EVIDENCE-MANIFEST.sha256` verifica 44 archivos, SHA-256 `d8672314b6eed69b28197521af6f92919af56a14f7ef582599163e4adb610348`.
- Archivos del informe: `AGENT_REPORT.md`, `openspec/changes/final-stabilization-chemuson-0-3-0-beta-1/{baseline.md,tasks.md,validation.md}`, `docs/release/0.3.0-beta.1.md` y `docs/release/PREVIEW_BUILDS.md`. Estado: **candidata lista para aceptación manual; no publicar**. No hubo merge, PR, tag, Release ni cambio a `main`/canales públicos.
- Se mantuvo el HEAD activo en `a38fa804…` y se obedeció “sin commits”; por eso los seis archivos documentales requeridos quedan con cambios unstaged y `git status --short` no está vacío. Es incompatible con “documentación actualizada + árbol Git limpio” mientras no se autorice commit o descarte. No oculté ni restauré cambios.

## Fallo de validación gráfica del AppImage — decisión pendiente (2026-10-22)

- Build Preview oficial [#39848401263](https://github.com/PJGV333/Chemuson/actions/runs/39848401263) se inició desde la referencia autorizada `release/v0.3.0-beta.1-graphics-rc-prep`, apuntando a `fa51c896992c2d72d01ebf03deca316d2cce175d`, versión `0.3.0-beta.1`, `publication=false`. La referencia de RC anterior no se movió y no hubo commits adicionales.
- Source validation, Windows y Flatpak pasaron. AppImage Type 2 se generó; su CArchive pasó la política de exclusión de `libstdc++`, Fontconfig y FreeType host, y los smokes de iconos, RDKit/worker 3D y ChemName pasaron. El smoke gráfico Xvfb falló al inicializar Qt `xcb` con diagnóstico de `xcb-cursor0/libxcb-cursor0`, aunque el log del job confirma que apt instaló `libxcb-cursor0`. Falta evidencia de loader-level para adjudicar la causa exacta; no se presenta como causa raíz confirmada.
- El digest del archivo temporal fue `47042dbc20e59fe6f9b4bb5753796b4552637b5fc7178d0f2e45d1b79053c28a`, pero el job falló antes de provenance/checksums/upload: no existe AppImage artifact ni enlace. El reporte declara `complete=false`; no se hizo aceptación manual CachyOS, y arranque, 2D, Clean2D, visor 3D y cierre permanecen `NOT TESTED`.
- Incidente independiente: `test` run #39809759478 (SHA `db48d71574850dc7c7c72961e34f5fc782ff3e4a`) terminó cancelado a 10 min durante `apt-get install flatpak-builder` mientras descargaba 123 paquetes/99 MB, con descargas muy lentas e intermitentes. El job Flatpak del Build Preview actual requirió cerca de 38 min para instalar deps y completó build/upload en 43:06 bajo su límite existente de 45 min. Esto respalda una limitación de red/mirror en el run cancelado; no es evidencia de defecto funcional Flatpak y no se aumentaron timeouts.
- No se cambió código funcional, dependencias ni timeouts. Como el branch ref debe permanecer en el SHA exacto y se prohibieron commits extra, no se corrigió ni volvió a ejecutar el gate `xcb`; hace falta autorización para un seguimiento que pueda actualizar la configuración/código y producir un SHA candidato nuevo. El reporte de validación está en `openspec/changes/repair-beta1-appimage-graphics/validation.md`; la matriz conserva todos los casos manuales sin evidencia como `NOT TESTED`. Sin merge, tag, Release o publicación.
- Archivos documentales de esta actualización: `AGENT_REPORT.md`, `docs/release/0.3.0-beta.1.md`, `docs/release/PREVIEW_BUILDS.md`, `docs/release/manual-acceptance-0.3.0.md`, `openspec/changes/repair-beta1-appimage-graphics/{baseline.md,tasks.md,validation.md}`. Los cambios son visibles/no comprometidos para conservar exactamente el HEAD/RC autorizado; no usé stash/commit ni oculté el diff.

## Reparación local del runtime gráfico AppImage beta.1 (2026-10-22)

- OpenSpec: `openspec/changes/repair-beta1-appimage-graphics/`. Desde la rama `fix/beta1-appimage-graphics` se implementó el filtro PyInstaller de `libstdc++.so.*`, Fontconfig y FreeType del host; el archivo real CArchive pasa el rechazo fail-closed y los smokes de iconos/Qt/RDKit/ChemName. No se tocaron drivers, `/etc/fonts`, `LD_PRELOAD`, la química, persistencia, renderer ni jerarquía GUI. `architecture/modules.yml` registra `packaged_graphics_smoke` bajo el módulo GUI existente; no se añadió paquete/dependencia runtime. PyInstaller 6.22.3 se instaló sólo en la venv local ignorada para construir la prueba.
- Smoke source + binario congelado en `DISPLAY=:0`/XCB/Mesa llvmpipe: 2D visible, OpenGL 4.6 Core, fixtures 3D simple/complex y cierre limpio; capturas e informes bajo `/tmp/chemuson-appimage-gl-repair-78b0139/`. El EXE local es una prueba de 321 MB construida con Python 3.14/CachyOS, no el AppImage oficial ni un paquete con provenance. La invocación de `_validate_frozen_graphics` usó un wrapper temporal que conservó el X server actual: **no** se afirma Xvfb real.
- No hay `xvfb-run`, `Xvfb` ni `appimagetool` instalados en este host; se añadió instalación de Xvfb/xauth/Mesa/Fontconfig/FreeType en `build-preview.yml`, pero no se construyó un nuevo AppImage ni se ejecutó Build Preview sobre el SHA corregido. La validación Wayland del candidato exacto y aceptación manual siguen pendientes; `docs/release/manual-acceptance-0.3.0.md` quedó intacto y los ítems no probados permanecen `NOT TESTED`.
- Verificación final acotada: el grupo de packaging/Linux distribution/3D/arquitectura/sharding/workflow contract: **159 passed**. Colección exacta actualizada a 2.604 node IDs; plan de ocho shards válido, hash `f71bbf819fcbfb90066f3bf0a9f61a6006e5eff605f2df9bf10e4693f94a6030`, estimación máxima 208,144 s. Compileall, Ruff focal, OpenSpec strict y `git diff --check`: PASS. Ruff global conserva sólo el F401 basal `math` en el test Clean2D. No se repitió la suite monolítica. El inventario de MOL cuenta sólo `.mol`, pues la inspección real encontró `templates/__init__.py` como dato que no debe confundirse con una plantilla.
- Push normal a `fix/beta1-appimage-graphics`: commit `db48d71574850dc7c7c72961e34f5fc782ff3e4a`, remoto verificado. Actions #39809759478: **2.582 passed, 22 skipped, 0 failed**, 2.604/2.604 node IDs y ocho shards completos (máximo 295,104 s); Windows smoke PASS. La conclusión del workflow fue `cancelled` porque `flatpak-smoke` agotó 10 min instalando `flatpak-builder` mediante apt lento, antes de ejecutar validación Flatpak; no es una falla pytest. No se repitió ese job exacto.
- Archivos del cambio: `.github/workflows/build-preview.yml`, `AGENT_REPORT.md`, `architecture/modules.yml`, `chemuson.spec`, `openspec/changes/repair-beta1-appimage-graphics/{tasks.md,validation.md}`, `packaging/pyinstaller/runtime_filter.py`, `packaging/release/validate_appimage.py`, `src/chemuson/{__main__.py,gui/packaged_graphics_smoke.py}`, `tests/ci/expected_pytest_nodeids.txt`, `tests/test_appimage_validation.py` y `tests/test_linux_distribution_scripts.py`. Se limita commit/push normal a `fix/beta1-appimage-graphics`; no hay merge, PR, tag, Release o publicación. AppImage original y refs de release preservadas. **NO-GO** hasta package/provenance exactos y aceptación manual.

## Carrera del smoke gráfico y corrección del harness — 2026-10-22

- El run diagnóstico [Build Preview #39867831993](https://github.com/PJGV333/Chemuson/actions/runs/39867831993), SHA `7b1c450321567fbe4903393ee530be87caee102c`, confirma que el plugin XCB y OpenGL sí inicializan: contexto 4.5 Core, llvmpipe/Mesa 23.2.1. Falló la escena compleja con 24 átomos/25 enlaces en el input pero renderer/scene vacíos (`vertices=0`, `stage=scene_empty`); Windows y Flatpak pasaron. El job no llegó a provenance ni upload.
- Se demostró el origen: la fixture 2D inicia el timer de sincronización 3D con debounce 180 ms, y el job automático vaciaba/reemplazaba las escenas 3D que el smoke inyecta. El síntoma dependía del timing. La corrección es sólo de harness: detener el timer y hacer no-op el scheduling automático en la instancia efímera del smoke, dejando intacto el comportamiento productivo. Se añadió un test focal.
- PyInstaller local construido con Python 3.11/CI dependencies y probado con Xvfb Ubuntu 21.1.4 + Mesa 23.2.1/llvmpipe: 2D visible, OpenGL 4.5 Core, escena simple 11.376 vértices/2.849 muestras cambiadas, compleja 31.464/2.794, cierre limpio. El validador congelado también pasó en Xvfb Ubuntu con Mesa del host y entorno de la app sin `LD_LIBRARY_PATH`. Evidencia `/tmp/chemuson-ci-compatible-py311/fixed-ubuntu-mesa-*`; no es un artifact AppImage.
- Actions `test` #39867829904 sobre SHA `7b1c450…`: 2.606/2.606 node IDs; 2.584 passed, 22 skipped, 0 errores; 8/8 shards, máximo 262,03 s; Windows smoke PASS. El nuevo test aún no estaba en ese SHA. La colección actualizada es 2.607 con plan 8 shards válido, hash `02cb5ad4442c263c6218b0517cde9c82db4c9a46f49149bfa52f19d992d4d305`. Local: 25 packaging focus, 283 arquitectura, 10 contratos de sharding/workflow; compileall, Ruff focal, OpenSpec strict y diff-check PASS. Ruff global retiene sólo el F401 basal `math`.
- La corrección del harness y su regresión se publicaron en `7c7a02c51c2af5d32b320839b77d544a0271af1c`; los refs `fix/beta1-appimage-graphics` y `release/v0.3.0-beta.1-graphics-rc-prep` apuntaron al mismo SHA candidato al validar Build Preview. El ref RC es nuevo/autorizado; refs preexistentes intactas.

## AppImage beta.1 validado — 2026-10-22

- Build Preview [#39869114647](https://github.com/PJGV333/Chemuson/actions/runs/39869114647) finalizó **success** con source SHA `7c7a02c51c2af5d32b320839b77d544a0271af1c`, rama `release/v0.3.0-beta.1-graphics-rc-prep`, versión `0.3.0-beta.1`, `publication=false`. Source validation, Windows portable/installer, Linux AppImage Type 2, Flatpak y reporte pasaron.
- AppImage descargable: [artifact 12465108715](https://github.com/PJGV333/Chemuson/actions/runs/39869114647/artifacts/12465108715), `Chemuson-v0.3.0-beta.1-preview-7c7a02c5-linux-x86_64.AppImage`, 175.350.976 bytes, SHA-256 `6f9e8205820c8662fca316fb9312590d2236ab29d6ba93a5ad6689922c26619e`. Report artifact 12465103049; `checksums.sha256` y provenance verificadas contra el paquete, `AI\x02`, metadata updater vacía.
- Gate gráfico del Build Preview: XCB + Xvfb + llvmpipe/Mesa 23.2.1, OpenGL 4.5 Core, ventana visible/2D, simple (9 átomos, 11.376 vértices), compleja (24 átomos, 31.464 vértices), cierre limpio. Descarga extraída localmente sin FUSE, `AppRun --version` correcto y GUI congelada aprobada de nuevo bajo Xvfb/Mesa 26 host. Evidencia en `/tmp/chemuson-preview-39869114647-download/`, `...-extracted-appimage-graphics/` y `/tmp/chemuson-preview-run-39869114647.log` (SHA-256 `3c882ad81640a8a25d74ea2604b7fe6ece01681a1d6856891cd4ecc945f9ff3a`). El original permanece intacto: SHA `5559e28117d576b1b52249dc395aa42abd48b9cbc4bb2f84c483efdf8a643ea1`.
- Test workflow [#39869114633](https://github.com/PJGV333/Chemuson/actions/runs/39869114633), mismo SHA: 2.607/2.607 node IDs, **2.585 passed, 22 skipped, 0 failed**, ocho shards completos, máximo 269,215 s; Windows y Flatpak smoke PASS. Un run duplicado concurrente #39869114496 tuvo un shard con timeout a 302 s (422/439 IDs) y `flatpak-smoke` cancelado durante apt; su log/reporte se preservó. El mismo SHA dispone del run completo verde #39869114633, no se elevó ningún timeout ni se repitió el shard fallido.
- Cambios del seguimiento: `src/chemuson/gui/packaged_graphics_smoke.py` inhibe scheduling automático sólo en la ventana del harness; `tests/test_appimage_validation.py` añade regresión y `tests/ci/expected_pytest_nodeids.txt` incorpora el ID nuevo. Documentación actualizada en `AGENT_REPORT.md`, `docs/release/{0.3.0-beta.1.md,PREVIEW_BUILDS.md,manual-acceptance-0.3.0.md}` y OpenSpec `repair-beta1-appimage-graphics/{design.md,tasks.md,validation.md}`. No se añadió dependencia ni se tocó comportamiento químico, renderer productivo, GUI funcional ni persistencia.
- Estado: AppImage **listo para aceptación manual**, no aceptado por el propietario. CachyOS/KDE/Wayland, instalación/arranque interactivo, dibujo 2D, Clean2D, uso manual del visor y cierre permanecen `NOT TESTED`. No hubo merge, PR, tag, GitHub Release ni publicación; no se modificaron ramas de release preexistentes ni timeouts.
- Verificación local posterior a la actualización de evidencias: 39 tests de packaging/Linux/workflow contracts, 283 de arquitectura; OpenSpec strict, compileall, `git diff --check` y Ruff focal PASS. Ruff global reporta únicamente el `F401 math` basal ya documentado. El reporte documental se registra después del SHA candidato; no cambia el source SHA del artifact ni mueve el ref RC.

## Seguimiento: causa raíz del visor 3D vacío y build de diagnóstico (2026-10-22)

- **Causa raíz demostrada** (no presuposición de OpenGL): el flujo normal 2D→3D del AppImage pedía conformeros vía `rdkit_safe._run_worker_stream`, que en binario PyInstaller congelado ejecutaba el propio ejecutable GUI con argv inválidos (`exit 2`, argparse) y, aun usando el worker interno de flujo continuo, los eventos NDJSON se escribían a `sys.stdout` en vez del archivo de respuesta (0 bytes). El `paintGL` reportaba `render_requested` con escena vacía y enmascaraba el estado de fallo del dock. Evidencia controlada R1–R4 en `/tmp/chemuson-3d-rootcause-repro/`: fuente ok=true (mmff94, −1.3368570635291517, 7 etapas); R2 exit 2; R3 modo interno no-stream ya devolvía posiciones (RDKit empaquetado sano); R4 respuesta 0 bytes. Clasificación B→C: worker congelado falla → nunca hay geometría que publicar; D/E descartados (ejes XYZ se dibujaban).
- **Correcciones** (commit `6a6342f93dfd4a3d1d5ad706aea1fbaeef36e9fe` en `fix/beta1-appimage-graphics`): rama congelada `_run_worker_stream_frozen` (lanzador del worker interno + tail con manejador persistente del archivo de respuesta, semántica de eventos idéntica), enrutamiento `_EVENT_STREAM` en `_rdkit_worker.main()`, guardado de `render_requested` a escenas no vacías, smoke de flujo normal congelado `geometry3d/flow_smoke.py` (flag oculto + `CHEMUSON_GEOMETRY_FLOW_SMOKE=1`) y hiddenimport en `chemuson.spec`. Catálogo `architecture/modules.yml` actualizado (M19→M05 solo en modo de validación privado). Sin cambios en Clean2D, persistencia, estereoquímica ni identidad molecular; no se eliminaron módulos de producción por nombre.
- **Build de diagnóstico separado de la distribución pública**: nuevo `packaging/release/diagnostic_build.py` y `BUILD_TYPE=diagnostic` en `build_appimage.sh`; conserva versión canónica, SHA exacto, worktree limpio, SHA-256 y provenance; prohíbe ramas `release/**`, sidecars de actualizador y nombres sin marcador `diagnostic`; `publication=false`, `distribution=none`, nunca publica. El validador oficial `validate_appimage.py` acepta el tipo `diagnostic` y ahora incluye el paso `geometry_flow_smoke` (exige `ok=true` en el binario congelado).
- **Rebuild limpio y validación**: PyInstaller `--clean` sin cachés (log `R5_pyinstaller_clean_build.log`); R4b sobre el binario nuevo: 8 eventos NDJSON en el archivo de respuesta, `done ok=true`, 3 posiciones. AppImage Type 2 diagnóstico `Chemuson-v0.3.0-beta.1-diagnostic-6a6342f9-linux-x86_64.AppImage`, 334.189.760 bytes, SHA-256 `3ecd83bcf098b955e9386b2c8cb63100619e7e2094042829cba40d320233da04`, construido en CachyOS desde el SHA exacto en worktree limpio; provenance + `checksums.sha256` en `dist-appimage-diagnostic/`. Validación oficial completa PASS (iconos, worker RDKit/descriptores, ChemName 9 templates/6 nombres, gate gráfico XCB/Xvfb/llvmpipe, smoke de flujo geométrico congelado ok=true, versión interna, `embedded_update_information` vacío). El host no tiene `xvfb-run` empaquetado; se reutilizó el Xvfb Ubuntu extraído en sesiones previas vía wrapper PATH (`/tmp/chemuson-xvfb-local-bin`), sin instalar paquetes del sistema.
- **Verificación focalizada** (sin suite completa durante builds, según alcance acordado): `tests/test_rdkit_live_stream.py` 16/16 con 3 regresiones de worker congelado; suites de arranque/geometry3d/rdkit/viewport3d 192 passed/9 skipped; compchem dock y apagado 60 passed/1 skipped; arquitectura 283 passed; contratos packaging/preview 24 passed; compileall y Ruff focal PASS.
- **Estado**: artefacto diagnóstico listo para **aceptación visual del propietario** (abrir desde Dolphin en KDE/CachyOS, dibujar 2D, generar conformero, ver 3D, cerrar). No distributable como público: es variante de diagnóstico sin canal de actualización. Sin merge, tag, Release ni publicación; ramas `stabilize/*`, `release/*-prep` y `main` intactas.

## Seguimiento: integración en stabilize y simplificación de pruebas/builds (2026-10-22)

- **Aceptación manual del propietario (CachyOS):** AppImage de diagnóstico `3ecd83bc…` (SHA fuente `6a6342f9…`) abre desde Dolphin, editor 2D y dibujo funcionales, **visor 3D correcto con moléculas complejas incluida la cafeína; el visor 3D vacío queda resuelto visualmente**. Aceptación inicial registrada en `docs/release/manual-acceptance-0.3.0.md`; resto de la matriz `NOT TESTED`.
- **Etapa A — integración autorizada:** `git fetch` + worktree limpio + `stabilize/v0.3.0-beta.1` (`78b0139d…`) antecesor de `fix/beta1-appimage-graphics` (`bb53ba2f…`), 11 commits, 0 divergencia; `git merge --ff-only` y push. Ambos refs recuperables. Sin reescritura, sin force-push, `main`/`release/*-prep`/RC antiguas intactas. Árbol integrado idéntico (`d9bec2ad…`).
- **Etapa B — política A/B/C de pruebas:** `test.yml` sin triggers `push`/`pull_request` (solo `workflow_dispatch`); jobs/shards fail-closed sin cambios; ninguna rama protegida ni checks obligatorios referenciaban esos jobs (consultado por API antes del cambio). Nueva `docs/testing/AGENT_TESTING_POLICY.md` (pruebas proporcionales, verificación local previa al push con registro de entorno/SHA, auditoría extraordinaria, auditoría local con el mismo sharder). Manifiesto de node IDs actualizado a 2610 con los 3 IDs nuevos; plan local verificado (2610 == colección). Contratos CI/packaging 49/49; verificación de que ningún run `test` se disparó tras el cambio.
- **Salidas de build:** `CHEMUSON_OUTPUT_DIR` en `build_appimage.sh`/`build_flatpak.sh`/`build_linux_all.sh` (+ `--distpath/--workpath` de PyInstaller), defaults conservados; `.gitignore` ampliado; manifiestos históricos trackeados conservados. Prueba local: AppImage generado en `/tmp/chemuson-out-check/dist-appimage`, repositorio limpio; el control fail-closed rechazó un build diagnóstico desde rama `release/**-prep`.
- **Build Preview de la beta integrada:** run [#39881978237](https://github.com/PJGV333/Chemuson/actions/runs/39881978237) desde `release/v0.3.0-beta.1-integration-rc2-prep` (SHA exacto `7d935669300053ee222fc664444bc00a37e558c9`, `publication=false`), success en los cuatro formatos **sin suite completa**; smoke esencial 2D→3D congelado pasado en Windows y AppImage. Artefactos (artifacts 12470718764/12470713964/12470444731/12470489974, reporte 12470524536), descargados y verificados: AppImage `5611d2699ee16f436e39dbda2a777dd22dd04c2f6bac9d605ea8021ffd93e22e` (Type 2 `AI\x02`), Windows portable `9871633fa5ceae4f074e8a8be5abe57646c76ba6abe02513142f09e127bdd85a`, instalador `1771cc9b5d0485051e9bb5935e381da79c5f7abe0c88ad9c493757ebd51807e0`, Flatpak `458d6e0f151790d51ab55c72168043a8e72d5b7913cb5bae49339a82686e0482`; provenance con `git_sha=7d935669…` en los cuatro. El run previo #39881197410 (SHA `201a81cb…`) pasó pero quedó superado por un commit solo-pruebas; conservado como historial.
- **Cambios:** `.github/workflows/test.yml`, `packaging/linux/{build_appimage,build_flatpak,build_linux_all}.sh`, `.gitignore`, `docs/testing/AGENT_TESTING_POLICY.md`, `tests/ci/expected_pytest_nodeids.txt`, OpenSpec `simplify-beta1-build-test-pipeline`, documentación de release. Sin cambios químicos, de GUI, de renderer, de persistencia ni de políticas de actualización/seguridad; ninguna prueba eliminada.
- **Estado:** `stabilize/v0.3.0-beta.1` en `7d935669…` (más commits solo-documentales posteriores, que no alteran el source SHA probado del preview). Sin merge con `main`, sin tag, sin GitHub Release, sin publicación. La publicación de `0.3.0-beta.1` sigue pendiente de la aceptación final y de la auditoría de seguridad.

## Integración final y preflight de beta pública (2026-10-23)

- El propietario autorizó integrar stabilize en `release/v0.3.0-beta.1-prep`. Tras fetch se verificó ancestro `61f7647b…`, 29 commits ahead/0 behind, árbol limpio y ninguna operación incompleta. Fast-forward-only y push normal completados en `d808070fcf8e9efb1caf2e8a3fb6f663653b69a1`; árbol coincide con stabilize. `main` intacta (`f0fde603…`).
- Baseline en `d808070f…`: compileall PASS; collect-only 2.624; arquitectura 283/283; pruebas focales de archivo, seguridad, AI, worker, release y versiones 220/220; smoke source RDKit CCO→3D PASS (MMFF94, energía −1.336857 kcal/mol); OpenSpec strict PASS. La suite completa no se ejecutó por la política bounded vigente; Ruff conserva sólo el F401 basal `math` del test Clean2D. Evidencia de baseline íntegra bajo `/tmp/chemuson-beta1-publication-baseline/`.
- Se auditó de forma focal archivos/persistencia, subprocess/workers, Assistant y secretos, updater, dependencias y protección GitHub. No se encontró una ruta confirmada de ejecución de datos como código ni exposición de credenciales; no es pentest. Requisitos resueltos por pip-audit: 13 dependencias, Pillow 13.0.0, cero avisos. El entorno local tiene Pillow 12.3.0 y alertas conocidas, pero `src/` no importa PIL y `chemuson.spec` no lo fuerza; confirmar el CArchive del candidato exacto. Dependabot está deshabilitado y Code Scanning no tiene análisis.
- Matriz de propietario no elevada: aceptación diagnóstica de 2D/3D y capturas de aminas no son aceptación de paquetes. Datos/P0 y retests P1 de iconos, worker RDKit y ChemName en artifacts exactos permanecen pendientes. El preview automático #39893346523 se canceló antes de producir paquetes para incorporar la nota pública curada; no es evidencia de build.
- API GitHub: cero rulesets; rama prep no protegida; sin protección `v*`; sólo existe entorno `github-pages`, sin reviewers; `beta`/`flatpak-beta` no configurados. Workflow de release sigue tag-only y con gates/permisos existentes; se configuró para utilizar `docs/release/0.3.0-beta.1-public.md`. La ausencia de protección externa `v*`/entornos y la aceptación manual incompleta determinan **NO-GO para tag/publicación**.
- La contradicción de `AGENTS.md` con `docs/testing/AGENT_TESTING_POLICY.md` se registró como propuesta de reconciliación, sin editar la política normativa, reactivar pytest masivo ni debilitar gates. `main`/`gh-pages`/tags no se tocaron.
- El Build Preview candidato se ejecuta después del commit documental final. Su resultado, source SHA, artifact IDs y hashes se reportan al propietario sin otro commit posterior que altere el SHA que deben acreditar los paquetes.

## Cierre de auditoría Pillow/Flatpak y evidencia de preview beta.1 (2026-10-23)

- Rama aislada `release/v0.3.0-beta.1-security-prep`, source de los paquetes `e4710b938f0096ff2d02f35010117bb9a6ed8286`. Build Preview [#39900808044](https://github.com/PJGV333/Chemuson/actions/runs/39900808044): source validation, Windows portable/installer, AppImage Type 2, Flatpak y reporte `success`; `complete=true`, versión `0.3.0-beta.1`, `publication=false`.
- Artifacts exactos: Windows portable [12479081901](https://github.com/PJGV333/Chemuson/actions/runs/39900808044/artifacts/12479081901), SHA-256 `d107a43dadb64c137dafb6e0278cc38118e2b911559c411654034ca458846754`; Windows setup [12478962316](https://github.com/PJGV333/Chemuson/actions/runs/39900808044/artifacts/12478962316), `9859c922b2be0707a38afdb3c2d316b8d7125a0c516c6d4dc25e57d9e3c58f64`; AppImage [12478253483](https://github.com/PJGV333/Chemuson/actions/runs/39900808044/artifacts/12478253483), `4abb85948b3c4eccd41d51340cded2469cf7e8b5a3d04ce5eca1bbfc53009169`; Flatpak [12478758199](https://github.com/PJGV333/Chemuson/actions/runs/39900808044/artifacts/12478758199), `828faf67f74496040594fa396530be0c1e2af92271b9eb9f6ab226e45d2556c3`; report [12478957557](https://github.com/PJGV333/Chemuson/actions/runs/39900808044/artifacts/12478957557). All checksums, provenance, sizes, source SHA, branch, version and `publication=false` were checked against downloaded files/manifests.
- Auditoría del contenido descargado: CArchive Windows portable y AppImage con cero entradas top-level `PIL`/`Pillow`; Flatpak OSTree tree sin `site-packages/PIL` ni distribución Pillow. Pillow 13.0.0 continúa resolviéndose transitivamente sólo en build PyInstaller por metadata de RDKit; OSV sin advisories para esa versión en consulta 2026-10-23. Recursos legacy `rdkit/sping/PIL` no son el paquete Pillow. La protección del hogar Flatpak está estrechada a `home/.chemuson:create` y `home/.config/Chemuson:create`; `--share=network` persiste con advertencia de transmisión remota.
- OpenSpec de seguridad, matriz manual, PREVIEW_BUILDS y notas beta registran run/artifact IDs/checksums y resultados. `DIST-07` (portal Flatpak instalado), P0/P1 y GUI/instalación del propietario permanecen `NOT TESTED`; build/package smoke no equivale a aceptación manual. Protecciones externas `v*`, environments `beta`/`flatpak-beta` y validación de sidecars oficiales updater siguen pendientes.
- Dictamen **NO-GO para tag, GitHub Release o despliegue público**. `main` y `release/v0.3.0-beta.1-prep` permanecen sin cambios; no se creó tag/Release/despliegue ni se ejecutó pytest completo o `test.yml`. El seguimiento posterior al preview sólo actualiza registros documentales y conserva el source SHA al que pertenecen los binarios.
- Archivos de este seguimiento documental: `AGENT_REPORT.md`, `docs/release/{0.3.0-beta.1.md,PREVIEW_BUILDS.md,manual-acceptance-0.3.0.md}` y `openspec/changes/harden-beta1-flatpak-dependencies-and-sandbox/{tasks.md,validation.md}`. No hay cambios de código funcional/dependencias/arquitectura adicionales en este seguimiento.
- Verificación tras registrar los resultados: OpenSpec estricto PASS, `python -m compileall -q src tests tools packaging` PASS, pruebas focalizadas de contratos Flatpak/distribución/preview/AppImage/RDKit/ChemName **58 passed in 3.23s** y `git diff --check` PASS. No se ejecutó pytest completo ni `test.yml`. Una invocación inicial de pytest apuntó a `tests/test_flatpak_contract.py`, que no existe; se corrigió la lista a rutas presentes y el grupo focal pasó sin modificar código.

## Preflight de publicación pública beta.1 — 2026-10-24

- Baseline antes de cambios, rama `release/v0.3.0-beta.1-security-prep`, SHA `df27d627`: `git status --short` salida vacía (exit 0); `python -m compileall src tests tools packaging` exit 0; `pytest --collect-only -q` exit 0, **2.630 tests collected in 0.86s**; Ruff focal exit 1 por el único F401 basal `math` en `tests/test_clean2d_para_disubstituted_aromatic_layout_v1.py:3`. La suite completa `pytest -q` no se ejecutó por instrucción explícita del propietario; se respetó también la política bounded vigente.
- Verificación Git previa a integración: origin prep `08a90c199f526639453a8ae8b82da957a1458d08`; rama security `df27d627` = 4 commits ahead / 0 behind. Se guardó ref local recuperable `checkpoint/beta1-security-pre-publication-20261024`. Fast-forward local sin conflictos; commit documental `85fa4ed2` y push normal a prep completados antes de Build Preview #40144590463.
- El propietario reporta evaluación manual limitada: AppImage Linux (2D+3D); Flatpak Linux (2D+3D+Live MM/MMFF94); Windows portable (2D+3D+Live MM/MMFF94); Windows installer instalado/ejecutado y documento molecular complejo abierto/visualizado 2D/3D. No entregó artifact IDs, SHA, checksums, SO exacto ni capturas. La matriz registra testimonio sin atribuirlo a un paquete exacto; otros casos quedan NOT TESTED y los históricos no se borran.
- Dry-run de dependencias para Python 3.11 con `requirements.txt` + PyInstaller resolvió 12 distribuciones; OSV `querybatch` del 2026-10-24 devolvió cero advisories para las versiones consultadas, incluida Pillow 13.0.0 (transitiva de RDKit, excluida de CArchive). Dependabot alerts están deshabilitadas y Code Scanning no tiene análisis; no se informa ausencia de alertas de esos servicios como PASS ni se afirma pentest.
- GitHub `default_workflow_permissions=read`; workflow `release.yml` declara `contents: read` por defecto y concede `contents: write` sólo a Release/publicación Flatpak. Ruleset activo `v*` (ID 25801369, creación/actualización/borrado; bypass sólo usuario propietario PJGV333) y environments `beta`/`flatpak-beta` configurados con reviewer propietario, patrón `v*-beta.*` y `can_admins_bypass=false` (`prevent_self_review=false`). Secrets de firma Flatpak están definidos a nivel repo (valores no consultados). Versiones fuente `0.3.0-beta.1` coherentes; AppStream date actualizado para publicación 2026-10-24.
- Preflight final local: **103 tests focales pasaron en 5.99s** (release/version/preview/AppImage/Flatpak/RDKit/ChemName), tres OpenSpecs strict, compileall, AppStream, release version policy, manifiesto Flatpak y `git diff --check` PASS. Ruff focal conserva únicamente el F401 basal `math`; no se ejecutó pytest completo.
- Build Preview #40144590463 completado correctamente para SHA `85fa4ed2bd0afe1d31953440228fb73a69b54e7e`, `complete=true`, `publication=false`. Artifact IDs/hashes: Windows portable #12579789321 `d0fb4c8e17eb645587ba43d14bb5204ef88dcdc3478eb933f766530c287213c5`; Windows installer #12579674468 `02dcedbd84e2ced93f4b1dc17e0af569240f43d85897510de7028813ab8a2e81`; AppImage #12580420618 `e5f27656b598b7479e350a1e4d6cbd242120eb9e883146a0e11f574cebeb9d95`; Flatpak #12580073877 `1a71cde8f18cbfa85cc4b8b4f3113c37f5f693abcb85981a567dcf8a00fd8866`; report #12580505627. SHA-256/checksums, provenance identity and sizes independently verified. Windows/AppImage frozen smoke reports `pillow_archive_entries=[]`; AppImage GUI 2D/3D and 2D→3D smokes passed; exact Flatpak bundle OSTree checkout contains no Pillow package/metadata. Preview artifacts remain temporary and are not official assets.
- **Bloqueo posterior al tag (2026-10-25):** el commit de docs se creó con subject `[skip ci]` para evitar el workflow manual completo; inadvertidamente el token impidió el push-trigger de `release.yml` al publicar tag `v0.3.0-beta.1`. No apareció run del workflow (`gh run list` comprobado) y `gh workflow run release.yml --ref v0.3.0-beta.1` devolvió HTTP 422 porque no existe `workflow_dispatch`. El tag apunta al SHA verificado `85fa4ed2…`; no mover, borrar ni recrear. No hay GitHub Release, paquetes oficiales, sidecars updater ni publicación Flatpak. Se detuvo aquí; hace falta decisión del propietario para recuperación permitida. No se ejecutó pytest completo.

## Diagnóstico del gate de arranque del preview beta.4 — 2026-10-26

- Sobre el SHA base `32ea9f05045a771874ec5e525e301bf855e8e9f6`, el propietario reportó Build Preview #40371397035 con 220 passed y un fallo en `tests/test_application_startup_non_qt.py::test_startup_success_order`. La API del run respondió HTTP 504 desde este entorno; el resultado remoto se atribuye al reporte del propietario. Localmente el nodo reproduce exactamente `NameError: _application_icon_path` seguido por `AttributeError` al no tener el mock `crash_reporter.write_crash_log`.
- Se corrigió únicamente el harness AST no Qt: path temporal presente, `QIcon` fake no nulo, mocks y asserts estrictos de orden para aplicación/ventana con el mismo icono, más caso de recurso ausente y tratamiento existente `FileNotFoundError`→crash log→QMessageBox. Los casos genéricos previos de error de arranque no se relajaron. No se modificó producción ni la lógica gráfica. Commit local candidato `2a629aac1355d96f8885c6ccdc05c7e1136d00d5`.
- Validación focal en ese SHA: startup + branding + packaged icon smoke **22 passed**; compileall, Ruff focal, OpenSpec strict y `git diff --check` PASS. No se ejecutó la suite completa.
- Al verificar la colección completa sin ejecutar tests (2.653 node IDs), el manifiesto del SHA base tenía 2.630; se incorporó sólo el nuevo node ID del caso solicitado (2.631). La colección contiene además 22 IDs ya presentes en otros archivos previos y ausentes del manifiesto. No se amplió el manifiesto con esos IDs fuera de alcance ni se alteraron snapshots/catálogos para enmascarar la discrepancia. El full-suite `test.yml` no se ejecutó; si la colección completa es un check obligatorio, solicitar al propietario una decisión separada para reconciliar esa deuda preexistente.
- `gh auth status` sigue sin sesión. El push normal de prueba (`git push --dry-run`) falló antes de escribir remoto con `could not read Username for 'https://github.com'`. No se abrió PR ni se inició Build Preview nuevo; los cuatro paquetes corregidos no se han construido. No crear tag/Release ni integrar hasta disponer de push autorizado, confirmar todos los jobs/artifacts y recibir aceptación manual de los paquetes exactos.

## Cierre de la campaña de migración nativa a Rust — 2026-12-27

- Rama `migration/rust-core`, sin publicar nada: ni *push*, ni *merge*, ni etiquetas, ni
  *releases*. `main` intacta. HEAD al empezar la sesión: `f7b99020`; al cerrarla, `2243c4b5`.
  Los cambios de esta sesión tocan sólo `native/`, `docs/rust-migration/` y
  `openspec/changes/native-rust-desktop/tasks.md`; **no se tocó `src/chemuson/`**.
- **Defecto grave del propio banco de pruebas, corregido antes de ejecutarlo.**
  `examples/medidas.rs` apuntaba el servicio químico a su propio ejecutable sin atender el
  argumento `--servicio-quimico`, de modo que cada petición volvía a lanzar el banco entero.
  Comprobado dentro de `systemd-run --user --scope -p TasksMax=24 -p MemoryMax=3G -p
  CPUQuota=200%` con límite de 18 s: 0 bytes en la salida y pánico en la inserción, con el árbol
  de procesos contenido sólo por el tope del ámbito. Corregido en `39eddf48` y vigilado por
  `crates/chemuson-desktop/tests/servicio.rs`, que exige respuesta en modo servicio, ningún hijo,
  ninguna escritura y cierre limpio.
- **Controles pasados, con sus órdenes exactas** (equipo del propietario, Ryzen 9 7950X,
  CachyOS, Wayland, `rustc 1.97.1`):
  - `cargo test --workspace` desde `native/`: **142 pruebas, 0 fallos** (eran 137 al empezar).
  - `cargo fmt --all --check`: sin diferencias.
  - `cargo clippy --workspace --all-targets`: 5 avisos, **todos anteriores** y en
    `chemuson-chemistry/src/naming/`. Los tres que trajo esta tanda se corrigieron (`eaef1fff`).
  - `native/packaging/comprobaciones/sin-python.sh`: **19 comprobaciones, todas bien**.
  - `chem/bin/python -m pytest tests/architecture/ -q`: **283 pruebas, 0 fallos**.
  - `tools/benchmark_python_baseline.py --backend python|rust --mode directo`: las dos columnas
    de Python, medidas hoy en el mismo equipo que la nativa.
- **Desviación que hay que declarar.** La compilación cruzada a Windows, que figuraba como «pasa
  `cargo check` sin errores», **no estaba comprobada**: el código de salida se había leído de una
  tubería (`cargo … | tail`), que devuelve el de `tail`. Pedida en limpio, falla con `can't find
  crate for core` porque el objetivo `x86_64-pc-windows-gnu` no está instalado en esta máquina.
  **No se instaló** —tocaría la configuración del propietario— y la afirmación se corrigió en
  `NATIVE_VALIDATION.md`, `NATIVE_FEATURE_MATRIX.md` e `INFORME_FINAL.md`.
- **Divergencia química deliberada, documentada y probada.** El benceno dibujado con cuñas daba
  cuatro carbonos con valencia 2,5 y la fórmula C12H14, en contra del InChI del propio documento.
  Ahora, cuando la suma de valencias sale fraccionaria, se cuentan las líneas dibujadas: C12H18 y
  ningún aviso. La versión en Python sigue dando 2,5 y C12H14, así que es una **diferencia a
  favor de la química**, no una regresión disimulada (`efa4fdf8`, prueba
  `a_benzene_drawn_with_wedges_keeps_its_hydrogens`).
- **Catálogo de módulos.** `architecture/modules.yml` describe el paquete de Python; los *crates*
  nativos no tienen entrada en él y no la necesitan mientras nada de `src/chemuson/` los importe.
  No se añadió ninguna excepción temporal ni se modificó el catálogo.
- **Documentos privados.** Los catorce `.cmsn` del propietario se analizaron en copia, fuera del
  repositorio; los originales no se modificaron y su contenido no se publica. No hay ninguno en
  los commits, ni binarios, ni entornos, ni dependencias descargadas.

---

# Decisión de diseño — las proyecciones declaran estereoquímica (campaña D1–D13, fase D10)

**Rama** `migration/rust-core`. **Fecha** 2026-12-28.

## Qué se cambió

Hasta ahora ChemUSON no leía la estereoquímica de una proyección de Haworth
ni de una de Fischer. Era una decisión tomada a propósito en una campaña
anterior, escrita en `native/crates/chemuson-desktop/tests/proyecciones.rs`:
«una cruz de Fischer dibujada con trazos lisos no lleva cuñas, así que no
declara R ni S», y «ninguna [plantilla] lleva capa estereoquímica, y es
correcto».

Al auditar los azúcares para D10 resultó que esa decisión hacía que **la
α-D-glucosa y la β-D-glucosa fueran la misma molécula para el motor**: las
dos daban `WQZGKKKJIJFFOK-UHFFFAOYSA-N`, glucosa sin configuración. Lo mismo
la β-D-ribosa y la proyección de Fischer de la D-glucosa.

Una proyección **sí** declara la configuración: para eso existe el convenio.
Se ha cambiado la decisión y ahora se lee, levantando el dibujo al espacio
antes de mandarlo al motor químico (`chemuson-chemistry/src/projection.rs`).
La comprobación es contra los descriptores de libro de cada azúcar, uno a
uno, y las cuatro plantillas salen exactas; el detalle está en
[`docs/native-development/SCIENTIFIC_VALIDATION.md`](docs/native-development/SCIENTIFIC_VALIDATION.md).

## Qué implica

- Tres pruebas que fijaban la decisión anterior se han reescrito con la
  nueva, con el porqué dentro. No se han rebajado: la que comprobaba que una
  cruz suelta no declara nada **sigue** comprobándolo, y hay dos pruebas
  nuevas, una contra los descriptores de libro y otra de que un dibujo plano
  corriente no se vuelve estereoquímico por este camino.
- **Un documento antiguo con una Haworth o una cadena de Fischer pasa a
  declarar lo que su dibujo dice.** El archivo `.cmsn` no cambia; cambia lo
  que el motor lee en él. Es lo correcto químicamente, pero es un cambio de
  lectura sobre documentos que ya existen, y por eso queda anotado aquí.
- Las conformaciones —silla, bote, caballete— se siguen sin leer, y una cruz
  suelta tampoco: hacen falta dos cruces encadenadas.

## Lo que se pide al propietario

Nada bloquea el trabajo. Es una decisión de diseño que se ha tomado con
evidencia y que se señala por si quiere revisarla: si prefiere que las
proyecciones sigan sin declarar configuración, la lectura se desactiva
quitando la llamada a `projection::spatial` en `prepare::payload`.

---

# Decisión de diseño: el marco geométrico de las proyecciones (R8)

**Fecha**: 28 de diciembre de 2026. **Rama**: `migration/rust-core`.
**Commit**: `a48b86d2`.

## El problema

La lectura de una proyección de Haworth o de Fischer se hacía contra la
vertical **de la pantalla**: sustituyentes «arriba» y «abajo» medidos contra
el eje Y del documento, cruces de Fischer detectados por enlaces horizontales
y verticales. Girar el dibujo —una decisión puramente estética— hacía que la
proyección dejara de reconocerse, y con ella desaparecía la estereoquímica
que el usuario no había declarado explícitamente en ningún sitio.

## Las dos salidas posibles

1. **Guardar la configuración semántica en el documento**: que el usuario, o
   la plantilla, declare los descriptores, y que el dibujo sea sólo dibujo.
2. **Leer el dibujo en sus propios ejes**: deducir el marco de la propia
   figura, de modo que la lectura no dependa de la orientación en la hoja.

## Lo que se ha hecho, y por qué

Se ha hecho la **segunda**, y la primera queda anotada como posible mejora.
Razones:

- El formato `.cmsn` no guarda hoy descriptores declarados, y añadirlos
  obligaría a decidir qué pasa con los documentos antiguos que ya tienen
  Haworths dibujadas: o se quedan sin configuración, o hay que deducírsela
  **igualmente** del dibujo. La deducción hace falta de todos modos.
- Una proyección de Haworth *es* una convención gráfica: lo que declara la
  configuración es el dibujo. Leerlo en sus ejes es leer la convención, no
  inventar nada.

El marco sale así: el eje largo del anillo por componentes principales de sus
vértices, el frente por el lado del centro de los enlaces gruesos, y el
tercer eje por giro de noventa grados con la mano fija. Al fijar la mano, un
giro conserva los descriptores y una reflexión da el enantiómero, que es
justo lo que la química pide.

## El falso positivo, cerrado

Para que un anillo cualquiera no declare configuración por llevar un enlace
grueso y unos sustituyentes verticales, se exige además que el anillo esté
**aplastado**: anchura ≥ 1,3 × altura. Un hexágono regular da 0,87 de punta y
1,15 de lado, y no pasa; las plantillas dan 2,0 la piranosa y 1,85 la
furanosa. Hay prueba con el hexágono en sus dos orientaciones.

## Lo que se pide al propietario

Nada bloquea el trabajo. Si prefiere la primera salida —configuración
declarada en el documento—, es un cambio de formato y necesita su decisión.

---

# Registro de la validación final (campaña D1–D13)

**Fecha**: 28 de diciembre de 2026. **Equipo**: AMD Ryzen 9 7950X, 61 GiB,
CachyOS, rustc 1.97.1. **Rama**: `migration/rust-core`, cabeza `f758d7a1`.
Sin `push`, sin `merge`, sin etiquetas, sin tocar `main`.

| Orden | Código | Resultado |
| --- | ---: | --- |
| `cargo build --workspace` | 0 | compila |
| `cargo build --release --workspace` | 0 | compila |
| `cargo test --workspace` | 0 | 330 verdes, 0 fallos |
| `cargo fmt --all --check` | 0 | limpio |
| `cargo clippy --workspace --all-targets` | 0 | 5 avisos históricos de `naming/`, ninguno nuevo |
| `cargo test -p chemuson-assistant` | 0 | 6 verdes, servidor simulado |
| `chemuson-cli capabilities/draw/analyze/export/elemental/name/validate/clean2d` | 0 | responden; 5 al intentar pisar sin `--force` |
| `chemuson-cli validate` sobre los 14 `.cmsn` del propietario (copias) | 0 | 14 de 14 |
| `packaging/comprobaciones/sin-python.sh` (ventana) | 0 | 19 comprobaciones, todas bien |
| `packaging/comprobaciones/sin-python.sh target/release/chemuson-cli` | 0 | 17 comprobaciones, todas bien |
| `packaging/linux/build.sh` | 0 | `chemuson-0.1.0-linux-x86_64.tar.gz`, 30 MiB, con la CLI dentro |
| `cargo run --release --example medidas` | 0 | ninguna operación más de un 3 % peor |
| Ventana real bajo Wayland y bajo X11 | 0 | 1288×744 viva, confirmada contra KWin, cerrada limpiamente |
| `git status --short` | — | limpio |

**Los cinco avisos históricos de clippy**: tres `type_complexity` en
`naming/cyclic.rs` (648, 735, 875), un `map` identidad en `naming/view.rs:113`
y un `if` con bloques iguales en `naming/mod.rs:197`. Estaban antes de la
campaña y siguen; no se han ocultado ni se ha rebajado ninguna comprobación
para que algo pase.

**Lo que no se ha comprobado y no se declara**: Windows, Microsoft Office, el
equipo de destino del propietario y una sesión gráfica con entrada de usuario
real. Está dicho en `docs/native-development/REMAINING_WORK.md`.

---

# Versionado de la edición nativa: 0.4.0-beta.1

Rama `migration/rust-core`. Baseline: HEAD `7273c20a`, taller limpio salvo
el guion de comprobación nuevo sin seguir.

Decisión del propietario, no mía: la primera versión pública de la edición
en Rust es **ChemUSON 0.4.0-beta.1**, en el mismo repositorio histórico,
continuando la numeración del producto. **Publicarla no está autorizado**;
esto sólo la prepara por dentro. No hay etiqueta, ni versión publicada, ni
paquete subido, ni push.

## Dónde vivía la versión, y dónde vive ahora

| Fuente | Antes | Ahora |
| --- | --- | --- |
| `[workspace.package]` de `native/Cargo.toml` | `0.1.0` | `0.4.0-beta.1`, y es la única |
| Los trece crates | `version.workspace = true` | igual |
| `Cargo.lock` | 13 entradas en `0.1.0` | 13 en `0.4.0-beta.1` |
| «Acerca de», `--version`, `capabilities`, cabecera de la CLI, `User-Agent` | `CARGO_PKG_VERSION` | igual |
| `packaging/linux/build.sh` | lee `Cargo.toml` | igual, y deja un enlace estable |
| `packaging/windows/build.ps1` | lee `Cargo.toml` | igual, y se la pasa al instalador |
| `packaging/windows/chemuson.iss` | **escrita dentro**, `0.1.0` | la recibe por `/DVersion=`; sin ella no se arma |
| `packaging/flatpak/…yml` | **escrita dentro**, en la ruta de la entrega | nombre estable `dist/chemuson-linux-x86_64` |

Sin tocar, porque son contratos aparte: `.cmsn` `0.1.0`
(`document/persistence.rs`), contrato de la CLI `1.1` (`cli/salida.rs`),
CML `2` (`chemistry/cml.rs`) y API de Python `1` (`py/lib.rs`). La edición
histórica en Python y sus versiones, intactas.

## Comprobaciones, con su código de salida

| Orden | Código | Resultado |
| --- | ---: | --- |
| `cargo metadata --no-deps` | 0 | los trece crates en `0.4.0-beta.1` |
| `cargo update -w` | 0 | 13 líneas del candado, nada más |
| `cargo build --release -p chemuson-desktop -p chemuson-cli` | 0 | compila |
| `cargo test --workspace` | 0 | **444 verdes, 0 fallos** (440 antes, más las 4 del versionado) |
| `cargo fmt --all --check` | 0 | limpio |
| `cargo clippy --workspace --all-targets` | 0 | los **5 avisos históricos** de `naming/`, ninguno nuevo |
| `git diff --check` | 0 | limpio |
| `chemuson-cli --version` | 0 | `chemuson-cli 0.4.0-beta.1 (contrato 1.1)` |
| `chemuson-desktop --version` | 0 | `ChemUSON 0.4.0-beta.1` |
| `packaging/linux/build.sh` | 0 | `chemuson-0.4.0-beta.1-linux-x86_64.tar.gz` y el enlace estable |
| `packaging/comprobaciones/versiones.sh` sobre esa entrega | 0 | **11 comprobaciones, todas bien** |
| `packaging/comprobaciones/sin-python.sh` (ventana) | 0 | 19 de 19 |
| `packaging/comprobaciones/sin-python.sh` (depuración, sin sesión gráfica) | 0 | 17 de 17 |

## Dos cosas que aparecieron por el camino

**La comprobación nueva encontró algo de verdad a la primera**: los
ejecutables de `target/release` seguían diciendo `0.1.0` después de cambiar
la versión, porque nadie los había vuelto a compilar. Es justo lo que tiene
que impedir, y por eso se deja.

**Un falso positivo en `sin-python.sh`**: al moverse los bytes del
ejecutable de depuración —más de 600 MB sin recortar— apareció la secuencia
`pYO3`, y la búsqueda de «pyo3» sin mirar mayúsculas la tomó por una
mención a PyO3. No lo es: `cargo tree -p chemuson-desktop` no tiene pyo3
por ninguna rama y de las tres grafías reales no aparece ninguna.
Corregido buscando «pyo3» en sus tres grafías reales y dejando los nombres
largos como estaban; comprobado que la expresión sigue cazando
`libpython3.11.so`, `site-packages`, `pyo3_runtime` y `PyQt6`.

## Coherencia documental

- `docs/cpe/FINAL_REPORT.md`: decía 440 pruebas en la tabla y 420 debajo.
  Ahora 440 en las dos, con el reparto real y con la advertencia de que la
  cifra cambia con cada tanda.
- `docs/cpe/KNOWN_LIMITATIONS.md`: describía el motor de antes del CIP y de
  la aromaticidad de ahora. Reescrito.
- `docs/native-development/FINAL_REPORT.md` y `REMAINING_WORK.md`: la
  pregunta del número de versión queda resuelta, y dicho que publicar no
  está autorizado.
- `crates/chemuson-cpe/src/cip.rs`: un comentario decía lo contrario que el
  código. Corregido el comentario, **no** el comportamiento.

## Pendientes científicos registrados

Los seis del propietario (A a F) y uno encontrado aquí (G, que
`updates::newer` no compara dos prelanzamientos), en
`docs/cpe/PROGRESS.md`. Ninguno tocado. Al registrarlos se comprobó que A y
C describen defectos reales de `cip::sphere`: la regla 2 se aplica en
cuanto la 1 empata en esa esfera, y cualquier isótopo declarado se pone por
delante del elemento sin especificar, contra P-92.3.

## La comprobación, en dos piezas

`packaging/comprobaciones/versiones.sh` es la completa y necesita la
entrega delante: crates, candado, los dos ejecutables preguntados con
`--version`, el catálogo de la CLI, el empaquetado, y la carpeta armada con
su ejecutable dentro y su enlace estable.

`crates/chemuson-desktop/tests/versiones.rs` son las cuatro que no
necesitan compilar nada y viajan con `cargo test`: que lo que anuncia el
programa salga del manifiesto, que el instalador de Windows no vuelva a
llevar la versión escrita dentro, que el manifiesto de Flatpak no nombre
una versión, y que las versiones de los contratos no se hayan movido de
paso. Comprobado que fallan cuando deben: escribiendo la versión en el
`.iss` y poniéndosela al manifiesto de Flatpak, caen dos de las cuatro.

**Queda dicho lo que no se ha comprobado**: Windows —el instalador no se ha
armado, no hay aquí ni Windows ni Inno Setup—, el Flatpak —no hay
`flatpak-builder`— y el AppImage —no hay `appimagetool`—. De los tres se ha
comprobado el guion y el contrato de la versión, no el paquete.

# N.4 · Desviaciones

Campaña `generalize-naming-and-delivery`. Resumen: `docs/cpe/CAMPAIGN_N4.md`.

- **Valencias de S⁻ y P²⁻** (`chemuson-document/src/elements.rs`): se apartan de la tabla de la edición de Python, que ponía un hidrógeno a un
  tiolato dibujado. `src/` no se ha tocado.
- **Criterio de la validación ciega no cumplido por una estructura**, explicado en `CAMPAIGN_N4.md`: no se ha cambiado el criterio.
- No se ha ejecutado `pytest` ni nada en CI; los resultados son locales.
- Pendiente aparte: `docs/AUDITORIA_NOMBRE_REPOSITORIO.md`.
