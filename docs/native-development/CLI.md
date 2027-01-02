# `chemuson-cli` — ChemUSON sin ventana (D13)

`native/crates/chemuson-cli`. Un solo ejecutable, sin ventana, sin Python,
sin internet y sin modelos de lenguaje. El motor químico es el mismo que usa
el editor: el programa se vuelve a ejecutar a sí mismo como servicio, igual
que hace la aplicación de escritorio, así que no hay un segundo ejecutable
que buscar.

## Órdenes

| Orden | Qué hace |
| --- | --- |
| `capabilities` | El catálogo, legible por una máquina. |
| `draw --smiles S [--out f.cmsn]` | Construye la estructura con sus coordenadas. |
| `analyze --in f \| --smiles S` | Fórmula, masas, SMILES canónico, InChI y anillos. |
| `validate --in f \| --smiles S` | Valencias y aromáticos. |
| `name --in f \| --smiles S` | Nombre IUPAC. |
| `clean2d --in f --out g [--aim clean\|tidy]` | Vuelve a dibujar las coordenadas. |
| `export --in f --out g [--format]` | `.cmsn .svg .png .mol .smi .inchi .cml` |
| `elemental --formula F [--found "C:59.9,H:4.5"]` | Análisis elemental. |

«`--in f`» lee `.cmsn`, `.mol`, `.sdf` y `.cml` (desde `1.6`).

Generales: `--force` —sustituir el destino—, `--pretty` y `--quiet`.

## El contrato

Todo lo que se devuelve es un objeto JSON por la **salida estándar**, con la
misma envoltura:

```json
{"chemuson": {"api": "1.6", "version": "0.4.0-beta.1"},
 "command": "analyze", "ok": true, "result": { … }}
```

Y cuando algo falla:

```json
{"chemuson": {…}, "command": "analyze", "ok": false,
 "error": {"code": "cannot_read", "message": "…"}}
```

Las explicaciones para quien lo está leyendo van por el **error estándar**;
con `--quiet`, no van. Las dos cosas nunca se mezclan.

`api` es la versión del contrato: la primera cifra cambia si algo que estaba
deja de estar o cambia de significado; la segunda, si se añade.

### Lo que devuelve `name` (desde `1.2`)

| Campo | Cuándo | Qué es |
| --- | --- | --- |
| `source` | siempre | lo que se pidió |
| `name` | siempre | el nombre si dice **toda** la molécula; si no, `null` |
| `status` | siempre | `complete`, `partial`, `unsupported`, `ambiguous`, `resource-limit` o `failed` |
| `omits` | con nombre | siempre `[]`: se conserva para quien ya lo leía |
| `alternative` | con nombre | `true` si es correcto pero se sabe que la norma prefiere otro |
| `preference` | con nombre, desde `1.3` | `by-rules`, `pending` o `general` |
| `why` | sin nombre | el motivo |
| `partial` | sin nombre | `null`, o `{"text", "omits"}`: para diagnóstico, no es el nombre |

Hasta `1.1`, `name` podía traer un nombre incompleto acompañado de `omits`. Quien leyera sólo `name` lo tomaba
por bueno; ahora ese texto sólo está en `partial`.

`status` y `preference` contestan preguntas distintas. `complete` es que el nombre, releído, da la misma
estructura. `preference` es si además es el que la IUPAC prefiere: `by-rules`, que sale de sus reglas de
preferencia —no es un certificado—; `pending`, que la norma no fija uno o aquí no se decide; `general`, que se sabe
que prefiere otro.

Con varias especies, unos iones cuyas cargas se compensan se nombran como sal, con lo neutro que los acompañe:
`sodium acetate—water (1/3)`. Dos moléculas neutras no se juntan solas: `--adduct` declara que forman un aducto.

### Por qué se llama así: `name --explain` (desde `1.4`)

Añade `explanation`, una por cada especie del dibujo. No cambia nada más de la respuesta.

| Campo | Qué dice |
|---|---|
| `method` | la clase de nombre y la sección que la permite |
| `groups` | los grupos percibidos, por el orden de P-41, y cuál manda |
| `parent.stages` | cada regla que descartó candidatos a progenitor: cuántos había, cuántos quedan y hasta seis de los descartados |
| `discarded_names` | hasta doce nombres que llegaron al final y la regla que los dejó atrás |
| `note` | si no hay nombre, por qué |

`reason` es lo que tiene el elegido y no el descartado. `parent` y `discarded_names` sólo vienen en los nombres
sustitutivos: los conservados, los de coordinación y los de azúcares dicen su método y nada más.

### Masa y m/z en `analyze` (desde `1.5`)

`monoisotopic` es la masa de la especie **tal como está dibujada**: a un ion se le descuentan los electrones que le
faltan, y coincide con `summary.exact_mass`. Hasta `1.4` era la suma de los átomos y diferían en 0,00055 Da por carga.

`ion` e `isotopic_pattern` dicen de qué son:

| Campo | Qué dice |
|---|---|
| `species`, `charge` | la fórmula con su carga |
| `adduct` | `null`: es el ion dibujado, sin protones ni metales añadidos |
| `isotopic_pattern.quantity` | `m/z` si es un ion de una sola pieza; si no, `mass`, en dalton (`unit`) |
| `isotopic_pattern.peaks` | `at` y `percent` |

De varias piezas sueltas `ion` es `null`: cada una lleva el suyo en `components`. `summary.peaks` se conserva para quien
ya lo leía; ahí `mz` es una masa si la especie no tiene carga.

### Leer estructuras de otros programas (desde `1.6`)

`--in` lee, con los mismos importadores de la ventana:

| Extensión | Qué lee | Qué avisa |
|---|---|---|
| `.cmsn` | el documento entero | — |
| `.mol`, `.mdl` | V2000 y V3000 | los grupos racémicos o relativos de V3000: se lee la configuración dibujada, sin el grupo |
| `.sdf`, `.sd` | una estructura; los datos adjuntos no | lo mismo |
| `.cml` | CML con o sin las extensiones de ChemUSON | la estereoquímica que no se entendió, la que se contradice y los CML antiguos |

Un `.sdf` con varias no elige por ti: falla con `several_structures` y dice cuántas hay en `result.records`; `--record N` coge una,
contando desde 1. Si no existe, `no_such_record`; si el archivo no es un `.sdf`, `no_records`. Lo que no es una estructura da
`bad_structure` (código 3). Los avisos van en `warnings`.

Hasta `1.5`, `--in` sólo leía `.cmsn`: un `.mol` terminaba con código 3. ChemDraw sólo lo importa la ventana.

`export` añade `losses.links`: las líneas de interacción que el formato no escribe. Un complejo dibujado con ellas se separa al pasar por MOL;
`--strict` se niega.

El SMILES de `analyze` sale como está dibujado, aromático o de Kekulé; para comparar dos archivos, usa el InChI o pásalos por un mismo programa.

## Códigos de salida

| Código | Significa |
| ---: | --- |
| 0 | Hecho. |
| 1 | La orden o sus opciones no se entienden. |
| 2 | No se pudo leer lo pedido. |
| 3 | No es un documento ni una estructura válida. |
| 4 | El motor químico no pudo. |
| 5 | El destino ya existe y no se autorizó sustituirlo. |
| 6 | No se pudo escribir. |

Los mismos códigos salen en `capabilities`, para que un guion no tenga que
adivinarlos.

## Lo que no hace

- **No pisa nada sin permiso.** Si el destino existe, se niega con el código
  5 y no toca el archivo. Con `--force` lo sustituye, y lo dice en el
  resultado (`"replaced": true`).
- **Escribe de una vez.** Cada archivo se escribe en uno temporal y se
  renombra, así que una interrupción nunca deja a medias el anterior.
- **No consulta nada fuera.** No hay ninguna llamada a la red en este
  ejecutable: no depende del crate que la hace.
- **No abre ningún puerto** ni levanta ningún servidor.
- **No pregunta a ningún modelo** de lenguaje.

Esas cinco promesas están en el catálogo como valores booleanos —`offline`,
`uses_python`, `asks_a_language_model`, `opens_a_port`,
`overwrites_without_asking`— y hay una prueba que las comprueba.

## Preparación de MCP

El catálogo es lo que haría falta para envolver esto en un servidor MCP: cada
orden con su nombre, lo que pide, lo que devuelve y los códigos de salida.
Un servidor así se escribiría **fuera** de ChemUSON, ejecutando este
programa; ChemUSON no abre puertos por su cuenta, no se registra en ninguna
configuración ajena y no toca los servidores que ya tenga quien lo use. Las
pruebas automáticas del asistente usan un servidor simulado levantado en el
propio proceso —`chemuson-assistant/tests/servidor.rs`—; nunca un servicio
real.

## Pruebas

`crates/chemuson-cli/tests/ordenes.rs`, siete: el catálogo y sus promesas;
dibujar, guardar, releer y analizar la aspirina; que nada se pisa sin
`--force`; que cada forma de equivocarse tiene su código; que el resultado y
las explicaciones no comparten canal; el análisis elemental frente a lo
medido; y que limpiar escribe en otro sitio sin tocar el de partida.
