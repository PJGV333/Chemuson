# CMVL — Laboratorio de validación molecular de ChemUSON

Pasa un catálogo de moléculas con referencias externas por la CLI de ChemUSON y dice en qué coincide, en qué no y
qué no se sabe. Está fuera del producto: ChemUSON no lo necesita, no lo empaqueta y no depende de Python. Aquí sólo
hace falta la biblioteca estándar; si hay RDKit se usa como segundo cálculo. No pregunta a ningún modelo y no usa la
red (salvo `catalogo/traer_de_pubchem.py`, que se corre aparte y sólo manda nombres de compuestos).

## Uso

```sh
cd native && cargo build --release -p chemuson-cli && cd ..
CLI=native/target/release/chemuson-cli          # o donde diga CARGO_TARGET_DIR

python3 tools/cmvl/cmvl.py comprobar tools/cmvl/catalogo/piloto.jsonl
python3 tools/cmvl/cmvl.py correr tools/cmvl/catalogo/piloto.jsonl --cli $CLI --salida /tmp/cmvl --solo 6
python3 tools/cmvl/cmvl.py correr tools/cmvl/catalogo/piloto.jsonl --cli $CLI --salida /tmp/cmvl --hilos 4
python3 tools/cmvl/cmvl.py correr tools/cmvl/catalogo/piloto.jsonl --cli $CLI --salida /tmp/est --familia esteroides
python3 tools/cmvl/cmvl.py informe /tmp/cmvl
CMVL_CLI=$CLI python3 -m unittest discover tools/cmvl/pruebas
```

El piloto entero son 102 casos: unos 10 s con doce hilos. Si se corta, la misma orden sigue por donde iba. Un caso se
repite si cambia **el contenido** de él, del binario o del laboratorio, la semilla o las opciones.

`--salida` tiene que ser una carpeta nueva, vacía o del propio laboratorio. Lleva una marca y un cerrojo; con archivos
ajenos se rechaza, y nunca se borra nada que el laboratorio no haya apuntado como suyo.

`controles.jsonl` tiene que salir con 0 y `trampas.jsonl`, que lleva referencias equivocadas a propósito, con 1.

Códigos de salida: **0** nada incorrecto; **1** hay incorrectos, errores o plazos agotados; **2** la orden o el catálogo
están mal.

## Qué deja en la carpeta

| Archivo | Qué es |
|---|---|
| `INFORME.md`, `resumen.json` | recuento por clase, propiedad y deformación; lista de graves y por revisar |
| `resultados.jsonl` | un caso por línea, con todo lo visto |
| `propiedades.csv`, `geometria.csv` | las comprobaciones y las medidas, una por fila |
| `etapas.csv`, `cobertura.csv` | la identidad tras cada etapa; qué datos da la CLI, cuáles se comparan y con qué tolerancia |
| `documentos/*.cmsn` | cada molécula, editable en ChemUSON |
| `laminas/*.svg`, `*.png` | «Original · Deformada · Primera limpieza · Segunda limpieza», a la misma escala |
| `corridas.jsonl` | fecha, versiones, huellas, semilla y cuántos se corrieron o se reanudaron |

## Clases

`correcto`, `coincidencia parcial`, `incorrecto`, `capacidad no implementada`, `indeterminado`, `referencia ausente`, `entrada no válida`,
`error de ejecución`, `timeout` y `discrepancia pendiente de revisión humana`. La última es para lo que una máquina no
debe zanjar: un nombre distinto puede ser bueno, y si RDKit tampoco coincide con la referencia puede estar mal ella.
Que falte la referencia **no** es un acierto. La clase de un caso es la peor de las suyas.

## El catálogo

Un JSON por línea; el esquema es `catalogo.py` y su versión va en `esquema`. Cada referencia lleva su `origen`:
`verificado` (con cita), `independiente` (con cita), `pubchem` (con CID), `dado`, `rdkit`, `chemuson` o `modelo`. Sólo
las cuatro primeras sirven para juzgar: RDKit va dentro de ChemUSON, y **lo que propone un modelo generativo nunca es un
resultado esperado**. Los duplicados se buscan por InChI y SMILES isomérico juntos, así que los estereoisómeros, los
isótopos y los estados de carga cuentan como distintos.

`piloto.jsonl` sale de PubChem: sólo lo que PubChem calcula, y cada dato con su CID y fecha. Nadie escribió una estructura a mano: se
eligieron nombres en `nombres.tsv`. Las configuraciones esperadas son los descriptores del nombre sistemático de PubChem,
sin decir en qué átomo, porque la numeración del nombre no es la del SMILES. Son un cálculo de otro programa, no un
experimento.

## Clean 2D

Ocho deformaciones con semilla (`geometria.py`), que sólo mueven átomos. Mover átomos puede hacer que un dibujo diga otra
configuración: cada deformación se comprueba antes, se suaviza si hace falta y, si no hay manera, el caso queda
`indeterminado`. Sólo cuentan como fallo la identidad y la configuración. Las medidas —longitudes, ángulos, cruces,
colisiones, separación, enlaces montados, anillos, fusionados, segunda pasada, tiempo, memoria— **no son una nota de
estética**. Las proyecciones se dejan como están y no se comparan. Las cajas de los rótulos son una estimación.

## Órdenes de la CLI que usa

| Orden | Entradas | Resultado | Archivo |
|---|---|---|---|
| `capabilities` | — | órdenes, opciones y códigos | — |
| `draw` | `--smiles`, `--out` | átomos, enlaces, fórmula | `.cmsn` |
| `analyze` | `--in` o `--smiles` | fórmula, masas, ion y m/z, componentes, InChI, coherencia | — |
| `perceive` | `--in` o `--smiles`, `--policy`, `--explain-cip` | anillos, aromaticidad, sitios con `verdict`, `stereo_not_covered` | — |
| `validate` | `--in` o `--smiles` | problemas de valencia | — |
| `name` | `--in` o `--smiles` | nombre o `null` | — |
| `clean2d` | `--in`, `--out`, `--aim` | movidos, calidad, proyecciones, fallidos | `.cmsn` |
| `export` | `--in` o `--smiles`, `--out`, `--strict` | pérdidas | `.svg .png .mol .smi .inchi .cml .cmsn` |
| `elemental` | `--formula`, `--found` | porcentajes, masas, desviación | — |

Todas contestan un JSON con `ok`, `result` o `error`; `--quiet` calla lo demás y `--force` deja sobrescribir. `draw` y
`clean2d` sólo guardan `.cmsn`: para otra cosa está `export`. Pueden traer `warnings`, con lo que se perdió al leer. Lo que
le falta a la CLI: leer ChemDraw (sólo lo importa la ventana) y cualquier gesto de dibujo. Desde el contrato 1.6, `--in` lee también
`.mol`, `.sdf` y `.cml`.
