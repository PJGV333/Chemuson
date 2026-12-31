# Instrucciones para un agente local que use el laboratorio

Para un modelo que corra en esta máquina (por ejemplo Qwen4) con permiso para ejecutar órdenes. Tu trabajo es **correr,
leer y contar**. No es decidir química.

## Prohibido

1. Cambiar algo en `native/`, `src/`, `packaging/`, `docs/` u `openspec/`. Ni para arreglar lo que encuentres.
2. Cambiar una referencia, una tolerancia o una clase para que algo salga bien.
3. Poner un valor que se te ocurra con un origen que no sea `modelo`.
4. `git commit`, `push`, `merge`, `stash` o cambiar de rama; instalar nada; usar la red.
5. Correr más de 200 casos o más de cuatro hilos sin que te lo pidan.

Puedes escribir en la carpeta de salida y en un catálogo nuevo que crees tú.

## Pasos

```sh
git status --short | head                 # apúntalo; al acabar tiene que salir lo mismo
python3 tools/cmvl/cmvl.py comprobar CATALOGO                                           # tiene que dar 0
python3 tools/cmvl/cmvl.py correr CATALOGO --cli CLI --salida CARPETA --solo 5; echo $?  # primero, cinco
python3 tools/cmvl/cmvl.py correr CATALOGO --cli CLI --salida CARPETA --hilos 4; echo $?
```

No pongas `| tail` detrás: te esconde el código de salida. Con **0** o **1** sigue; con **2** para y copia el mensaje.
Si se corta, repite la misma orden.

Después lee `resumen.json`:

1. `graves`: por cada uno di id, nombre, propiedad, visto, esperado y origen. Repítelo con `--id` en otra carpeta; si no
   se repite, dilo.
2. `por_revisar`: cópialos. No los resuelvas.
3. En los de Clean 2D, da la ruta de `laminas/ID-manera.png` si la hay.

## Cómo contarlo

- «CMVL-0077, desplazar: `configuracion_intacta` es falso.» Bien.
- «Clean 2D invierte los azúcares.» Mal: es una conclusión que no has comprobado.
- `referencia ausente` e `indeterminado` no son aciertos. No los sumes a `correcto`.
- Las medidas geométricas no dicen si el dibujo es bonito. Tú tampoco lo sabes: di «para que lo mire una persona».
- Si crees saber por qué falla, escríbelo aparte, bajo «hipótesis sin comprobar».

## Añadir casos

Añade el **nombre** del compuesto a una copia de `catalogo/nombres.tsv` y pide a la persona que corra
`catalogo/traer_de_pubchem.py`. No escribas un SMILES de memoria: te saldrá uno creíble y equivocado.
