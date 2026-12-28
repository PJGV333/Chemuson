# Decisiones de diseño de D1–D13

## La aromaticidad es del anillo, no del enlace

El modelo guarda `Bond::is_aromatic`, una marca que el usuario pone al
dibujar un anillo aromático. Era una marca pegajosa: sobrevivía a la
desaparición del anillo que la justificaba.

Alternativas consideradas:

1. **Barrer todas las marcas al editar.** Rápido de escribir y químicamente
   destructivo: un naftaleno al que se le abre un anillo perdería también la
   aromaticidad del que sigue cerrado.
2. **Repararlo en la conversión al servicio químico.** El servicio dejaría de
   fallar, pero el documento seguiría mintiendo: el dibujo mostraría un
   círculo aromático en un ciclo que ya no existe, y la fórmula del inspector
   se calcularía sobre marcas falsas.
3. **Repararlo en el documento, al cerrar el paso de edición.** Elegida. El
   documento es quien tiene que mantener coherentes sus propias marcas, y
   hacerlo dentro del paso abierto significa que la reparación se deshace
   junto con la edición que la provocó.

Con tres límites, que son lo que separa una reparación de un barrido:

- Se tocan **sólo** los enlaces que quedaron fuera de todo anillo.
- Se mira **sólo** cuando la edición hizo desaparecer algo. Añadir nunca
  invalida una marca: mientras se dibuja un ciclo a mano, los primeros
  enlaces todavía no cierran nada.
- **Las líneas dibujadas mandan.** El enlace conserva su orden y sólo pierde
  la marca. El reparto de Kekulé se calcula únicamente cuando no había nada
  que conservar.

`kekule` se mueve de `chemuson-editor` a `chemuson-document` por esto mismo:
el reparto de dobles enlaces de un sistema aromático es conocimiento que el
documento necesita para mantenerse coherente, no una herramienta de la
interfaz. Se reexporta en `chemuson-editor` para no cambiar a quien ya lo
llamaba desde allí.

## Lo que el servicio químico necesita saber

El puente a RDKit nunca enviaba hidrógenos. Para una molécula escrita con
órdenes de Kekulé no hace falta: la valencia los deduce. Para un sistema
marcado como aromático, sí, y en dos sitios:

- Un **heteroátomo**: un nitrógeno de pirrol lleva hidrógeno y aporta dos
  electrones al anillo; uno de piridina, ni lo uno ni lo otro. Sin ese dato
  RDKit no puede kekulizar y devuelve la molécula entera como fallida.
- Un **átomo con carga**: el carbono de un tropilio tiene su hidrógeno aunque
  la cuenta de valencias aromáticas diga que no le cabe.

Se envía sólo donde hay ambigüedad de verdad, para no imponer a RDKit cuentas
de hidrógeno que sabe hacer mejor.

## El carbono con carga de un aromático

Un carbono catiónico de un anillo aromático tiene el orbital p vacío: no
aporta electrones y no recibe doble enlace, igual que el boro neutro. Uno
aniónico los tiene ya apareados. En los dos casos sus enlaces del anillo
valen uno cada uno, y así le queda sitio para su hidrógeno. Sin esto, el
tropilio y el ciclopentadienuro no se podían kekulizar ni dar su fórmula.
