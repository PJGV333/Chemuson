# Nota de versión (borrador para la próxima release)

## Estereoquímica de archivos `.mol` de beta.4 o anteriores

- Los `.mol` de moléculas quirales **dibujadas a mano** y exportadas con
  ChemUSON `0.3.0-beta.4` o versiones anteriores **pueden contener el
  enantiómero equivocado**, porque la exportación no invertía el eje Y de las
  coordenadas de pantalla. Deben revisarse y, si corresponde, **reexportarse**.
- Los `.mol` **importados de SMILES o MOL pueden ser correctos**, aunque algunos
  archivos antiguos sean ilegibles o presenten otros problemas de lectura. No
  deben descartarse ni reexportarse automáticamente sólo por su antigüedad.
- **No reexportes desde un `.cmsn` antiguo antes de resolver el origen y la
  convención estereoquímica de cada componente.** Al abrir no se sobrescribe el
  archivo; si falta el marcador y hay cuñas/rayados, ChemUSON muestra las
  opciones de conservación, reflexión o decisión posterior con vista previa y
  R/S. Los pendientes se conservan al guardar/reabrir y impiden escribir el
  marcador nuevo.
- Las plantillas heredadas se revisan sin adivinar su procedencia. Sólo las
  creadas con la convención actual (o reflejadas explícitamente por el usuario)
  reciben el sello actual; el primer `.pre-stereo-migration.bak` se conserva.

El invariante es que lienzo, MOL, SMILES, InChI, nombre y 3D describan el mismo
estereoisómero. Si no puede garantizarse, ChemUSON avisa en lugar de exportar en
silencio datos contradictorios.

## Corrección CIP en azufre y fósforo

La importación y exportación de centros S/P ya no mezclan `rdCIPLabeler` con el
algoritmo CIP legado. El dibujo con cuñas manda; el CIP guardado sólo se usa como
respaldo sin cuñas y con el mismo algoritmo. Las rutas worker/directa, MOL,
SMILES, InChI, nombres y 3D conservan el mismo estereoisómero, y una inversión
3D detectada se rechaza.

## Cuñas entre estereocentros y SMILES de moléculas puenteadas

Una cuña define solo el centro de su extremo estrecho; el centro vecino conserva
su configuración guardada. Al exportar SMILES ya no se fusionan átomos que solo
quedan próximos en el dibujo de moléculas puenteadas, como la morfina. Si el
SMILES generado no es legible, ChemUSON muestra un error en lugar de copiarlo.

## Quitar una cuña quita la configuración

Al borrar la última cuña de un centro, o cambiarla por un enlace simple u ondulado,
el centro deja de tener R/S en todas las exportaciones. Deshacer lo restaura. En
documentos antiguos con una decisión pendiente, el descriptor se conserva y
ChemUSON sigue avisando hasta que se resuelva.

## Las decisiones pendientes son por molécula

Al reabrir un documento antiguo, ChemUSON pregunta sólo por las moléculas que
dejaste para después. Las copias de una molécula pendiente también quedan
pendientes. Para unirla a otra, ampliarla o dibujarle cuñas, antes hay que decidir.

## Nuevo diálogo «Revisar estereoquímica»

Al abrir documentos antiguos, ChemUSON muestra las dos versiones posibles de cada
molécula, una junto a otra, con su configuración R/S y E/Z. Sólo cambia algo al pulsar
«La dibujé a mano» o «La importé», y se puede deshacer. Si las dos opciones son el
mismo compuesto, lo indica.

ChemUSON avisa además de cualquier molécula cuyo dibujo no coincida con la configuración
guardada, aunque ya se hubiera revisado, y también al exportar SMILES.

## Dobles enlaces: E, Z o sin especificar

- Un alqueno importado sin geometría, como `FC=CF`, ya no se convierte en E o Z al
  exportarlo a MOL o SDF.
- Un alqueno que dibujas a mano conserva la geometría que trazaste. Para declarar la de uno
  importado, vuelve a aplicarle el doble enlace.
- Los alquenos dibujados a mano en documentos anteriores se exportan sin especificar hasta
  que hagas lo mismo.
- ChemUSON ya no asigna E/Z a dobles enlaces que no lo admiten, como el fluoroeteno con
  hidrógenos explícitos.

## Avisos al copiar y exportar

Ctrl+C avisa en la barra de estado si la estereoquímica copiada no está comprobada, y CML
avisa igual que los demás formatos. Los avisos se refieren sólo a lo que copias o exportas.
Si ChemUSON no puede recalcular R/S o E/Z tras una edición, lo dice y lo vuelve a intentar.

## CML conserva la estereoquímica
Los CML guardan ahora R/S y E/Z de forma que otros programas puedan leerlos. Un doble enlace sin
especificar no se puede indicar en CML estándar: otro programa puede leerlo según el dibujo.

## Geometría de dobles enlaces en documentos antiguos
Las versiones anteriores no guardaban si la geometría de un doble enlace era intencionada. Si tu
documento tiene alguno, la barra de estado lo indica. En **Estructura › Revisar geometría de
dobles enlaces** puedes conservar la que ves, sin redibujar, o dejarla sin especificar.

## Dobles enlaces de geometría desconocida
Se dibujan con dos trazos cruzados. Antes parecían un enlace sencillo ondulado.

## Avisos al exportar
Si el formato elegido pierde estereoquímica, ChemUSON lo dice antes de escribir y permite cancelar.
