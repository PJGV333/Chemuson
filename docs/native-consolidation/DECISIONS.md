# Decisiones de la campaña de consolidación

Cada una con su motivo y, cuando toca, con en qué se aparta de la versión en
Python. Las divergencias no se esconden: se explican.

## C1

### D1. Tres enlaces aromáticos no dejan sitio para un hidrógeno

**Decisión.** Un átomo con tres o más enlaces aromáticos no recibe hidrógenos
implícitos, cualquiera que sea el elemento.

**Por qué.** Es la química: un carbono de unión del naftaleno y un nitrógeno
puente de la indolizina no tienen dónde ponerlo. La regla anterior —contar las
líneas dibujadas cuando la suma aromática sale fraccionaria— acertaba con un
benceno dibujado con cuñas y fallaba con un sistema fusionado escrito sin
órdenes de Kekulé.

**Alternativas descartadas.** Redondear la suma aromática hacia abajo acierta
con el carbono de fusión pero rompe el nitrógeno puente, cuya suma de Kekulé
es 3 y no 4. Elegir según el elemento habría metido una tabla donde basta una
regla.

**Divergencia con Python.** Ninguna: Python no tiene esta corrección porque
tampoco tiene la anterior.

### D2. Los aniones de capa cerrada no comparten nada

**Decisión.** Las cuentas isoelectrónicas 36 y 86 dan valencia 0, y la 54 da
0 además de 2, 4, 6 y 8.

**Por qué.** El bromuro es isoelectrónico con el criptón, el yoduro con el
xenón. Reclamarles un enlace es falso.

**Divergencia con Python.** Python tiene la misma laguna en `ISO_VALENCE_MAP`.
Se corrige aquí y se deja constancia; la versión histórica no se toca.

### D3. Un halógeno suelto se pregunta, no se corrige

**Decisión del propietario, implementada.** No se completa con hidrógeno, no
se convierte en haluro ni en radical. Si el dibujo o el archivo no declaran el
estado, se avisa de forma discreta: no cuenta entre los avisos de valencia y
no se pinta en rojo.

**Por qué discreto.** Un `Cl` escrito como sustituyente abreviado es legítimo
y frecuente; tratarlo como error llenaría de rojo dibujos correctos. Pero
callar del todo deja pasar una ambigüedad que otros programas resuelven de
otra manera.

### D4. Los hidrógenos que el formato perdería se dibujan

**Decisión.** Al leer un texto químico, los hidrógenos de los átomos cuya
valencia ChemUSON no completa —halógenos, metales— se dibujan como átomos.

**Por qué.** El bloque MOL deja los hidrógenos implícitos a las reglas de
valencia del lector. Como ChemUSON no aplica las de los halógenos, el
hidrógeno del cloruro de hidrógeno desaparecía. Dibujarlo no inventa nada:
RDKit ya había leído que estaba ahí, y el usuario lo ve.

**Alternativas descartadas.** Completar los halógenos con hidrógeno
automáticamente: lo prohíbe la decisión del propietario, y convertiría en HCl
cualquier `Cl` dibujado a mano. Escribir el recuento en el campo `hhh` del
bloque: RDKit no lo escribe para átomos normales, y el hidrógeno seguiría sin
verse en la hoja.

## C2

### D5. Un descriptor deducido no es un cambio del dibujo

**Decisión.** El documento lleva seis contadores de revisión —topología,
geometría, estereoquímica dibujada, descriptores deducidos, apariencia y
contenido— y cada paso del historial mueve sólo los que de verdad cambió,
campo por campo. Los cálculos que salen del dibujo dependen de los tres
primeros, que es lo que `Revisions::drawing()` devuelve.

**Por qué.** Los contadores existían desde el principio, pero el historial los
movía los cinco a la vez: un color nuevo contaba como un cambio de
conectividad. De ahí salía el defecto que describió el propietario. Separar
los descriptores de las cuñas es lo que cierra el círculo: una cuña es algo
que el usuario dibuja, un R/S es algo que el programa deduce de esa cuña, y
confundirlos hace que el programa se invalide a sí mismo.

**Alternativas descartadas.** Marcar el `amend` de los descriptores para que no
tocara el contador de contenido: arregla este caso y deja el resto —una
limpieza descartada por un cambio de color, una deducción repetida por un
grosor de línea— igual de roto. Comparar una huella del grafo en vez de
contadores: cuesta recorrer el documento entero en cada comprobación, y con
900 átomos eso se paga en cada fotograma.

### D6. Una orden de limpiar para la anterior

**Decisión.** Al mandar limpiar, se cancela la limpieza que siguiera en marcha.
La cancelada no dice nada por la barra de estado, porque no la pidió nadie.

**Por qué.** El cálculo anterior salió de un dibujo que el nuevo va a cambiar:
su resultado se iba a descartar de todas formas. En el i3-3220, con dos
núcleos, dos redibujos simultáneos de una estructura grande son la diferencia
entre esperar y no poder trabajar.
