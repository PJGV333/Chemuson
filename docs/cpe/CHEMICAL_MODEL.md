# El modelo químico del motor

## Qué es una foto

Una `cpe::Molecule` es una copia inmutable del grafo del documento con lo
que hace falta para razonar sobre química, y nada del dibujo: ni
coordenadas, ni estilos, ni colores.

De cada átomo guarda el identificador del documento, el símbolo y su número
atómico, el isótopo si lo tiene, la carga, si lleva electrón desapareado,
cuántos hidrógenos tiene —explícitos e implícitos, contados por el
documento— y si está marcado como aromático. De cada enlace, el
identificador, sus extremos, el orden escrito, si está marcado como
aromático y qué clase de unión es.

**El orden es el orden escrito.** Un enlace aromático no vale 1,5 en ninguna
matriz ni en ninguna cuenta: vale lo que diga la estructura de Kekulé que
hay dibujada, y la aromaticidad se trata aparte, donde corresponde.

## Qué no decide el motor

- **Fuera del grupo principal no cuenta electrones.** Un hierro, un
  gadolinio o un wolframio no tienen aquí pares libres ni hibridación: el
  motor contesta «desconocido» en vez de un número que no significa nada.
- **Un pseudoátomo no es un elemento.** Un grupo R o un comodín tiene número
  atómico cero, no entra en las cuentas de la fórmula y se dice que no
  entra.
- **Lo que no se alcanza no está a distancia cero.** Las distancias se
  devuelven como «hay camino de longitud n» o «no hay camino».
- **Lo que la política deja fuera se anota.** Si una unión no entra en la
  foto, queda en `skipped` con su motivo, en vez de desaparecer.

## Las políticas de conectividad

| Política | Qué entra | Para qué |
| --- | --- | --- |
| `Covalent` | Sólo covalentes | Fórmulas, cadenas, anillos, nombres |
| `WithCoordination` | Covalentes y de coordinación | La esfera de un complejo |
| `Everything` | Todo lo que una dos átomos | Ensamblajes supramoleculares |

La foto lleva dentro con cuál se tomó, y toda respuesta vale para esa. Es
deliberado: contar el enlace de coordinación de un complejo como si fuera
covalente cambiaría la fórmula, los ciclos y el nombre sin que nadie lo
hubiera pedido.

## La insaturación, contada dos veces

Los grados de insaturación se dan por la fórmula —(2C + 2 + N − H − X)/2— y
por el grafo —ciclos independientes más enlaces π—. Son la misma cantidad
por dos caminos, así que cuando no coinciden hay algo mal en el dibujo:
hidrógenos sin poner, una carga sin declarar, un pseudoátomo. El motor lo
dice en vez de elegir una de las dos.

## Identidad

Dentro de la foto los átomos van en índices densos, porque eso es lo que
permite trabajar con vectores. **Esos índices son de esa foto.** La
identidad persistente es el `AtomId` del documento, y el mapeo va en los dos
sentidos. Ningún índice denso sale al exterior haciéndose pasar por una
identidad: la CLI, por ejemplo, devuelve siempre identificadores del
documento.
