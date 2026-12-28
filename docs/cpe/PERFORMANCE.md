# Rendimiento del motor de percepción

Medido en este equipo —AMD Ryzen 9 7950X, 61 GiB, CachyOS, compilación
`--release`—. **Los tiempos sólo valen comparados entre sí.** El equipo de
destino del propietario, un Core i3-3220 de dos núcleos, es bastante más
lento y aquí no se ha medido.

## La pertenencia a un anillo, antes y ahora

Ejemplo `percepcion`, mallas de hexágonos fusionados, mediana de 200
repeticiones. «Antes» es reconstruir las aristas y llamar a
`chemuson_core::ring_edges`; «ahora» es tomar la foto de topología y
preguntar a `chemuson_cpe::topology::ring_bonds`. Las dos contestan lo
mismo, y el ejemplo lo comprueba antes de dar el tiempo.

| Molécula | Átomos | Enlaces | Antes | Ahora |
| --- | ---: | ---: | ---: | ---: |
| benceno | 6 | 6 | 0,5 µs | 1,0 µs |
| 4 anillos | 16 | 19 | 1,3 µs | 2,8 µs |
| 25 anillos | 70 | 94 | 6,7 µs | 12,8 µs |
| 100 anillos | 240 | 339 | 23,7 µs | 45,2 µs |
| 400 anillos | 880 | 1279 | 93,3 µs | 176,6 µs |

**El motor es aproximadamente el doble de lento que el código que
sustituye, y eso hay que decirlo.** No es el algoritmo —los dos resuelven la
pertenencia por puentes, en tiempo lineal—, es la foto: copiar los átomos
con su símbolo, construir las vecindades contiguas y los dos índices de ida
y vuelta cuesta más que armar una lista de pares de identificadores.

Lo que se compra con ello: identidad persistente mapeada en los dos
sentidos, política de conectividad declarada, y una estructura que sirve
para todo lo demás —ciclos, simetría, electrones, grupos— en vez de para una
sola pregunta.

Lo que se ha hecho para que cueste menos: la foto de topología no cuenta
hidrógenos implícitos ni marcas de aromaticidad, que era la mitad del gasto,
y la tabla de elementos contesta de inmediato a los doce elementos que
aparecen en el 99 % de los átomos de una molécula orgánica.

## Lo que se nota en la ventana

Ejemplo `medidas`, documento de 914 átomos y 996 enlaces, mediana de las
repeticiones. La columna «D13» es la medida anterior a esta campaña.

| Operación | D13 | Con el motor | Δ |
| --- | ---: | ---: | ---: |
| Abrir | 7,85 ms | 7,86 ms | = |
| Guardar | 3,94 ms | 3,92 ms | −0,5 % |
| Repintar la vista | 4,26 ms | 4,25 ms | = |
| Copiar | 1,22 ms | 1,22 ms | = |
| Pegar | 6,41 ms | 6,51 ms | +1,6 % |
| Deshacer | 2,62 ms | 2,66 ms | +1,5 % |
| Rotar 90° | 3,15 ms | 3,34 ms | +6,0 % |
| Mover la selección | 315,31 ms | 318,99 ms | +1,2 % |
| Seleccionar con el lazo | 224,80 ms | 225,81 ms | +0,4 % |
| Insertar | 1619,97 ms | 1607,91 ms | −0,7 % |

Todo queda dentro del ruido salvo el giro, que sube un 6 % —dos décimas de
milisegundo— porque vuelve a preguntar por los anillos al rehacer el dibujo.

## Lo que falta

**Las cachés, CPE-13, no están hechas.** Es lo que de verdad arreglaría
esto: hoy cada consulta reconstruye la foto, y en un fotograma se pregunta
por los anillos más de una vez. Una caché en el documento exige un contador
de ediciones que hoy no existe, y ponerlo mal —no invalidar en alguna ruta
de edición— significaría dibujar anillos que ya no están. Eso es peor que
doscientos microsegundos, así que se deja escrito en vez de hacerse deprisa.
