# Diseño

## Hidrógenos declarados
**Causa.** Dos huecos. `molfile::read` lee el campo de valencia `vvv` y sólo hace caso del 15
(valencia cero); y `prepare::payload` no manda a RDKit los hidrógenos que el documento tiene
fijados. Lo primero pierde el `H` al entrar; lo segundo, al calcular y al exportar.

**Regla.** Si el bloque declara la valencia de un átomo, sus hidrógenos son esa valencia menos
los enlaces, y se guardan en `explicit_h` sólo cuando el documento no deduciría los mismos. No
hay ninguna lista de moléculas ni de grupos, y un `P=O` dibujado sin declarar nada sigue
avisando y no recibe hidrógenos del documento.

**Lo que se descarta.** Subir la valencia por defecto del fósforo o del azufre: pondría
hidrógenos en dibujos a medias que nadie ha declarado.

## Masas
La composición de una especie lleva isótopos y carga aparte de los elementos. La masa molar de
un isótopo marcado es la de ese isótopo. `monoisotopic` es la de la especie neutra contada
átomo a átomo; la de un ion descuenta los electrones, y m/z sólo existe con carga.

## Estereoquímica no cubierta
`chemuson_cpe::coverage` señala familias por su estructura, sin geometría y sin afirmar
quiralidad: *potencial* no es *estable*. Un eje biarílico nunca se da por atropisómero.

## Alenos y cumulenos
P-93.4.2.2 y P-93.4.2.3: número par de dobles, eje y *M*/*P*; impar, plano y *Z*/*E*. La
geometría se lee de las cuñas de los extremos, que el `.cmsn` ya conserva. No se escribe en
los formatos que no la llevan: se avisa de la pérdida.

## Presupuesto CIP
Se cuenta por **evaluación** (un centro pide una y un doble enlace dos) y se reparte primero
por fragmentos, para que añadir una molécula aparte no le quite letras a otra.

## Laboratorio
Fuera del producto, en `tools/cmvl`. Todo son archivos: JSON, JSONL, CSV, CMSN, SVG y PNG. Una
referencia lleva siempre su procedencia, y lo que propone un modelo generativo no puede ser
nunca una referencia.
