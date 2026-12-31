# Fiabilidad científica del CPE y laboratorio de validación (CPE-V)

## Por qué
CPE-IV dejó el motor sólido en centros y dobles enlaces, pero la revisión posterior y la
batería de partida de esta campaña muestran defectos que no son de cobertura:

- La prueba de la suite CIP de 2018 imprime las discrepancias y **sale bien igualmente**.
- 23 de 258 estructuras pequeñas cambian de molécula al leerlas de un SMILES, sin aviso:
  `C[PH2]=O` se lee como `CP=O`, `[SH4]` como `S`, `[Na]` como `NaH`. Los 39 casos `P–H` de
  CPE-IV son la parte visible de lo mismo.
- Un ion no tiene masa en la línea de órdenes, y un isótopo declarado no cuenta en ella.
- Que no salga un sitio estereogénico se puede leer como que no lo hay.
- El reparto del trabajo de las reglas 3 a 5 cuenta sitios y no evaluaciones.

Además hace falta con qué comprobar miles de estructuras sin depender de un modelo de IA.

## Qué cambia
- La validación externa falla de verdad, contra un inventario caso a caso.
- Los hidrógenos declarados en la entrada se conservan de extremo a extremo.
- Las masas salen de la especie dibujada: isótopos, carga y m/z sólo de iones.
- El motor dice qué estereoquímica **no** ha evaluado, y asigna alenos y cumulenos.
- El presupuesto CIP se cuenta por evaluación y por fragmento.
- Las clases de simetría dejan de ser cuadráticas en cadenas.
- `tools/cmvl`: laboratorio externo al producto, en Python de biblioteca estándar y RDKit.

## Qué no cambia
La versión, el formato `.cmsn`, RDKit como referencia de producción, el motor de nombres,
la numeración de fusionados ni la interfaz. No hay caché de percepción (P7), ni Clean 2D
automático, ni dibujo por teclado: sólo sus diseños.
