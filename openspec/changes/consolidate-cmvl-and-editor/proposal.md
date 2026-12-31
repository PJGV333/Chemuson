# Consolidación del laboratorio y del editor (CPE-V.1)

## Por qué
Una revisión independiente del laboratorio de CPE-V encontró seis problemas, y los seis se reproducen:

1. Un `id` de catálogo se usa como ruta: `../../ajena` o una ruta absoluta **borran** carpetas de fuera.
2. El comparador de identidad no ve un radical, un H declarado ni, a veces, un isótopo del hidrógeno.
3. La configuración se compara como un montón de letras: C2=S, C5=R pasa por C2=R, C5=S.
4. Cambiar el `.cmsn` de entrada no invalida su resultado, y correr un subconjunto borra los demás.
5. El esquema admite un m/z esperado que nadie compara, y otros ocho datos igual.
6. Un aleno con `@` en el SMILES pierde su configuración sin avisar.

En el editor quedan abiertas tres cosas de CPE-V: macrociclos conjugados con letras E/Z sacadas de unas
coordenadas automáticas, proyecciones de Fischer dibujadas a mano que dejaron de leerse, y la ventana en
la que un análisis viejo se puede tomar por el del dibujo actual.

## Qué cambia
- `tools/cmvl`: carpeta de trabajo segura, comparador por niveles, correspondencia estereoquímica
  global por sitio, reanudación por contenido, cobertura de propiedades y cola de nomenclatura.
- Configuración de alenos y cumulenos desde el SMILES hasta el documento y de vuelta.
- Procedencia de la geometría de los dobles enlaces de macrociclos.
- Lectura de Fischer dibujadas a mano cuando no son ambiguas.
- Estados del panel de análisis y del visor 3D.
- Pruebas por la ruta de verdad —ratón, teclado, orden, historial, guardar— de las herramientas del editor.

## Qué no cambia
La versión, el esquema del `.cmsn` (sólo campos opcionales que las versiones de antes ignoran), RDKit como
referencia de producción, el motor de nombres y el producto en Python. No hay percepción incremental (P7),
ni Clean 2D en vivo, ni dibujo por teclado.
