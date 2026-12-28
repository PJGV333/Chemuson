# Observaciones manuales del propietario

Lo que el propietario ha visto probando la aplicación, tal cual, para que no
se pierda aunque la campaña se interrumpa. Cada entrada dice si está
corregida, en qué commit, o por qué sigue abierta.

## E01 — Los orbitales híbridos se leen peor que antes

**Estado: abierta.**

El propietario prefiere el estilo sombreado de ChemUSON al de ChemDraw y
quiere conservarlo. Lo que ha empeorado, en sus palabras: los híbridos, los
cuatro sp³, la superposición de lóbulos, la dificultad para ver la
orientación espacial, figuras demasiado compactas y lóbulos poco
diferenciados.

Qué hay que mirar, por este orden: el punto de vista y la proyección (las
formas se calculan en un corte, y los cuatro sp³ no caben en un plano), el
orden de profundidad y la oclusión, la escala y el estrechamiento que se
aplica a los compuestos (`narrow`, hoy 0,40 para sp² y sp³ — se bajó desde
0,62 para que no fueran un borrón, y puede haberse pasado), los contornos y
las fases.

**No** se debe quitar la base matemática de los armónicos por razones
estéticas. Lo que hay que arreglar es la proyección gráfica, no la función.

Comparar con las láminas históricas antes de tocar nada:
`~/Documentos/ChemUSON-evidencias/native-development/09-orbitales/`.

## E02 — No se podía pegar texto en los campos de la ventana

**Qué pasaba.** Ctrl+V no hacía nada en «Insertar desde texto», ni en
ninguno de los demás campos de la ventana: el nombre a estructura, la clave
del asistente, el análisis elemental, el buscador, las preferencias.

**Por qué.** ChemUSON lleva su propio portapapeles, con su código para
Wayland y para X11, y por eso `egui-winit` está compilado **sin** su función
de portapapeles. Sin ella, egui nunca recibe el suceso de pegado que sus
campos de texto esperan, así que el campo no se entera de nada. No era un
problema de foco, ni de modales, ni de Wayland: era que faltaba el puente.

**Qué se ha hecho.** Cuando un campo tiene el foco, Ctrl+V, Ctrl+C y Ctrl+X
se recogen antes de que lleguen a las órdenes de la aplicación y se
convierten en lo que egui entiende: al pegar, el texto del portapapeles de
ChemUSON se le entrega como suceso de pegado; al copiar o cortar, lo que
egui dice que hay seleccionado sale al portapapeles de ChemUSON. El pegado
en la hoja no cambia.

**Estado: corregido.** Tres pruebas en `tests/pegado.rs`: el campo se llena
con el texto del portapapeles y se puede seguir escribiendo detrás, el
pegado no toca la hoja, y copiar y cortar dentro del campo funcionan. La
lectura del portapapeles del sistema es la misma que ya usaba el pegado en
la hoja, que el propietario tiene comprobada.

## E03 — Nombre IUPAC complejo a estructura (calixareno)

**Estado: abierta, conservada como caso de aceptación futuro.**

ChemDraw reconstruyó un calixareno desde este nombre, que el propietario
guarda como referencia:

```
methyl 2-[[5,11,17,23-tetra-tert-butyl-26,27,28-tris(2-methoxy-2-oxoethoxy)-25-pentacyclo[19.3.1.13,7.19,13.115,19]octacosa-1(24),3,5,7(28),9,11,13(27),15(26),16,18,21(25),22-dodecaenyl]oxy]acetate
```

Cuidado: la escritura plana ha perdido los superíndices de los localizadores
de puente —`1³,⁷`, `1⁹,¹³`, `1¹⁵,¹⁹`— y el formato de `tert`. El nombre, tal
como está escrito, no es inequívoco sin recuperar esa tipografía.

**Son dos capacidades distintas**: estructura → nombre (lo que ChemUSON hace)
y nombre → estructura (análisis léxico, sintáctico y semántico de la
nomenclatura, que ChemUSON no hace). Lo segundo es una campaña propia. No se
debe reconocer este compuesto por coincidencia de texto, ni declarar la
reconstrucción correcta porque salga una figura: habría que comprobar
conectividad, fórmula, grupos funcionales, el macrociclo y la identidad
química contra referencias independientes.

## E04 — Dobles enlaces en heterociclos

**Estado: ver PROGRESS.md.**

En las miniaturas de heterociclos, la línea secundaria de un C=N sale casi
tan larga como la principal, mientras que en los C=C interiores del mismo
anillo sí se acorta. El recorte contra la etiqueta del heteroátomo se está
comiendo el acortamiento editorial de la segunda línea.

Pruebas visuales pedidas: piridina, pirimidina, pirazina, piridazina,
imidazol, pirazol, triazoles, oxazol, tiazol, triazina y melamina, en
miniatura, lienzo, SVG y PDF. **No** se toca el orden químico del enlace para
arreglar un problema gráfico, y no se aplica la misma regla a los carbonilos
exocíclicos.

## E05 — Validación manual pendiente

El resto de la aplicación «parece funcionar», pero el propietario aún no ha
hecho pruebas manuales profundas. **No es una aprobación.**

## Pendientes que vienen de la auditoría de D1–D13

| | Qué | Estado |
| --- | --- | --- |
| A | Análisis elemental: la composición base sin solvatar debe estar siempre a la vista, aunque no entre en los mejores candidatos. | abierta |
| B | Masa monoisotópica: distinguir una especie molecular discreta de una composición con ocupación fraccionaria de disolvente; no presentar la masa de un hemihidrato como si fuera una señal de espectrometría. | abierta |
| C | Estereoquímica: tras reflejar una proyección, comprobar que el producto es **el enantiómero esperado**, no sólo que la clave InChI cambia. | abierta |
| D | CLI: `clean2d` no debe callarse los fallos de generación de coordenadas de algún componente; hay que distinguir éxito, éxito parcial y fallo. | abierta |
| E | CLI: evaluar un modo estricto de exportación que rechace perder información química cuando lo pida un agente. | abierta |
