# Observaciones manuales del propietario

Lo que el propietario ha visto probando la aplicación, tal cual, para que no
se pierda aunque la campaña se interrumpa. Cada entrada dice si está
corregida, en qué commit, o por qué sigue abierta.

## E01 — Los orbitales híbridos se leen peor que antes

**Estado: hecha.** Falta que el propietario la mire en la aplicación.

El propietario prefiere el estilo sombreado de ChemUSON al de ChemDraw y
quiere conservarlo. Lo que había empeorado, en sus palabras: los híbridos,
los cuatro sp³, la superposición de lóbulos, la dificultad para ver la
orientación espacial, figuras demasiado compactas y lóbulos poco
diferenciados.

Lo primero que se probó fue **subir el nivel del contorno** para estrechar
el lóbulo, y no sirve: la forma de ψ no depende de la escala radial, así que
un contorno más alto da la misma figura más pequeña y algo ahuecada por
dentro. El lóbulo del 10 % de un híbrido es ancho porque la parte radial
tiene cola larga y la angular `1 + λ·cos θ` dirige poco. Queda escrito en
`ORBITALS.md`: la función no se toca para que el dibujo salga más bonito.

Lo que sí se ha hecho, todo en el dibujo:

- **Contorno de cada lóbulo** en los montajes de varios —los tres sp², los
  cuatro sp³—. Era lo que faltaba: sin línea, los rellenos se funden en una
  mancha y da igual lo que midan. Con línea se cuentan.
- El estrechamiento lateral pasa de 0,40 —que deformaba el lóbulo en una
  hoja— a **0,50**, y cada lóbulo se separa del núcleo **0,06** de su largo,
  que es lo que hace que los contornos dejen de cruzarse en el centro.
- El tamaño al insertar sube de 0,92 a **1,10** del enlace: era eso lo que
  hacía la figura compacta, porque la caja tiene que repartirse entre cuatro
  lóbulos y no entre dos.
- El cuarto sp³, el que apunta a quien mira, se dibuja al **0,62**: es
  escorzo, y así está dicho en el código.
- El campo `stroke_shaded_lobes` del `.cmsn`, que estaba en el formato sin
  que nadie lo mirara, ahora manda: el contorno se puede quitar o pedir en
  cualquier orbital desde el panel de propiedades.

Solape medido entre lóbulos: 22,4 → 18,9 % en el sp², 25,4 → 24,2 % en el
sp³. Lo que cambia de verdad no es ese número, sino que hay un relleno y un
contorno por lóbulo. Prueba: `the_hybrids_of_an_atom_can_be_counted`.

Los híbridos sueltos y el resto del catálogo **no se han tocado**.

Láminas antes y después:
`~/Documentos/ChemUSON-evidencias/cpe/03-hibridos/`.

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

## E04 — La segunda línea de los dobles enlaces en heterociclos

**Qué pasaba.** En un C=N la línea secundaria salía casi tan larga como la
principal. Medido: exactamente igual de larga, razón 1,00, frente al 0,65
del benceno.

**Por qué.** El dibujo tenía una regla —si alguno de los dos átomos no era
carbono, la segunda línea se dibujaba entera— puesta para que el recorte
contra el rótulo no dejara la segunda línea convertida en un guion. El
efecto real era el contrario: el acortamiento editorial desaparecía del todo.

**Qué se ha hecho.** El acortamiento se mide ahora **extremo por extremo y
desde el átomo**, no desde donde el rótulo deja el trazo. En un extremo con
rótulo, el recorte de la etiqueta ya es parte del acortamiento, y si se ha
comido más que él, por ese lado no se acorta más; en el extremo que continúa
en otro enlace, el acortamiento es el de siempre. La regla del heteroátomo
se ha quitado.

**Estado: corregido.** Razones medidas en los diez anillos: benceno 0,65;
piridina, pirimidina, pirazina, piridazina y 1,3,5-triazina 0,78 en los C=N
y N=N, 0,65 en los C=C; imidazol, pirazol, oxazol y tiazol 0,82 y 0,70.
Ninguna llega a 1,00 y ninguna baja de 0,65. Tres pruebas en
`tests/heterociclos.rs`, y la lámina en PNG, SVG y PDF en
`ChemUSON-evidencias/cpe/01-heterociclos/`, generada con el ejemplo
`heterociclos`.

**El orden químico de los enlaces no se ha tocado**, que era la condición
del propietario: la corrección es sólo de longitudes de trazo.

## E05 — Validación manual pendiente

El resto de la aplicación «parece funcionar», pero el propietario aún no ha
hecho pruebas manuales profundas. **No es una aprobación.**

## Pendientes que vienen de la auditoría de D1–D13

| | Qué | Estado |
| --- | --- | --- |
| A | Análisis elemental: la composición base sin solvatar debe estar siempre a la vista, aunque no entre en los mejores candidatos. | **hecha** |
| B | Masa monoisotópica: distinguir una especie molecular discreta de una composición con ocupación fraccionaria de disolvente; no presentar la masa de un hemihidrato como si fuera una señal de espectrometría. | **hecha** |
| C | Estereoquímica: tras reflejar una proyección, comprobar que el producto es **el enantiómero esperado**, no sólo que la clave InChI cambia. | **hecha** |
| D | CLI: `clean2d` no debe callarse los fallos de generación de coordenadas de algún componente; hay que distinguir éxito, éxito parcial y fallo. | **hecha** |
| E | CLI: evaluar un modo estricto de exportación que rechace perder información química cuando lo pida un agente. | **hecha** |

## Cómo han quedado A, B, C, D y E

**A.** La búsqueda de solvatos guarda aparte la composición **sin solvatar**
—`Hunt::base`—, pase lo que pase con el recorte de candidatos, y la ventana
la enseña siempre en su propia línea, antes de la lista y con su desviación
y sus diferencias por elemento. En la lista de solvatos ya no se repite. Es
la composición que está dibujada: quien analiza tiene que poder compararla
con lo que midió aunque el ajuste la mande al final.

**B.** `Composition::is_discrete()` dice si la composición describe una
especie molecular —cada elemento en número entero de átomos—. Un
hemihidrato no la describe: es la composición media de un sólido en el que
por cada dos moléculas hay una de agua. Se pesa, así que la masa molar
sigue dándose; la masa monoisotópica, no: la ventana enseña «—» y explica
por qué, y en la CLI el campo `monoisotopic` es nulo y aparece
`discrete_species: false`.

## Cómo han quedado C, D y E

**C.** La prueba del reflejo ya no se conforma con que la clave InChI
cambie: cambiaría igual si al reflejar se perdiera una configuración o se
invirtiera una sola. Ahora se compara **capa por capa**. En un enantiómero,
el InChI tiene idénticas la conectividad, los hidrógenos, las
configuraciones relativas `t` y el tipo `s`, y cambia sólo `m`, que es la
capa que dice cuál de los dos espejos es. Comprobado en las cuatro
proyecciones: α-D-glucosa, β-D-glucosa, β-D-ribosa y la Fischer de la
glucosa, todas con `m1` → `m0` o al revés.

**D.** `clean2d` devuelve ahora `status` con tres valores: `done` cuando
todas las moléculas se volvieron a dibujar, `partial` cuando algunas no, y
`failed` cuando ninguna. Con `partial` el archivo se escribe —lo conseguido
no se tira— y el programa termina con el código 4; con `failed` no se
escribe nada, porque guardar una copia idéntica haría pensar que algo se
volvió a dibujar. En los tres casos el resultado trae `attempted`,
`redrawn`, `projections_left_alone` y `could_not`, con el motivo de cada
molécula que no se pudo.

**E.** `export --strict` no escribe si se perdería información química. Una
imagen —PNG o SVG— se rechaza siempre con `picture_has_no_chemistry`,
porque no guarda la estructura. Un formato químico se rechaza con
`would_lose_chemistry` si el motor avisa de centros estereogénicos, dobles
enlaces o descriptores perdidos, o de que la estructura cambió o no se pudo
verificar. Sin `--strict` todo sigue como estaba.

El contrato de salida pasa a 1.1: un fallo puede traer ahora el `result` de
lo que sí se hizo. Nada de lo que había cambia de significado.

## MAN-01 — El nombre se dejaba media molécula

**Estado: corregida.** Falta que el propietario la mire en la aplicación.

`NCCCc1ccc(C(C)NCO)cc1` salía como «3-phenylpropan-1-amine», sin el alcohol, la otra amina ni la rama de etilo.
ChemDraw da «((1-(4-(3-aminopropyl)phenyl)ethyl)amino)methanol».

**Por qué.** Se elegía la cadena de carbonos más larga y se buscaba el grupo funcional sólo en ella.

**Ahora** da «({1-[4-(3-aminopropyl)phenyl]ethyl}amino)methanol», la misma estructura que ChemDraw, en el panel, la
hoja, la CLI y la numeración. Commits 3670b170, 60c2863b, 43a142a0, 1e3bd849 39c43b0b y e5f1fa43; prueba
`integridad_nombres.rs`.
