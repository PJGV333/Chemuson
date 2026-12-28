# Diseño

## Principios que mandan sobre lo demás

1. **El renderizador no toca la química.** Ninguna preferencia estética puede
   alterar conectividad, orden de enlace, carga, isótopos, radicales,
   aromaticidad ni configuración estereoquímica. Una línea gruesa usada para
   el borde anterior de una proyección no es una declaración tetraédrica.
2. **Un defecto visual no se arregla moviendo átomos.** La unión se resuelve
   como geometría continua en el contorno, no desplazando lo que hay debajo.
3. **Nada se da por bueno porque pase una prueba automática.** Las pruebas
   detectan lo que se sabe mirar; la revisión visual decide. Y al revés: una
   revisión visual sin prueba no impide la regresión siguiente.
4. **Las cifras se miden donde se usan.** Un tiempo de arranque medido dentro
   del proceso de pruebas no es un tiempo de arranque. Un código de salida
   detrás de una tubería no es un código de salida.

## Decisiones de diseño

Están en `docs/native-consolidation/DECISIONS.md`, numeradas de D1 a D9 más
las convenciones editoriales de C13, cada una con su motivo y lo que se
descartó. Las que afectan al contrato:

- **D3**: un halógeno suelto se pregunta, no se corrige. Siete estados
  distinguidos; sólo el neutro aislado sin estado produce un aviso, y es
  informativo.
- **D5**: un descriptor deducido no es un cambio del dibujo. De aquí salen las
  generaciones numeradas y la cancelación.
- **D8**: una plantilla responde de su molécula, no sólo de su dibujo.

## Geometría de las uniones

Cada enlace aporta un brazo (dirección, semianchura, recorte). Con dos o más
brazos efectivos se construye el contorno conjunto: ingletes limitados a 2,2
semianchuras, **acortados** y no suprimidos cuando se pasan, con bisel como
alternativa. Con un solo brazo que cierre, remate redondo del radio de su
semianchura orientado según el brazo, más los puntos del borde del trazo a la
altura del átomo. El resultado es una sola pieza de tinta.
