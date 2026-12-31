# Diseño

## Laboratorio
- **El id no es una ruta.** Dos barreras: el esquema sólo admite `[A-Za-z0-9][A-Za-z0-9_-]{0,63}` sin nombres
  reservados de Windows ni dos que sólo cambien en mayúsculas; y los archivos se llaman como diga
  `carpeta.nombre_interno`, que lleva un resumen y no puede salir de su carpeta aunque el esquema fallara.
- **Sólo se borra lo propio.** Las temporales salen de `mkdtemp`, llevan marca y se apuntan; borrar otra cosa es
  un error. La carpeta de salida lleva marca y cerrojo: una con archivos ajenos se rechaza.
- **Identidad sin ChemUSON ni RDKit.** `identidad.py` lee el `.cmsn` y decide solo. Un campo que no conoce no
  se ignora: la comparación queda incompleta.
- **Una sola correspondencia global.** Refinado de colores y búsqueda con tope. Las letras se comparan bajo un
  mismo emparejamiento de toda la molécula, no centro a centro.
- **Diario que sólo crece**, con suma por línea: la última buena de cada caso vale.
- **Descartado**: una base de datos, por el peso; InChIKey como prueba única, porque no ve enlaces dativos,
  abreviaturas ni algunos tautómeros; y aceptar dos letras iguales en número.

## Editor
Las decisiones de V.1-F a V.1-I se apuntan en `docs/cpe/CAMPAIGN_V1.md` según se toman, con su prueba.
