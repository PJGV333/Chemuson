# Nota de versión (borrador para la próxima release)

**Estereoquímica de archivos `.mol` exportados con beta.4 o anteriores.**
Los `.mol` de moléculas quirales dibujadas a mano y exportadas con ChemUSON
`0.3.0-beta.4` o versiones anteriores pueden contener el enantiómero
equivocado: la exportación no invertía el eje Y de las coordenadas de pantalla.
Los archivos `.mol` exportados con esta versión (y posteriores) son correctos;
si conservás exportaciones antiguas de moléculas quirales dibujadas a mano,
**volver a exportarlas** desde ChemUSON. Las moléculas importadas (SMILES/MOL)
no se ven afectadas en su SMILES/nombre, pero sus `.mol` antiguos tampoco
deben fiarse: reexportá también esos. Los documentos nativos `.cmsn` y las
plantillas de la biblioteca se verifican al abrir/guardar y ofrecen resolución
con vista previa (ver notas de la release).
