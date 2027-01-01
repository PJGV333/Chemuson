# Diseño

## Un grupo cargado es el mismo grupo con otra terminación
`characteristic.rs` ya separa qué átomos forman un grupo (`Swap`) de qué función tiene. Las amidas cargadas reutilizan el
`Swap` de su ácido, así que «etanotioamidio», «metanosulfonamidilio» o «bencenocarboximidamidio» salen sin una entrada por
palabra. Lo mismo el óxido de nitrilo: el nitrilo y la clase detrás.

## Una palabra que vale para varios tautómeros no da un nombre preferido
«Uronio» e «-imidamidio» nombran el catión entero, no dónde está cada hidrógeno. Si con esa palabra otro lector reconstruiría
otro tautómero, se escribe el nombre que sí lo distingue y se marca como general.

## El texto de la norma y la estructura son dos preguntas
Ninguna medida puede tapar a la otra. La igualdad tipográfica nunca pliega mayúsculas ni quita espacios entre palabras.

## Sin información de depuración por defecto
Hay más de cien ejecutables de prueba y cada uno la repetía. Quien use un depurador tiene el perfil `depurar`, en su propia
carpeta. Nada se borra solo: `packaging/desarrollo/espacio.sh` enseña antes de borrar y sólo mira la carpeta de este proyecto.
