# Diseño

## Publicar en `gh-pages`
Un repositorio tiene un solo sitio. Se sigue sirviendo desde la rama y no desde Actions: `deploy-pages` sustituye el sitio entero, y obligaría a cada publicación a reconstruir lo de las demás.
El publicador arma el árbol nuevo con las órdenes internas de git, sin copiar los 14 000 archivos del canal: parte del último commit, cambia su carpeta y los índices, y comprueba que no cambió nada más.
El envío es sin forzar. Si otra publicación se adelantó, git lo rechaza y se rehace sobre lo nuevo. No se usa `concurrency`: cuando hay varias ejecuciones en espera, GitHub cancela las intermedias, y se perdería una publicación.

## Leer en la CLI
Manda la extensión de `--in`. Un archivo que empieza por `{` se lee como documento aunque se llame `.mol`, porque hasta ahora funcionaba. Un SDF con varias estructuras pide `--record`; no se
elige por quien pregunta. Los avisos del lector salen en `warnings`.

## Lo que no se hace
- No se vuelven a firmar los resúmenes de OSTree: la clave no está aquí. Conservan la dirección antigua del icono y de la página, que es decorativa.
- No se añaden RXN, MOL2 ni PDB: no hay lector.
