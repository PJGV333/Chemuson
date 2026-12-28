#!/bin/bash
# Comprueba que el programa entregado funciona por sí solo y que no hay Python
# por ninguna parte. Falla si algo no se puede comprobar: callar no es aprobar.
#
#   sin-python.sh [ejecutable]
#
# Devuelve 0 sólo si todas las comprobaciones se hicieron y salieron bien.
set -uo pipefail

binario=${1:-$(cd "$(dirname "$0")/../.." && pwd)/target/release/chemuson-desktop}
fallos=0
hechas=0

bien() { echo "  bien: $1"; hechas=$((hechas + 1)); }
falla() { echo "  FALLA: $1"; fallos=$((fallos + 1)); hechas=$((hechas + 1)); }
# Lo que no se puede comprobar cuenta como fallo, no como ausencia de noticias.
sin_comprobar() { echo "  SIN COMPROBAR: $1"; fallos=$((fallos + 1)); hechas=$((hechas + 1)); }

titulo() { echo; echo "== $1"; }

terminar() {
    echo
    if [ "$fallos" = 0 ]; then
        echo "$hechas comprobaciones, todas bien: ni rastro de Python."
    else
        echo "$hechas comprobaciones, $fallos con problema."
    fi
    exit $((fallos > 0))
}

# --- 1. El programa ----------------------------------------------------------
titulo "Programa: $binario"
if [ ! -e "$binario" ]; then
    falla "no existe"
    terminar
fi
if [ ! -f "$binario" ]; then
    falla "no es un archivo"
    terminar
fi
if [ ! -x "$binario" ]; then
    falla "no se puede ejecutar (faltan permisos)"
    terminar
fi
bien "existe y se puede ejecutar ($(stat -c%s "$binario") bytes)"

magia=$(head -c4 "$binario" | od -An -tx1 | tr -d ' \n')
case "$magia" in
    7f454c46) bien "es un ejecutable ELF" ;;
    4d5a*) bien "es un ejecutable de Windows" ;;
    *) falla "no parece un ejecutable (empieza por $magia)"; terminar ;;
esac

# --- 2. Herramientas que hacen falta ----------------------------------------
titulo "Herramientas"
for herramienta in ldd strings od timeout; do
    if command -v "$herramienta" > /dev/null; then
        bien "$herramienta"
    else
        sin_comprobar "falta $herramienta: no se puede terminar la revisión"
        terminar
    fi
done

# --- 3. Bibliotecas con las que enlaza --------------------------------------
titulo "Bibliotecas enlazadas"
if ! enlazadas=$(ldd "$binario" 2>&1); then
    falla "ldd no pudo leer el programa: $enlazadas"
else
    echo "$enlazadas" | sed 's/^/    /'
    if [ -z "$enlazadas" ]; then
        sin_comprobar "ldd no dijo nada"
    elif echo "$enlazadas" | grep -qi "not found"; then
        falla "falta alguna biblioteca en esta máquina"
    elif echo "$enlazadas" | grep -qiE "python|libQt|PyQt"; then
        falla "enlaza con Python o con Qt"
    else
        bien "sólo bibliotecas del sistema, sin Python ni Qt"
    fi
fi

# --- 4. Nombres dentro del ejecutable ---------------------------------------
titulo "Nombres de Python dentro del ejecutable"
if ! textos=$(strings -a "$binario" 2>/dev/null); then
    sin_comprobar "strings no pudo leer el programa"
elif [ -z "$textos" ]; then
    sin_comprobar "strings no encontró ningún texto: algo va mal"
else
    # Los nombres largos se buscan sin mirar mayúsculas. «pyo3» no: son
    # cuatro letras, y en un ejecutable sin recortar —el de depuración pasa
    # de 600 MB— aparece por casualidad cualquier secuencia de cuatro bytes
    # («pYO3» salió así). Las grafías reales son tres, y la que usan los
    # símbolos y las rutas de ese crate es siempre la minúscula.
    sospechas=$(printf '%s\n' "$textos" |
        grep -E "[Ll][Ii][Bb][Pp][Yy][Tt][Hh][Oo][Nn]|[Pp][Yy][Qq][Tt][0-9]|site-packages|dist-packages|/usr/bin/python|pyo3|PyO3|PYO3" |
        head -5)
    if [ -n "$sospechas" ]; then
        printf '    %s\n' "$sospechas"
        falla "el ejecutable menciona Python"
    else
        bien "ninguna mención a Python, PyQt o PyO3"
    fi
fi

# --- 5. Química de verdad, por el protocolo nativo --------------------------
titulo "Química real por el protocolo nativo"
sala=$(mktemp -d); trap 'rm -rf "$sala" "$falsos" 2>/dev/null' EXIT
# Intérpretes falsos: si alguien llama a Python, queda escrito.
falsos=$(mktemp -d)
for programa in python python3 pip pip3 conda; do
    printf '#!/bin/sh\necho "se llamó a %s" >> %s/llamadas.txt\nexit 127\n' \
        "$programa" "$sala" > "$falsos/$programa"
    chmod +x "$falsos/$programa"
done

aspirina_inchi='InChI=1S/C9H8O4/c1-6(10)13-8-5-3-2-4-7(8)9(11)12/h2-5H,1H3,(H,11,12)'
cat > "$sala/peticiones.txt" <<PETICIONES
{"mode":"diagnostics"}
{"mode":"to_molblock","value":"$aspirina_inchi","format":"inchi"}
{"mode":"validate_smiles","value":"CC(=O)Oc1ccccc1C(=O)O"}
{"mode":"validate_smiles","value":"C1CC"}
PETICIONES

mkfifo "$sala/entrada"
# El servicio arranca sin Python en el PATH y con otra carpeta personal.
env -i PATH="$falsos:/usr/bin:/bin" HOME="$sala" XDG_RUNTIME_DIR="$sala" \
    "$binario" --servicio-quimico < "$sala/entrada" > "$sala/respuestas.txt" 2> "$sala/errores.txt" &
servicio=$!
exec 9> "$sala/entrada"
if ! kill -0 $servicio 2>/dev/null; then
    falla "el servicio químico no arrancó"
else
    bien "el servicio químico arrancó (pid $servicio)"
    cat "$sala/peticiones.txt" >&9
    # Esperar a las cuatro respuestas, sin quedarse colgado.
    for _ in $(seq 100); do
        [ "$(wc -l < "$sala/respuestas.txt")" -ge 4 ] && break
        sleep 0.1
    done

    titulo "Bibliotecas cargadas con el servicio en marcha"
    if [ -r "/proc/$servicio/maps" ]; then
        cargadas=$(awk '{print $NF}' "/proc/$servicio/maps" | grep '^/' | sort -u)
        printf '    %s\n' $cargadas
        if printf '%s\n' "$cargadas" | grep -qiE "python|libQt"; then
            falla "cargó una biblioteca de Python o de Qt mientras trabajaba"
        else
            bien "ninguna biblioteca de Python ni de Qt cargada"
        fi
    elif kill -0 $servicio 2>/dev/null; then
        sin_comprobar "no se pudieron leer las bibliotecas cargadas"
    else
        falla "el servicio terminó antes de poder mirar sus bibliotecas"
    fi

    titulo "Procesos secundarios del servicio"
    hijos=$(pgrep -P $servicio -a 2>/dev/null)
    if [ -n "$hijos" ]; then
        printf '    %s\n' "$hijos"
        if printf '%s\n' "$hijos" | grep -qiE "python|pip|conda"; then
            falla "lanzó un proceso de Python"
        else
            bien "sus procesos hijos no son de Python"
        fi
    else
        bien "no lanzó ningún proceso hijo"
    fi

    exec 9>&-
    # Al cerrarse su entrada debe terminar solo; si no, se le acaba la espera.
    for _ in $(seq 30); do
        kill -0 $servicio 2>/dev/null || break
        sleep 0.1
    done
    if kill -0 $servicio 2>/dev/null; then
        falla "no terminó al cerrarse su entrada"
        kill -9 $servicio 2>/dev/null
    fi
    wait $servicio 2>/dev/null
    estado=$?

    titulo "Respuestas de la química"
    respuestas=$(wc -l < "$sala/respuestas.txt")
    if [ "$respuestas" -lt 4 ]; then
        falla "sólo contestó a $respuestas de 4 peticiones (terminó con $estado): $(head -c 200 "$sala/errores.txt")"
    else
        bien "contestó a las cuatro peticiones"
        version=$(sed -n 1p "$sala/respuestas.txt")
        molblock=$(sed -n 2p "$sala/respuestas.txt")
        acepta=$(sed -n 3p "$sala/respuestas.txt")
        rechaza=$(sed -n 4p "$sala/respuestas.txt")

        if printf '%s' "$version" | grep -q '"ok":true' && printf '%s' "$version" | grep -q '"rdkit":"'; then
            bien "RDKit $(printf '%s' "$version" | sed -n 's/.*"rdkit":"\([^"]*\)".*/\1/p') e InChI $(printf '%s' "$version" | sed -n 's/.*"inchi":"\([^"]*\)".*/\1/p') responden"
        else
            falla "el servicio no dijo qué versión de RDKit usa: $version"
        fi

        # La aspirina leída desde su InChI debe salir con 13 átomos y 13 enlaces.
        if printf '%s' "$molblock" | grep -q '"ok":true' && printf '%s' "$molblock" | grep -q '13 13  0  0'; then
            bien "la aspirina, leída de su InChI, sale con 13 átomos y 13 enlaces"
        else
            falla "la aspirina no se reconstruyó como se esperaba: $(printf '%s' "$molblock" | head -c 200)"
        fi

        if printf '%s' "$acepta" | grep -q '"ok":true'; then
            bien "acepta un SMILES correcto"
        else
            falla "rechazó un SMILES correcto: $acepta"
        fi
        # Control negativo: una estructura imposible tiene que rechazarse.
        if printf '%s' "$rechaza" | grep -q '"ok":false'; then
            bien "rechaza un SMILES imposible"
        else
            falla "dio por bueno un SMILES imposible: $rechaza"
        fi
    fi
fi

titulo "Llamadas a un intérprete"
if [ -s "$sala/llamadas.txt" ]; then
    printf '    %s\n' "$(cat "$sala/llamadas.txt")"
    falla "se intentó ejecutar Python"
else
    bien "no se llamó a ningún intérprete"
fi

# --- 6. La ventana entera, si hay escritorio --------------------------------
titulo "Aplicación gráfica"
if [ "${binario##*/}" = "chemuson-cli" ]; then
    echo "    esto es la CLI, que no abre ventana: nada que mirar aquí"
elif [ -z "${WAYLAND_DISPLAY:-}${DISPLAY:-}" ]; then
    echo "    sin sesión gráfica: esta parte se comprueba aparte, en sesión aislada"
else
    env -i PATH="$falsos:/usr/bin:/bin" HOME="$sala" \
        WAYLAND_DISPLAY="${WAYLAND_DISPLAY:-}" DISPLAY="${DISPLAY:-}" \
        XDG_RUNTIME_DIR="${XDG_RUNTIME_DIR:-$sala}" XDG_CONFIG_HOME="$sala" XDG_CACHE_HOME="$sala" \
        "$binario" > "$sala/ventana.txt" 2>&1 &
    ventana=$!
    sleep 3
    if ! kill -0 $ventana 2>/dev/null; then
        falla "la ventana se cerró sola: $(head -c 200 "$sala/ventana.txt")"
    else
        cargadas=$(awk '{print $NF}' "/proc/$ventana/maps" 2>/dev/null | grep '^/' | sort -u)
        if [ -z "$cargadas" ]; then
            sin_comprobar "no se pudieron leer las bibliotecas de la ventana"
        elif printf '%s\n' "$cargadas" | grep -qiE "python|libQt"; then
            printf '%s\n' "$cargadas" | grep -iE "python|libQt" | sed 's/^/    /'
            falla "la ventana cargó Python o Qt"
        else
            bien "la ventana no carga Python ni Qt ($(printf '%s\n' "$cargadas" | wc -l) bibliotecas)"
        fi
        hijos=$(pgrep -P $ventana -a 2>/dev/null)
        if printf '%s\n' "$hijos" | grep -qiE "python|pip|conda"; then
            falla "la ventana lanzó un proceso de Python"
        else
            bien "los procesos de la ventana son suyos: ${hijos:-ninguno}"
        fi
        kill $ventana 2>/dev/null
        wait $ventana 2>/dev/null
    fi
fi

terminar
