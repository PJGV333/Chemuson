#!/bin/bash
# Comprueba que el programa entregado no usa Python para nada: ni bibliotecas
# enlazadas, ni intérpretes, ni procesos hijos.
set -uo pipefail
binario=${1:-$(cd "$(dirname "$0")/../.." && pwd)/target/release/chemuson-desktop}
fallos=0
aviso() { echo "FALLA: $1"; fallos=$((fallos + 1)); }

echo "== Programa: $binario"
ls -l "$binario" | awk '{print "  tamaño: " $5 " bytes"}'

echo "== Bibliotecas enlazadas"
ldd "$binario" | sed 's/^/  /'
if ldd "$binario" | grep -qi "python\|Qt"; then
  aviso "enlaza con Python o con Qt"
fi

echo "== Nombres de Python dentro del ejecutable"
encontrados=$(strings -a "$binario" | grep -ciE "libpython|PyQt6|site-packages|/usr/bin/python" || true)
echo "  coincidencias: $encontrados"
[ "$encontrados" = 0 ] || aviso "el ejecutable menciona Python"

echo "== En marcha, sin Python en el PATH y sin HOME del usuario"
sala=$(mktemp -d)
limpio=$(mktemp -d)
for programa in python python3 pip pip3; do
  command -v "$programa" > /dev/null && printf '#!/bin/sh\necho "SE LLAMÓ A %s" >> %s/llamadas.txt\nexit 127\n' \
    "$programa" "$sala" > "$limpio/$programa" && chmod +x "$limpio/$programa"
done
export HOME=$sala XDG_RUNTIME_DIR=$sala PATH=$limpio:/usr/bin:/bin
"$binario" --servicio-quimico < /dev/null > "$sala/servicio.txt" 2>&1 &
servicio=$!
sleep 1
hijos=$(pgrep -P $servicio -a || true)
echo "  procesos hijos del servicio químico: ${hijos:-ninguno}"
kill $servicio 2>/dev/null
wait $servicio 2>/dev/null
if [ -s "$sala/llamadas.txt" ]; then
  aviso "se intentó ejecutar Python: $(cat "$sala/llamadas.txt")"
else
  echo "  no se llamó a ningún intérprete"
fi
rm -rf "$sala" "$limpio"

echo
if [ "$fallos" = 0 ]; then
  echo "Sin rastro de Python."
else
  echo "$fallos comprobaciones fallaron."
fi
exit $fallos
