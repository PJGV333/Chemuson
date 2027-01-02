#!/bin/bash
# Comprueba una entrega ya armada, por sí sola: que lo que lleva dentro arranca, dice su versión, sabe
# química y no necesita nada que no esté en el sistema.
#
#   entrega.sh CARPETA
#
# Devuelve 0 sólo si todo salió bien. La revisión larga es sin-python.sh.
set -uo pipefail
carpeta=$(cd "${1:?falta la carpeta de la entrega}" && pwd -P) || exit 2
version=$(sed -n 's/^version *= *"\(.*\)"/\1/p' "$(dirname "$0")/../../Cargo.toml" | head -1)
sala=$(mktemp -d)
trap 'rm -rf "$sala"' EXIT
mal=0
mira() {
  local que=$1
  shift
  if "$@"; then echo "  bien: $que"; else echo "  FALLA: $que"; mal=$((mal + 1)); fi
}
# Sin las variables de quien compila, y con otra carpeta personal.
solo() { env -i PATH=/usr/bin:/bin HOME="$sala" XDG_RUNTIME_DIR="$sala" timeout 30 "$@"; }
dice() { local patron=$1; shift; solo "$@" < /dev/null 2> /dev/null | grep -qF -- "$patron"; }
quimica() {
  printf '%s\n' '{"mode":"diagnostics"}' | solo "$carpeta/bin/$1" --servicio-quimico 2> /dev/null | grep -q '"rdkit":"'
}
enlaces() { local l; l=$(ldd "$carpeta/bin/$1" 2>&1) && ! printf '%s' "$l" | grep -qiE "not found|no se encontr"; }
limpio() { ! LC_ALL=C grep -qaF "chemuson-entrega." "$carpeta/bin/$1"; }

echo "Entrega: $carpeta"
for binario in chemuson-desktop chemuson-cli; do
  mira "$binario dice $version" dice "$version" "$carpeta/bin/$binario" --version
  mira "$binario encuentra sus bibliotecas" enlaces "$binario"
  mira "$binario responde con RDKit" quimica "$binario"
  mira "$binario no guarda la ruta de la compilación" limpio "$binario"
done
mira "la CLI nombra una molécula" dice '"ethanol"' "$carpeta/bin/chemuson-cli" name --smiles CCO
dibuja() {
  solo "$carpeta/bin/chemuson-cli" draw --smiles 'c1ccccc1O' --out "$sala/fenol.cmsn" > /dev/null &&
    solo "$carpeta/bin/chemuson-cli" export --in "$sala/fenol.cmsn" --out "$sala/fenol.svg" > /dev/null &&
    grep -q "<path\|<line\|<text" "$sala/fenol.svg"
}
mira "la CLI dibuja y exporta" dibuja
for recurso in LICENSE LÉEME.txt share/applications/chemuson.desktop share/icons/hicolor/256x256/apps/chemuson.png; do
  mira "lleva $recurso" test -s "$carpeta/$recurso"
done
[ "$mal" = 0 ] && echo "la entrega está bien" || echo "la entrega tiene $mal problemas"
exit $((mal > 0))
