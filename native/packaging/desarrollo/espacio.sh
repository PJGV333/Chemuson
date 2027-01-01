#!/bin/bash
# Lo que ocupa la compilación de ChemUSON, y cómo liberarlo sin perder los ejecutables finales.
#
#   espacio.sh                      qué hay y cuánto ocupa; no toca nada
#   espacio.sh intermedios          enseña lo que se borraría: objetos, incremental y pruebas
#   espacio.sh intermedios --hacer  lo borra; quedan chemuson-desktop y chemuson-cli de cada perfil
#   espacio.sh pruebas [--hacer]    sólo los perfiles de desarrollo (debug y depurar)
#   espacio.sh todo [--hacer]       toda la carpeta de compilación, ejecutables incluidos
#
# Sólo mira la carpeta de compilación de este proyecto (`native/target`, o CARGO_TARGET_DIR si la has
# puesto). No toca ~/.cargo, ni dist/, ni documentos, ni otras carpetas.
set -euo pipefail
raiz=$(cd "$(dirname "$0")/../.." && pwd -P)
carpeta=${CARGO_TARGET_DIR:-$raiz/target}
orden=${1:-ver}
hacer=${2:-}

fallo() { echo "espacio.sh: $*" >&2; exit 2; }
case $orden in ver | intermedios | pruebas | todo) ;; *) fallo "no conozco «$orden»: ver, intermedios, pruebas o todo" ;; esac
case $hacer in "" | --hacer) ;; *) fallo "no conozco «$hacer»: sólo --hacer" ;; esac
[ -e "$carpeta" ] || { echo "No hay nada compilado en $carpeta"; exit 0; }
[ -L "$carpeta" ] && fallo "$carpeta es un enlace; no lo sigo"
carpeta=$(cd "$carpeta" && pwd -P)
# Cargo deja estas marcas en las suyas. Sin ellas no es una carpeta de compilación.
grep -qs "^Signature: 8a477f597d28d172789f06886806bc55" "$carpeta/CACHEDIR.TAG" && [ -f "$carpeta/.rustc_info.json" ] ||
  fallo "$carpeta no parece una carpeta de compilación de Cargo"

mib() { du -sm "$@" 2>/dev/null | awk '{s+=$1} END {print s+0}'; }
# Los perfiles: target/debug, target/release y los de otra arquitectura, target/<triple>/release.
mapfile -t perfiles < <(find "$carpeta" -mindepth 2 -maxdepth 3 -name .fingerprint -type d -printf '%h\n' | sort)

if [ "$orden" = ver ]; then
  echo "$carpeta: $(mib "$carpeta") MiB"
  for perfil in "${perfiles[@]}"; do
    echo
    echo "  ${perfil#"$carpeta"/}: $(mib "$perfil") MiB"
    for parte in deps incremental examples build; do
      [ -d "$perfil/$parte" ] && printf '    %-12s %7s MiB  %s archivos\n' "$parte" "$(mib "$perfil/$parte")" "$(find "$perfil/$parte" -type f | wc -l)"
    done
    # Cargo no borra lo que compiló con otras opciones o con otra versión del compilador.
    repetidos=$(find "$perfil/deps" -maxdepth 1 -type f -perm -u+x ! -name '*.so' -printf '%f\n' 2>/dev/null |
      sed 's/-[0-9a-f]\{16\}$//' | sort | uniq -c | awk '$1 > 1 {n += $1 - 1} END {print n + 0}')
    echo "    ejecutables con más de una copia: $repetidos"
  done
  echo
  df -h --output=avail "$carpeta" | tail -1 | awk '{print "Libre en el disco: " $1}'
  exit 0
fi

lista=()
case $orden in
  todo) lista=("$carpeta") ;;
  pruebas)
    for perfil in "${perfiles[@]}"; do
      case ${perfil##*/} in debug | depurar) lista+=("$perfil") ;; esac
    done ;;
  intermedios)
    for perfil in "${perfiles[@]}"; do
      for parte in deps incremental examples build .fingerprint; do
        [ -d "$perfil/$parte" ] && [ ! -L "$perfil/$parte" ] && lista+=("$perfil/$parte")
      done
    done ;;
esac
[ ${#lista[@]} -gt 0 ] || { echo "No hay nada que borrar"; exit 0; }
printf '%s\n' "${lista[@]}"
echo "En total: $(mib "${lista[@]}") MiB"
if [ -z "$hacer" ]; then
  echo "No he borrado nada. Para hacerlo: $0 $orden --hacer"
  exit 0
fi
# Con una compilación en marcha, Cargo tiene cogido el cerrojo de su perfil.
for perfil in "${perfiles[@]}"; do
  cerrojo=$perfil/.cargo-lock
  if [ -f "$cerrojo" ] && ! flock -n "$cerrojo" true; then
    fallo "hay una compilación en marcha en $perfil"
  fi
done
rm -rf -- "${lista[@]}"
echo "Borrado. Queda: $([ -e "$carpeta" ] && mib "$carpeta" || echo 0) MiB"
for perfil in "${perfiles[@]}"; do
  [ -d "$perfil" ] && find "$perfil" -maxdepth 1 -type f -perm -u+x -printf '  sigue: %p\n'
done
exit 0
