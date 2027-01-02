#!/bin/bash
# Arma la entrega para Linux y no deja nada más: compila en una carpeta propia y temporal, reúne los
# ejecutables con lo que el escritorio necesita, comprueba que funcionan y borra la carpeta.
#
#   build.sh [destino]               la entrega queda en destino (por defecto, native/dist)
#   build.sh --conservar [destino]   compila en native/target (o CARGO_TARGET_DIR) y no borra nada
#
# La temporal se crea en CHEMUSON_TEMPORAL o, si no, en la caché del usuario: hacen falta unos 2 GiB y
# /tmp suele ser memoria. También se borra si algo falla o si se interrumpe. La entrega anterior sólo se
# sustituye cuando la nueva ha pasado las comprobaciones.
set -euo pipefail
raiz=$(cd "$(dirname "$0")/../.." && pwd -P)
conservar=
destino=
for dicho in "$@"; do
  case $dicho in
    --conservar) conservar=si ;;
    -h | --help) sed -n '2,11s/^# \{0,1\}//p' "$0"; exit 0 ;;
    -*) echo "build.sh: no conozco «$dicho»" >&2; exit 2 ;;
    *) [ -z "$destino" ] || { echo "build.sh: sólo cabe un destino" >&2; exit 2; }; destino=$dicho ;;
  esac
done
mkdir -p "${destino:=$raiz/dist}"
destino=$(cd "$destino" && pwd -P)
version=$(sed -n 's/^version *= *"\(.*\)"/\1/p' "$raiz/Cargo.toml" | head -1)
nombre=chemuson-$version-linux-x86_64
marca=.entrega-de-chemuson
sala=
preparada=
compilador=

recoger() {
  local salida=$?
  trap - EXIT INT TERM HUP
  if [ -n "$compilador" ]; then
    # Cargo y los que ha lanzado van en su propio grupo: ninguno debe seguir escribiendo.
    kill -TERM -- "-$compilador" 2>/dev/null || true
    for _ in $(seq 50); do kill -0 -- "-$compilador" 2>/dev/null || break; sleep 0.1; done
    kill -KILL -- "-$compilador" 2>/dev/null || true
  fi
  [ -z "$preparada" ] || rm -rf -- "$preparada"
  [ -z "$sala" ] || rm -rf -- "$sala"
  exit "$salida"
}
trap recoger EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
trap 'exit 129' HUP

if [ -n "$conservar" ]; then
  compilacion=${CARGO_TARGET_DIR:-$raiz/target}
else
  base=${CHEMUSON_TEMPORAL:-${XDG_CACHE_HOME:-$HOME/.cache}}
  mkdir -p "$base"
  base=$(cd "$base" && pwd -P)
  # Lo que dejara una vez en que se fue la luz. Sólo lo que lleva nuestra marca y nadie tiene cogido.
  for vieja in "$base"/chemuson-entrega.*; do
    [ -d "$vieja" ] && [ ! -L "$vieja" ] && [ -f "$vieja/$marca" ] || continue
    if flock -n "$vieja/$marca" true; then
      echo "borro una compilación de entrega abandonada: $vieja"
      rm -rf -- "$vieja"
    fi
  done
  sala=$(mktemp -d "$base/chemuson-entrega.XXXXXXXX")
  exec 8> "$sala/$marca"
  flock 8
  compilacion=$sala/target
fi

cd "$raiz"
echo "compilo en $compilacion"
# Con `set -m` cada trabajo estrena grupo; así, al interrumpir, se paran Cargo y sus compiladores.
set -m
CARGO_TARGET_DIR=$compilacion CARGO_INCREMENTAL=0 \
  cargo build --release --locked -p chemuson-desktop -p chemuson-cli 8>&- &
compilador=$!
set +m
wait "$compilador"
compilador=

# Al lado del destino, para que ponerla en su sitio sea un cambio de nombre.
preparada=$(mktemp -d "$destino/.preparando.XXXXXXXX")
chmod 755 "$preparada"
carpeta=$preparada/$nombre
install -D -m755 "$compilacion/release/chemuson-desktop" "$carpeta/bin/chemuson-desktop"
install -D -m755 "$compilacion/release/chemuson-cli" "$carpeta/bin/chemuson-cli"
[ -z "$sala" ] || echo "ocupaba la compilación: $(du -sm "$sala" | cut -f1) MiB"
install -D -m644 packaging/linux/chemuson.desktop "$carpeta/share/applications/chemuson.desktop"
install -D -m644 crates/chemuson-desktop/assets/chemuson-icon-256.png \
  "$carpeta/share/icons/hicolor/256x256/apps/chemuson.png"
install -D -m644 crates/chemuson-desktop/assets/chemuson-icon-64.png \
  "$carpeta/share/icons/hicolor/64x64/apps/chemuson.png"
install -D -m644 "$raiz/../LICENSE" "$carpeta/LICENSE"
cat > "$carpeta/LÉEME.txt" <<TEXTO
ChemUSON $version para Linux (x86-64)

Para abrirlo: bin/chemuson-desktop
Para usarlo sin ventana, desde un guion o un agente: bin/chemuson-cli
(empieza por «bin/chemuson-cli capabilities», que cuenta lo que sabe hacer).
Para instalarlo en el menú: copia share/ dentro de ~/.local/ y los ejecutables
donde prefieras.

No necesita Python, ni PyQt6, ni entornos virtuales, ni instalar nada más.
TEXTO

# La temporal se borra antes de comprobar: lo que se entrega tiene que funcionar sin ella.
if [ -n "$sala" ]; then
  exec 8>&-
  rm -rf -- "$sala"
  sala=
fi
packaging/comprobaciones/entrega.sh "$carpeta"

tar -C "$preparada" -czf "$preparada/$nombre.tar.gz" "$nombre"
rm -rf -- "${destino:?}/$nombre"
mv "$carpeta" "$destino/$nombre"
mv "$preparada/$nombre.tar.gz" "$destino/$nombre.tar.gz"
rm -rf -- "$preparada"
preparada=
carpeta=$destino/$nombre
echo "listo: $carpeta ($(du -sm "$carpeta" | cut -f1) MiB) y $nombre.tar.gz ($(du -m "$destino/$nombre.tar.gz" | cut -f1) MiB)"

# Un nombre estable que apunta a la entrega recién armada: es lo que busca
# el manifiesto de Flatpak, para no repetir la versión en otro archivo.
ln -sfn "$nombre" "$destino/chemuson-linux-x86_64"

# AppImage, sólo si la herramienta está a mano: no se descarga nada.
herramienta=${APPIMAGETOOL:-$(command -v appimagetool || true)}
if [ -n "$herramienta" ]; then
  preparada=$(mktemp -d "$destino/.preparando.XXXXXXXX")
  app=$preparada/AppDir
  install -D -m755 "$carpeta/bin/chemuson-desktop" "$app/usr/bin/chemuson-desktop"
  install -D -m644 packaging/linux/chemuson.desktop "$app/chemuson.desktop"
  install -D -m644 "$carpeta/share/icons/hicolor/256x256/apps/chemuson.png" "$app/chemuson.png"
  install -D -m644 "$carpeta/share/icons/hicolor/256x256/apps/chemuson.png" \
    "$app/usr/share/icons/hicolor/256x256/apps/chemuson.png"
  printf '#!/bin/sh\nexec "$(dirname "$0")/usr/bin/chemuson-desktop" "$@"\n' > "$app/AppRun"
  chmod +x "$app/AppRun"
  ARCH=x86_64 "$herramienta" "$app" "$destino/$nombre.AppImage"
  echo "listo: $destino/$nombre.AppImage"
else
  echo "sin appimagetool: no se hace el AppImage (usa APPIMAGETOOL=/ruta para hacerlo)"
fi
