#!/bin/bash
# Arma la carpeta de entrega para Linux: el ejecutable y lo que el escritorio
# necesita para mostrarlo. Sin Python, sin entornos y sin bibliotecas aparte.
set -euo pipefail
raiz=$(cd "$(dirname "$0")/../.." && pwd)
destino=${1:-$raiz/dist}
version=$(sed -n 's/^version *= *"\(.*\)"/\1/p' "$raiz/Cargo.toml" | head -1)
nombre=chemuson-$version-linux-x86_64

cd "$raiz"
cargo build --release -p chemuson-desktop -p chemuson-cli
carpeta=$destino/$nombre
rm -rf "$carpeta"
install -D -m755 target/release/chemuson-desktop "$carpeta/bin/chemuson-desktop"
install -D -m755 target/release/chemuson-cli "$carpeta/bin/chemuson-cli"
install -D -m644 packaging/linux/chemuson.desktop "$carpeta/share/applications/chemuson.desktop"
install -D -m644 crates/chemuson-desktop/assets/chemuson-icon-256.png \
  "$carpeta/share/icons/hicolor/256x256/apps/chemuson.png"
install -D -m644 crates/chemuson-desktop/assets/chemuson-icon-64.png \
  "$carpeta/share/icons/hicolor/64x64/apps/chemuson.png"
cat > "$carpeta/LÉEME.txt" <<TEXTO
ChemUSON $version para Linux (x86-64)

Para abrirlo: bin/chemuson-desktop
Para usarlo sin ventana, desde un guion o un agente: bin/chemuson-cli
(empieza por «bin/chemuson-cli capabilities», que cuenta lo que sabe hacer).
Para instalarlo en el menú: copia share/ dentro de ~/.local/ y los ejecutables
donde prefieras.

No necesita Python, ni PyQt6, ni entornos virtuales, ni instalar nada más.
TEXTO
tar -C "$destino" -czf "$destino/$nombre.tar.gz" "$nombre"
echo "listo: $destino/$nombre.tar.gz"

# Un nombre estable que apunta a la entrega recién armada: es lo que busca
# el manifiesto de Flatpak, para no repetir la versión en otro archivo.
ln -sfn "$nombre" "$destino/chemuson-linux-x86_64"

# AppImage, sólo si la herramienta está a mano: no se descarga nada.
herramienta=${APPIMAGETOOL:-$(command -v appimagetool || true)}
if [ -n "$herramienta" ]; then
  app=$destino/AppDir
  rm -rf "$app"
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
