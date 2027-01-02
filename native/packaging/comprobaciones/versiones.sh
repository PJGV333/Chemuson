#!/bin/bash
# Coherencia del versionado: que nadie anuncie una versión distinta de la que
# lleva dentro.
#
# La versión del producto vive en un solo sitio, `native/Cargo.toml`. Esto
# comprueba que todo lo demás la saca de ahí: los crates del taller, los dos
# ejecutables, el catálogo de la CLI, el candado, el nombre de la entrega de
# Linux, el enlace estable que busca Flatpak y el instalador de Windows.
#
# Lo que **no** se toca aquí: la versión del formato `.cmsn`, la del contrato
# de la CLI, la del CML y la de la API de Python. Son contratos aparte y
# cambian por motivos técnicos propios, no porque cambie el producto.
#
# Uso: packaging/comprobaciones/versiones.sh [carpeta de entrega]
# Devuelve 0 si todo cuadra; 1 a la primera que no.
set -uo pipefail
raiz=$(cd "$(dirname "$0")/../.." && pwd)
cd "$raiz"
entrega=${1:-$raiz/dist}
# La carpeta de compilación puede estar en otro sitio; y si no hay, vale lo que lleva la entrega.
compilado=${CARGO_TARGET_DIR:-target}

bien=0
mal=0
ok() {
  printf '  bien: %s\n' "$1"
  bien=$((bien + 1))
}
falla() {
  printf '  MAL : %s\n' "$1"
  mal=$((mal + 1))
}

version=$(sed -n 's/^version *= *"\(.*\)"/\1/p' Cargo.toml | head -1)
if [ -z "$version" ]; then
  echo "No se pudo leer la versión de Cargo.toml: no hay nada que comprobar."
  exit 1
fi
echo "Versión del producto: $version"

echo
echo "== Crates del taller"
# `cargo metadata` da la versión ya resuelta de cada crate del taller.
sueltas=$(cargo metadata --no-deps --format-version 1 2>/dev/null |
  tr ',' '\n' | sed -n 's/.*"version":"\([^"]*\)".*/\1/p' | sort -u | grep -v "^$version$")
if [ -z "$sueltas" ]; then
  ok "los trece crates llevan $version"
else
  falla "hay crates con otra versión: $(echo "$sueltas" | tr '\n' ' ')"
fi

echo
echo "== Candado"
if grep -q "^version = \"$version\"$" Cargo.lock; then
  ok "Cargo.lock está al día"
else
  falla "Cargo.lock no tiene $version: hace falta «cargo update -w»"
fi

echo
echo "== Ejecutables"
for binario in chemuson-cli chemuson-desktop; do
  ruta=""
  for sitio in "$compilado/release/$binario" "$compilado/debug/$binario" "$entrega/chemuson-linux-x86_64/bin/$binario"; do
    [ -x "$sitio" ] && ruta=$sitio && break
  done
  if [ -z "$ruta" ]; then
    falla "$binario no está compilado: compílalo antes de comprobar la entrega"
    continue
  fi
  dicho=$("$ruta" --version 2>/dev/null | tr ' ' '\n' | grep -m1 "^$version$")
  if [ "$dicho" = "$version" ]; then
    ok "$binario dice $version"
  else
    falla "$binario dice «$("$ruta" --version 2>/dev/null)» y no $version"
  fi
done

echo
echo "== Catálogo de la CLI"
cli=""
for sitio in "$compilado/release/chemuson-cli" "$compilado/debug/chemuson-cli" "$entrega/chemuson-linux-x86_64/bin/chemuson-cli"; do
  [ -x "$sitio" ] && cli=$sitio && break
done
if [ -n "$cli" ]; then
  dicho=$("$cli" capabilities 2>/dev/null | sed -n 's/.*"version":"\([^"]*\)".*/\1/p' | head -1)
  if [ "$dicho" = "$version" ]; then
    ok "capabilities anuncia $version"
  else
    falla "capabilities anuncia «$dicho»"
  fi
fi

echo
echo "== Empaquetado"
# El instalador de Windows no puede llevar la versión escrita: tiene que
# recibirla, y negarse si no llega.
if grep -q '#error' packaging/windows/chemuson.iss &&
  ! grep -q '^#define Version' packaging/windows/chemuson.iss; then
  ok "el instalador de Windows recibe la versión, no la inventa"
else
  falla "packaging/windows/chemuson.iss tiene la versión escrita dentro"
fi
if grep -q '/DVersion=' packaging/windows/build.ps1; then
  ok "build.ps1 se la pasa"
else
  falla "build.ps1 no pasa /DVersion= al instalador"
fi
if grep -q 'dist/chemuson-linux-x86_64$' packaging/flatpak/*.yml; then
  ok "el manifiesto de Flatpak busca la entrega por su nombre estable"
else
  falla "el manifiesto de Flatpak nombra una versión concreta"
fi

echo
echo "== Entrega armada"
if [ -d "$entrega" ]; then
  carpeta="$entrega/chemuson-$version-linux-x86_64"
  if [ -d "$carpeta" ]; then
    ok "está la carpeta chemuson-$version-linux-x86_64"
    suyo=$("$carpeta/bin/chemuson-cli" --version 2>/dev/null | tr ' ' '\n' | grep -m1 "^$version$")
    if [ "$suyo" = "$version" ]; then
      ok "y el ejecutable que lleva dentro dice lo mismo"
    else
      falla "el ejecutable de la entrega dice otra cosa: $("$carpeta/bin/chemuson-cli" --version 2>/dev/null)"
    fi
    destino=$(readlink "$entrega/chemuson-linux-x86_64" 2>/dev/null || true)
    if [ "$destino" = "chemuson-$version-linux-x86_64" ]; then
      ok "el enlace estable apunta a esa carpeta"
    else
      falla "el enlace estable apunta a «$destino»"
    fi
  else
    echo "  (sin entrega armada en $entrega: nada que comprobar aquí)"
  fi
else
  echo "  (sin carpeta $entrega: nada que comprobar aquí)"
fi

echo
if [ "$mal" -eq 0 ]; then
  echo "$bien comprobaciones, todas bien: la versión es la misma en todas partes."
  exit 0
fi
echo "$bien bien, $mal mal: hay algo que anuncia una versión que no es la suya."
exit 1
