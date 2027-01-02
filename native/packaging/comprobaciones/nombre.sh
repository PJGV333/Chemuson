#!/usr/bin/env bash
# El nombre público es ChemUSON y los enlaces van al repositorio oficial.
#
# No mira lo que es historia (informes, OpenSpec, notas de versiones publicadas y pruebas de aceptación) ni los
# identificadores que no cambian: io.github.PJGV333.Chemuson, Chemuson.exe, los archivos Chemuson-v…, el campo
# «application» de los .cmsn y la edición en Python de `src/`.
set -euo pipefail
cd "$(dirname "$0")/../../.."
historia=(':!openspec' ':!AGENT_REPORT.md' ':!docs/release' ':!docs/AUDITORIA_NOMBRE_REPOSITORIO.md' ':!src' ':!dist-*'
  ':!docs/cpe' ':!docs/rust-migration' ':!native/packaging/comprobaciones/nombre.sh')
# Dos textos citan la dirección antigua para explicar cómo salir de ella: la guía de Linux y la orden que busca los
# remotos afectados, que se admite sólo entera.
busca="flatpak remotes --columns=name,url,options | grep 'pjgv333.github.io/Chemuson/'"
enlaces=$(git grep -nE '[pP][jJ][gG][vV]333(/|\.github\.io/)Chem(uson|UsOn|Uson)' -- . "${historia[@]}" \
  ':!tests/test_branding.py' | grep -v 'contesta 404' | grep -vF "$busca" || true)
prosa=$(git grep -nE 'ChemUsOn|ChemUson|(^|[ (])Chemuson( |[.,;:)]|$)' -- '*.md' "${historia[@]}" || true)
if [ -n "$enlaces$prosa" ]; then
  printf 'Con la grafía anterior:\n%s\n%s\n' "$enlaces" "$prosa" >&2
  exit 1
fi
echo "nombre: ChemUSON en los textos vivos y enlaces al repositorio oficial"
