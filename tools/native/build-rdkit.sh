#!/usr/bin/env bash
# Construye las bibliotecas estáticas de RDKit que enlaza la aplicación nativa.
#
# Uso: tools/native/build-rdkit.sh [carpeta] [procesos]
# No instala nada en el sistema: todo queda en la carpeta indicada. Hace falta
# git, cmake, ninja, un compilador de C++20, Boost y Eigen.
set -euo pipefail

folder="${1:-$HOME/.cache/chemuson-native}"
jobs="${2:-$(nproc)}"
release="Release_2026_03_6"
expat="R_2_8_5"

mkdir -p "$folder"
cd "$folder"
[ -d rdkit ] || git clone -q --depth 1 -b "$release" https://github.com/rdkit/rdkit.git
cmake -S rdkit -B rdkit-build -G Ninja -Wno-dev \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$PWD/rdkit-install" \
  -DCMAKE_POSITION_INDEPENDENT_CODE=ON -DBUILD_SHARED_LIBS=OFF -DBoost_USE_STATIC_LIBS=ON \
  -DRDK_INSTALL_STATIC_LIBS=ON -DRDK_INSTALL_INTREE=OFF \
  -DRDK_BUILD_PYTHON_WRAPPERS=OFF -DRDK_BUILD_CPP_TESTS=OFF -DRDK_BUILD_FUZZ_TARGETS=OFF \
  -DRDK_BUILD_INCHI_SUPPORT=ON -DRDK_BUILD_CHEMDRAW_SUPPORT=ON -DRDK_BUILD_XYZ2MOL_SUPPORT=ON \
  -DRDK_BUILD_COORDGEN_SUPPORT=ON -DRDK_BUILD_MAEPARSER_SUPPORT=ON \
  -DRDK_BUILD_SLN_SUPPORT=OFF -DRDK_BUILD_FREETYPE_SUPPORT=OFF -DRDK_BUILD_PUBCHEMSHAPE_SUPPORT=OFF \
  -DRDK_USE_BOOST_SERIALIZATION=OFF -DRDK_USE_BOOST_IOSTREAMS=OFF -DRDK_USE_BOOST_STACKTRACE=OFF \
  -DRDK_OPTIMIZE_POPCNT=OFF
ninja -C rdkit-build -j "$jobs"
cmake --install rdkit-build > /dev/null
# RDKit instala CoordGen.h, pero no las cabeceras de CoordGen que incluye.
cp -r rdkit/External/CoordGen/coordgen rdkit-install/include/
# El lector de ChemDraw usa expat; estático, la aplicación no depende del sistema.
[ -d expat ] || git clone -q --depth 1 -b "$expat" https://github.com/libexpat/libexpat.git expat
cmake -S expat/expat -B expat-build -G Ninja -Wno-dev \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$PWD/expat-install" -DCMAKE_INSTALL_LIBDIR=lib \
  -DCMAKE_POSITION_INDEPENDENT_CODE=ON -DEXPAT_SHARED_LIBS=OFF \
  -DEXPAT_BUILD_TOOLS=OFF -DEXPAT_BUILD_EXAMPLES=OFF -DEXPAT_BUILD_TESTS=OFF -DEXPAT_BUILD_DOCS=OFF
ninja -C expat-build -j "$jobs"
cmake --install expat-build > /dev/null
cp expat-install/lib/libexpat.a rdkit-install/lib/
echo "RDKit listo en $folder/rdkit-install"
