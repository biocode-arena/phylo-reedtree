#!/bin/bash
# Compiles the maximum-likelihood tree builder into ./treebuild_bin (run.sh calls it).
set -e
cd "$(dirname "$0")"
CXX_BIN="${CXX:-g++}"
if ! "$CXX_BIN" -std=c++17 -O3 -fopenmp -static-libstdc++ -static-libgcc -o treebuild_bin src/treebuild.cpp 2>/dev/null; then
  "$CXX_BIN" -std=c++17 -O3 -fopenmp -o treebuild_bin src/treebuild.cpp
fi
