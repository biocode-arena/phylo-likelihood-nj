#!/usr/bin/env bash
set -euo pipefail

here="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"
${CXX:-g++} -O3 -march=native -std=c++17 -fopenmp \
  "$here/treebuild.cpp" -o "$here/treebuild"
