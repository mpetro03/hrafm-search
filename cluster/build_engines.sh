#!/bin/bash -l
# Builds engines/PP.so (C++ core of ppafm 0.4.1) and engines/colever.so (CO lever, from code/colever.c).
# Run from the repo root, inside the "hrafm" environment:  bash cluster/build_engines.sh
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p engines/src
# compilers: the conda env's own (environment.yml) if present, else the system gcc (7.3 on Tufts works)
if [ -n "${CONDA_PREFIX:-}" ] && [ -x "$CONDA_PREFIX/bin/x86_64-conda-linux-gnu-g++" ]; then
  CXX="$CONDA_PREFIX/bin/x86_64-conda-linux-gnu-g++"; CC="$CONDA_PREFIX/bin/x86_64-conda-linux-gnu-gcc"
else
  module load gcc >/dev/null 2>&1 || true; CXX=g++; CC=gcc
fi

if [ ! -f engines/src/ppafm-0.4.1/ppafm/cpp/ProbeParticle.cpp ]; then
  ( cd engines/src && pip download --no-deps --no-binary :all: ppafm==0.4.1 -q && tar xzf ppafm-0.4.1.tar.gz )
fi
ARCH=${ARCH:-"-O3"}        # set ARCH="-O3 -march=native" only if every node you run on has the same CPU type
"$CXX" -fPIC -std=c++11 $ARCH -fopenmp -shared engines/src/ppafm-0.4.1/ppafm/cpp/ProbeParticle.cpp -o engines/PP.so
"$CC" $ARCH -ffast-math -fopenmp -shared -fPIC code/colever.c -o engines/colever.so -lm

for s in getLennardJonesFF relaxTipStrokes_omp setTip setRelax; do
  nm -D engines/PP.so | grep -q " T $s" || { echo "PP.so lacks $s"; exit 1; }
done
nm -D engines/colever.so | grep -q " T relax_co" || { echo "colever.so lacks relax_co"; exit 1; }
echo "engines built: $(ls engines/*.so | tr '\n' ' ')"
