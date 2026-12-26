#!/usr/bin/env bash
set -euo pipefail

export EXTRA_CXXFLAGS="-I${PREFIX}/include"
export EXTRA_LDFLAGS="-L${PREFIX}/lib"

make -j"${CPU_COUNT}" CXX="${CXX}" PREFIX="${PREFIX}"
make install PREFIX="${PREFIX}"
