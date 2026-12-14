#!/usr/bin/env bash
# Compiles libsais, the DAW program (main.cpp) and the distance program (daw_distance_matrix.cpp) into bin/.
# Usage: scripts/build.sh [--64]
#   --64   64 bit indexes for the DAW program (bin/daw64 instead of bin/daw): needed only for N >= 2^31.
# Requires bash, gcc and g++ (C++17). Works on Linux, macOS and Windows (Cygwin, MSYS2, Git Bash, WSL).

set -e
cd "$(dirname "$0")/.."                  # the root of the repository, where the sources are.
mkdir -p bin

EXT=""
case "$(uname -s)" in
    CYGWIN*|MINGW*|MSYS*) EXT=".exe" ;;
esac

gcc -O3 -c libsais/libsais.c -o bin/libsais.o
if [ "$1" = "--64" ]; then
    gcc -O3 -c libsais/libsais64.c -o bin/libsais64.o
    g++ -O3 -std=c++17 -DDAW64 main.cpp bin/libsais64.o bin/libsais.o -o "bin/daw64${EXT}"
    echo "Built bin/daw64${EXT}"
else
    g++ -O3 -std=c++17 main.cpp bin/libsais.o -o "bin/daw${EXT}"
    echo "Built bin/daw${EXT}"
fi
g++ -O3 -std=c++17 daw_distance_matrix.cpp -o "bin/daw_distance_matrix${EXT}"
echo "Built bin/daw_distance_matrix${EXT}"