#!/usr/bin/env bash
# Runs the DAW programs on the test data of data/ and collects their results in test_results/.
# It builds the binaries with scripts/build.sh and then runs:
#   1. --files      on data/X1.txt data/Y1.txt and on data/X2.txt data/Y2.txt  (the DAWs of two collections of words);
#   2. --distances  on data/X2.txt data/Y2.txt and on data/X1.txt data/Y1.txt with --k 2  (delta, delta tilde);
#   3. --fasta      on data/mammalian, then daw_distance_matrix for k = 1, 5, 10  (statistics and distance matrices).
# This script does NOT check that the results are correct: it only runs the programs and saves what they produce, so that the results
# can be read and used afterwards. The only failure it reports is a program that ends with an error (the script then stops).
# Usage: scripts/run_test.sh
# Output: the folder test_results/ in the root of the repository. It is deleted and created again at every run.
# Requires bash, gcc and g++ (C++17). Works on Linux, macOS and Windows (Cygwin, MSYS2, Git Bash, WSL).

set -u                                   # an unset variable is a mistake in this script.
set -o pipefail                          # in "program | tee file" an error of the program is not hidden by tee.
cd "$(dirname "$0")/.."                  # the root of the repository, where data/ and bin/ are.
REPOSITORY_ROOT="$(pwd)"

EXECUTABLE_EXTENSION=""
case "$(uname -s)" in
    CYGWIN*|MINGW*|MSYS*) EXECUTABLE_EXTENSION=".exe" ;;
esac
DAW_PROGRAM="$REPOSITORY_ROOT/bin/daw${EXECUTABLE_EXTENSION}"
DISTANCE_MATRIX_PROGRAM="$REPOSITORY_ROOT/bin/daw_distance_matrix${EXECUTABLE_EXTENSION}"

RESULTS_DIRECTORY="$REPOSITORY_ROOT/test_results"
FILES_X1_Y1_DIRECTORY="$RESULTS_DIRECTORY/files_x1_y1"
FILES_X2_Y2_DIRECTORY="$RESULTS_DIRECTORY/files_x2_y2"
MAMMALIAN_STATISTICS_DIRECTORY="$RESULTS_DIRECTORY/mammalian_statistics"
MAMMALIAN_MATRICES_DIRECTORY="$RESULTS_DIRECTORY/mammalian_matrices"

# =====================================================================
#  Helpers
# =====================================================================

# Prints the title of a step, runs the command (the other arguments) and prints how many seconds it took. If the command ends with an
# error the script stops, with a message that tells which step failed (the message of the program is printed just before).
run_step(){
    local title="$1"
    shift
    echo "== $title"
    local start_seconds=$SECONDS
    if ! "$@"; then
        echo "Failed: $title" >&2
        exit 1
    fi
    echo "   done in $((SECONDS - start_seconds)) s"
}

# --distances prints delta and delta tilde: they are shown and also saved in a file (first argument, then the arguments of --distances).
run_distances(){
    local output_file="$1"
    shift
    "$DAW_PROGRAM" --distances "$@" | tee "$output_file"
}

# daw_distance_matrix writes deltaK/ and tildeK/ in the CURRENT directory: it is run inside the folder of the matrices.
run_distance_matrices(){
    mkdir -p "$MAMMALIAN_MATRICES_DIRECTORY"
    ( cd "$MAMMALIAN_MATRICES_DIRECTORY" && "$DISTANCE_MATRIX_PROGRAM" "$MAMMALIAN_STATISTICS_DIRECTORY" 1 5 10 )
}

# =====================================================================
#  Build and run
# =====================================================================

echo "== Build (scripts/build.sh)"
if ! bash scripts/build.sh; then
    echo "Failed: scripts/build.sh" >&2
    exit 1
fi

rm -rf "${RESULTS_DIRECTORY:?}"                                 # the results of the previous run (--fasta would refuse to overwrite them).
mkdir -p "$RESULTS_DIRECTORY"

run_step "--files on data/X1.txt data/Y1.txt" "$DAW_PROGRAM" --files data/X1.txt data/Y1.txt --out "$FILES_X1_Y1_DIRECTORY"
run_step "--files on data/X2.txt data/Y2.txt" "$DAW_PROGRAM" --files data/X2.txt data/Y2.txt --out "$FILES_X2_Y2_DIRECTORY"

run_step "--distances on data/X2.txt data/Y2.txt" run_distances "$RESULTS_DIRECTORY/distances_x2_y2.txt" data/X2.txt data/Y2.txt
run_step "--distances on data/X1.txt data/Y1.txt with --k 2" run_distances "$RESULTS_DIRECTORY/distances_x1_y1_k2.txt" data/X1.txt data/Y1.txt --k 2

run_step "--fasta on data/mammalian" "$DAW_PROGRAM" --fasta data/mammalian --out "$MAMMALIAN_STATISTICS_DIRECTORY"
run_step "daw_distance_matrix on the statistics of data/mammalian (k = 1, 5, 10)" run_distance_matrices

echo
echo "Results in $RESULTS_DIRECTORY:"
( cd "$RESULTS_DIRECTORY" && find . -type f | sort | sed 's/^\.\//  /' )
