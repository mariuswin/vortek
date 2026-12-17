#!/bin/sh
# Mesh every STL in tests/output/stress/ (from `cargo run --release
# --example stress`) with default settings as external flow (in a cube four
# times the body, `--outside 4`), run checkMesh
# on each result, and write one line per case to
# tests/output/stress/summary.tsv.
#
#   tools/stress.sh [jobs] [minutes]
#
# jobs: cases meshed at the same time (default 4); minutes: time limit per
# case (default 20). Needs TetGen on the PATH, and OpenFOAM's checkMesh (or
# an `openfoam` wrapper that runs it). The mesher is copied first, so
# rebuilding while this runs changes nothing here.
#
# STRESS_ARGS adds options to every mesher call, and STRESS_TAG keeps
# such a run apart (results in tests/output/stress/<tag>/, table
# summary-<tag>.tsv), e.g. to compare settings:
#
#   STRESS_ARGS="--layer-offset node" STRESS_TAG=node tools/stress.sh 6
#
# MESH_BIN uses that mesher binary instead of building one.
#
# Status per case: ok (checkMesh standard checks pass), checkfail (the mesh
# was written but checkMesh fails), error (the mesher stopped with an
# error), panic, timeout.
self="$(cd "$(dirname "$0")" && pwd)/$(basename "$0")"
cd "$(dirname "$0")/.." || exit 1
dir=tests/output/stress
if command -v checkMesh >/dev/null 2>&1; then check="checkMesh"; else check="openfoam checkMesh"; fi

# One case (the script calls itself for each, in parallel).
if [ "$1" = "--one" ]; then
    name=$(basename "$2" .stl)
    minutes=$3
    out="stress/${STRESS_TAG:+$STRESS_TAG/}$name"
    log="tests/output/$out.log"
    mkdir -p "$(dirname "$log")"
    start=$(date +%s)
    timeout "${minutes}m" "$bin" "$2" --outside 4 -o "tests/output/$out" $STRESS_ARGS > "$log" 2>&1
    code=$?
    secs=$(( $(date +%s) - start ))
    quality=$(grep -E '^non-orthogonality max' "$log" | sed -E 's/non-orthogonality max ([0-9.]+) mean ([0-9.]+) deg, skewness max ([0-9.]+), failed face pyramids ([0-9]+).*/\1\t\2\t\3\t\4/')
    cells=$(grep -E '^ *polyhedra' "$log" | sed -E 's/.* ([0-9]+) cells.*/\1/')
    if [ $code -eq 124 ]; then status=timeout
    elif grep -q "panicked" "$log"; then status=panic
    elif [ $code -ne 0 ]; then status=error
    elif (cd "tests/output/$out/mesh" && $check 2>&1) | grep -q "Mesh OK"; then status=ok
    else status=checkfail
    fi
    why=""
    [ "$status" = ok ] || why=$(grep -E "panicked|Error|error" "$log" | head -1 | cut -c1-160)
    [ -n "$quality" ] || quality=$(printf -- '-\t-\t-\t-')
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$status" "$secs" "${cells:--}" "$quality" "$why"
    exit 0
fi

jobs=${1:-4}
minutes=${2:-20}
# Threads of the quality pass per case, so the cases share the cores.
HCM_THREADS=$(( $(nproc) / jobs ))
[ "$HCM_THREADS" -ge 1 ] || HCM_THREADS=1
export HCM_THREADS
bin="$dir/mesh-bin${STRESS_TAG:+-$STRESS_TAG}"
if [ -n "$MESH_BIN" ]; then
    cp "$MESH_BIN" "$bin" || exit 1
else
    cargo build --release --example mesh >/dev/null 2>&1 || { echo "build failed"; exit 1; }
    cp target/release/examples/mesh "$bin" || exit 1
fi
export bin
{
    printf 'case\tstatus\tseconds\tcells\tmax_non_ortho\tmean_non_ortho\tmax_skewness\tfailed_pyramids\tnote\n'
    ls "$dir"/*.stl | xargs -P "$jobs" -I{} "$self" --one {} "$minutes" | sort
} > "$dir/summary${STRESS_TAG:+-$STRESS_TAG}.tsv"
tail -n +2 "$dir/summary${STRESS_TAG:+-$STRESS_TAG}.tsv" | cut -f2 | sort | uniq -c
