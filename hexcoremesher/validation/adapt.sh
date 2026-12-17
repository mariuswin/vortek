#!/bin/sh
# One round of refinement from a solution: export the fields of a finished
# run, mesh again with the hex core refined where the velocity gradient is
# large, and run the same case on the new mesh.
#
#     adapt.sh <case template dir> <finished run dir> <new run dir> <mesh arguments...>
#
# The mesh arguments are the ones the first mesh was made with, e.g.
#     validation/adapt.sh validation/sphere-re100 tests/output/sphere-re100 \
#         tests/output/sphere-re100-refined  sphere --outside 20
# REFINE_FACTOR (default 2) sets how many times more cells to aim for, and
# YPLUS, if set, also sizes the layers for that y+ from the run's wall shear.
# Needs cargo and TetGen for the mesh and OpenFOAM for the rest.
set -e
[ $# -ge 4 ] || { sed -n '2,15p' "$0" >&2; exit 1; }
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/.." && pwd)"
abs() { case "$1" in /*) echo "$1" ;; *) echo "$(pwd)/$1" ;; esac; }
template="$(abs "$1")"
old="$(abs "$2")"
new="$(abs "$3")"
shift 3
name="$(basename "$new")-mesh"

"$here/export-fields.sh" "$old"
extra=""
[ -n "$YPLUS" ] && extra="--yplus-from $old --yplus $YPLUS"
(cd "$root" && cargo run --release --example mesh -- "$@" --refine-from "$old" --refine-factor "${REFINE_FACTOR:-2}" $extra --out "$name")
"$here/run-case.sh" "$template" "$root/tests/output/$name/mesh" "$new"
