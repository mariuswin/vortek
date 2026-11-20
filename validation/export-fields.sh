#!/bin/sh
# Write what solution-based refinement needs, for the last time step of a
# finished run, as plain text next to the other fields: cell centres (C),
# cell volumes (V) and the velocity gradient (grad(U)).
#
#     export-fields.sh <run dir>
#
# Then remesh with
#     cargo run --release --example mesh -- <same arguments as before> --refine-from <run dir>
set -e
run="$1"
[ -d "$run/constant/polyMesh" ] || { echo "usage: export-fields.sh <run dir>" >&2; exit 1; }
if command -v postProcess >/dev/null 2>&1; then foam=""; else foam="openfoam"; fi
cd "$run"
# The fields come out in the format the case writes; text is what we read.
$foam foamDictionary system/controlDict -entry writeFormat -set ascii > /dev/null 2>&1
$foam postProcess -latestTime -func writeCellCentres > log.export 2>&1
$foam postProcess -latestTime -func writeCellVolumes >> log.export 2>&1
$foam postProcess -latestTime -func 'grad(U)' >> log.export 2>&1
latest=$(ls -d [0-9]* | sort -g | tail -1)
for f in C V "grad(U)"; do
    [ -f "$latest/$f" ] || { echo "postProcess did not write $latest/$f, see $run/log.export" >&2; exit 1; }
done
echo "wrote C, V and grad(U) in $run/$latest"
