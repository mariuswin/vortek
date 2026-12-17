#!/bin/sh
# Shared by the Allrun scripts: run a simpleFoam case on a mesh from the
# mesher, in parallel.
#
#     run-case.sh <case template dir> <mesh dir> <run dir>
#
# NP sets the number of processes (default: half the logical cores, i.e.
# the physical ones on most machines). Uses simpleFoam from the path, or
# OpenFOAM's `openfoam` launcher if that is what is installed.
set -e
[ $# -eq 3 ] || { echo "usage: run-case.sh <case template dir> <mesh dir> <run dir>" >&2; exit 1; }
# Absolute paths: the script changes directory on the way.
abs() { case "$1" in /*) echo "$1" ;; *) echo "$(pwd)/$1" ;; esac; }
template="$(abs "$1")"
mesh="$(abs "$2")"
run="$(abs "$3")"
np="${NP:-$(( $(getconf _NPROCESSORS_ONLN) / 2 ))}"
[ "$np" -ge 1 ] || np=1

if command -v simpleFoam >/dev/null 2>&1; then
    foam=""
elif command -v openfoam >/dev/null 2>&1; then
    foam="openfoam"
else
    echo "no OpenFOAM found: neither simpleFoam nor openfoam is in the path" >&2
    exit 1
fi
if [ ! -d "$mesh/constant/polyMesh" ]; then
    echo "no mesh in $mesh yet; see the README next to the Allrun script" >&2
    exit 1
fi

rm -rf "$run" && mkdir -p "$run"
cp -r "$template/0" "$template/constant" "$template/system" "$run/"
cp -r "$mesh/constant/polyMesh" "$run/constant/polyMesh"
touch "$run/case.foam"
cd "$run"

# The mesher makes walls without layers plain patches; wall functions on
# a floor want a wall.
if grep -q "^    floor$" constant/polyMesh/boundary; then
    $foam foamDictionary constant/polyMesh/boundary -entry entry0/floor/type -set wall > /dev/null 2>&1
fi

log="$run/log.simpleFoam"
if [ "$np" -gt 1 ]; then
    cat > system/decomposeParDict <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains $np;
method          scotch;
EOF
    echo "decomposing for $np processes"
    $foam decomposePar -force > log.decomposePar 2>&1
    echo "running simpleFoam on $np processes in $run (log: $log)"
    # Running as root inside a container needs Open MPI's consent.
    export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
    if ! $foam mpirun -np "$np" simpleFoam -parallel > "$log" 2>&1; then
        echo "simpleFoam failed, see $log:" >&2
        tail -20 "$log" >&2
        exit 1
    fi
    if $foam reconstructPar -latestTime > log.reconstructPar 2>&1 && [ -n "$(ls -d [1-9]* 2>/dev/null)" ]; then
        rm -rf processor*
    else
        echo "reconstructPar wrote nothing (see log.reconstructPar); the results stay in processor*" >&2
    fi
else
    echo "running simpleFoam in $run (log: $log)"
    if ! $foam simpleFoam > "$log" 2>&1; then
        echo "simpleFoam failed, see $log:" >&2
        tail -20 "$log" >&2
        exit 1
    fi
fi
# Steady solvers on a bluff body's wake keep oscillating a little: the mean
# over the last third of the iterations is the number to compare.
awk '!/^#/ {n++; t[n] = $1; cd[n] = $2} END {
    from = int(2 * n / 3) + 1; s = 0; lo = 1e300; hi = -1e300
    for (i = from; i <= n; i++) { s += cd[i]; if (cd[i] < lo) lo = cd[i]; if (cd[i] > hi) hi = cd[i] }
    printf "drag coefficient: %.4f (mean of iterations %d to %d; %.4f to %.4f; last %.4f)\n", s / (n - from + 1), t[from], t[n], lo, hi, cd[n]
}' postProcessing/forceCoeffs/0/coefficient.dat
echo "open $run/case.foam in ParaView"
