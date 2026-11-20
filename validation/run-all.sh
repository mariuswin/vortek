#!/bin/sh
# Mesh and run every validation case, one after the other, each in
# parallel (NP=... to choose the number of processes). A case that fails
# does not stop the others. Needs cargo and TetGen for the meshes and
# OpenFOAM for the runs; a summary goes to tests/output/run-all.log.
cd "$(dirname "$0")/.."
log=tests/output/run-all.log
mkdir -p tests/output
: > "$log"
note() { echo "$(date '+%F %T')  $*" | tee -a "$log"; }

step() {
    name="$1"
    shift
    note "start: $name"
    if "$@" >> "$log" 2>&1; then note "done:  $name"; else note "FAILED: $name"; return 1; fi
}

cargo build --release --examples >> "$log" 2>&1 || { note "FAILED: build"; exit 1; }
# Copies, so that rebuilding the mesher while this runs changes nothing here.
bin=tests/output/run-all-bin
rm -rf "$bin" && mkdir -p "$bin"
cp target/release/examples/mesh target/release/examples/ahmed_in_box target/release/examples/drivaer_in_box "$bin/"
mesh="$bin/mesh"

step "sphere mesh" "$mesh" sphere --domain 20 &&
    step "sphere run" validation/sphere-re100/Allrun

step "ahmed geometry" "$bin/ahmed_in_box"
for angle in 25 35; do
    step "ahmed $angle mesh" "$mesh" "ahmed${angle}_box" 0.002 --inside 3,0,0.7 --layers body,stilts --bare-coarsening 3 &&
        step "ahmed $angle run" validation/ahmed-body/Allrun "$angle"
done

step "drivaer download" tests/reference/geometries/fetch_drivaer.sh &&
    step "drivaer geometry" "$bin/drivaer_in_box" &&
    step "drivaer mesh (at most 8 hours)" timeout 8h "$mesh" drivaer_box 0.004 --inside 15,0,3 --layers car --bare-coarsening 3 &&
    step "drivaer run" validation/drivaer/Allrun

note "all finished; drag coefficients:"
grep -h "drag coefficient" "$log"
