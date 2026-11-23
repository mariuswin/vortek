#!/bin/sh
# The pictures in docs/images, from the meshes of the reference cases.
# Mesh those first (tests/output/<name>):
#
#   cargo run --release --example mesh -- sphere
#   cargo run --release --example mesh -- onera_m6_box 0.005 --inside 1.9,0.5,1.5 --layers wing
#   cargo run --release --example ahmed_in_box
#   cargo run --release --example mesh -- ahmed25_box 0.002 --inside 3,0,0.7 --layers body,stilts --bare-coarsening 3
#
# then run this from the repository root. Needs ParaView (pvbatch) and
# ImageMagick (magick). Pictures are rendered at 2400x1350 and scaled down,
# which keeps thin edges crisp.
set -e
cd "$(dirname "$0")/.."
out=docs/images
mkdir -p "$out"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

shot() {
    name=$1
    case_dir=$2
    shift 2
    pvbatch tools/showcase.py "tests/output/$case_dir/mesh" "$tmp/$name.png" --size 2400x1350 "$@" > "$tmp/$name.log" 2>&1 \
        || { cat "$tmp/$name.log"; exit 1; }
    magick "$tmp/$name.png" -resize 1600x900 -quality 88 "$out/$name.jpg"
    echo "$out/$name.jpg"
}

# The Ahmed body from behind, its near half in front of a cut along the
# centre plane.
shot ahmed_hero ahmed25_box --plane 0,1,0@0.5,0.0005,0.2 --walls body,stilts --front \
    --eye 2.3,-1.35,0.85 --at 0.8,0.0,0.14 --angle 24
# Straight onto the same cut, at the rear: slant, base, the gap to the floor.
shot ahmed_rear ahmed25_box --plane 0,1,0@0.5,0.0005,0.2 --no-walls \
    --eye 0.95,-3,0.17 --at 0.95,0,0.17 --ortho 0.55
# Through the rear stilt: layers round the stilt and its fillet.
shot ahmed_stilt ahmed25_box --plane 0,1,0@0.67,-0.1635,0.05 --no-walls \
    --eye 0.672,-3,0.032 --at 0.672,-0.1635,0.032 --ortho 0.115
# The remeshed wall at the slant edge (kept sharp).
shot ahmed_surface ahmed25_box --surface --walls body,stilts \
    --eye 1.25,-0.42,0.5 --at 0.9,-0.12,0.27 --angle 30 --no-legend
# ONERA M6: a section at 50% span, and its trailing edge.
shot onera_section onera_m6_box --plane 0,0,1@0.6,0,0.6003 --no-walls \
    --eye 0.62,0,3 --at 0.62,0,0.6 --up 0,1,0 --ortho 1.1
shot onera_te onera_m6_box --plane 0,0,1@0.6,0,0.6003 --no-walls \
    --eye 0.96,0,3 --at 0.96,0,0.6 --up 0,1,0 --ortho 0.22
# The wing root on the symmetry plane: a cut across the chord, the layers
# sliding along the plane.
shot onera_root onera_m6_box --plane 1,0,0@0.6003,0,0.1 --no-walls \
    --eye -3,0,0.06 --at 0.6,0,0.06 --up 0,0,1 --ortho 0.26
# The sphere of the tutorial.
shot sphere sphere --plane 0,0,1@0.6,0.3,0.0001 --no-walls --eye 0.6,0.3,5 --at 0.6,0.3,0 --up 0,1,0 --ortho 2.4
