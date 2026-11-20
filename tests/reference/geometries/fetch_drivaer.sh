#!/bin/sh
# Download the DrivAer notchback (AutoCFD workshop case 2a, 275 MB gzipped)
# into this directory as drivaer_notchback.stl.gz. It is not kept in the
# repository: it is large, and its terms are AutoCFD's (see the data policy
# on https://autocfd.org) and TU Munich's, who made the DrivAer.
set -e
cd "$(dirname "$0")"
url=https://autocfd5.s3.eu-west-1.amazonaws.com/test-cases/case2/DrivAer_Notchback_baseline_geometry.stl.gz
if [ -f drivaer_notchback.stl.gz ]; then
    echo "drivaer_notchback.stl.gz is already here"
    exit 0
fi
curl -L --fail -o drivaer_notchback.stl.gz.part "$url"
mv drivaer_notchback.stl.gz.part drivaer_notchback.stl.gz
echo "downloaded $(pwd)/drivaer_notchback.stl.gz"
