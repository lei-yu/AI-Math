#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
compiler=g++
tmpdir="$(mktemp -d)"
trap 'rm -rf "$tmpdir"' EXIT
for test in arbshapeSmall arbshape90 arbshape93 arbshapeB arbenergy_pairs arbenergy_gap arb_loc transfer fnew_pairs fnew_gap shnewB_check locplus_check shnew93_check one_check mid_check shape90_check
do
    echo "Checking $test.cpp"
    "$compiler" -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all "$test.cpp" -o "$tmpdir/$test"
    if [[ "$test" = transfer ]]; then
        "$tmpdir/$test" | python3 transfer.py
    else
        "$tmpdir/$test"
    fi
done
for test in arbscalar_check arbpde_check arbroot_check arbenergy_check rgeom_check fnew_check fnew_gap anchor_check energy_check ninth_check constants_check
do
    echo "Checking $test.py"
    python3 "$test.py"
done
echo "All checks passed."
