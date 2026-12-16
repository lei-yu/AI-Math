#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmpdir="$(mktemp -d)"
trap 'rm -rf "$tmpdir"' EXIT
cp *.py "$tmpdir/"
sed -i 's/^from mpmath import iv$/from integer_bounds import iv/' "$tmpdir"/*.py
g++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all transfer.cpp -o "$tmpdir/transfer"
cd "$tmpdir"
./transfer | python3 transfer.py
for test in arbroot_check arbenergy_check fnew_check fnew_gap anchor_check energy_check ninth_check constants_check
do
    echo "Checking $test.py with integer enclosures"
    python3 "$test.py"
done
echo "Integer recheck passed."
