#!/bin/sh
# Compile the Lean files of this directory in dependency order.  Run from a checkout of Mathlib in which the
# modules named in ../README.md are built:   sh /path/to/formalization/lean/check.sh [file ...]
# Object files go to $GT_LEAN_BUILD (default: a `build` directory beside this script).
set -eu
here=$(cd "$(dirname "$0")" && pwd)
out=${GT_LEAN_BUILD:-$here/build}
mkdir -p "$out"
if [ "$#" -eq 0 ]; then
  set -- PolynomialInequalities PowerSums AttainmentConstants AttainmentTwoCap779 TilingSignatures FourPoints DiagonalPolynomial \
    ConcaveCount Diagonal SmtBridge
fi
path=$(lake env printenv LEAN_PATH):$out
for f in "$@"; do
  f=${f%.lean}
  [ -f "$here/$f.lean" ] || { echo "skip $f: no such file"; continue; }
  echo "== $f"
  start=$(date +%s)
  LEAN_PATH=$path lake env lean --root="$here" -o "$out/$f.olean" "$here/$f.lean"
  echo "   ok, $(( $(date +%s) - start )) s"
done
