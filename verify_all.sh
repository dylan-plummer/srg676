#!/usr/bin/env bash
# Verification for RSHCD(676,-) and srg(676,324,154,156). Needs Python 3.10+ with numpy and networkx, and a C++17
# compiler for the search replay. Usage: ./verify_all.sh (about 20 seconds).
# FULL=1 adds verify/props.py (python-igraph: |Aut|, K4 counts and the 128 examples, about 3 minutes on 4 threads),
# construct/audit.py (standard library, about 2 minutes) and the C++ profile checker of the 128 examples.
# Every step exits nonzero on failure, so the script stops at the first failed check.
set -euo pipefail
PY=${PY:-python3}
ROOT=$(cd "$(dirname "$0")" && pwd)
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
export MPLCONFIGDIR="$TMP/mpl" OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-4} OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
if [ "${FULL:-0}" = 1 ]; then
  $PY -I -B -c "import sys, numpy, networkx, igraph; print('python', sys.version.split()[0], 'numpy', numpy.__version__, 'networkx', networkx.__version__, 'igraph', igraph.__version__)"
else
  $PY -I -B -c "import sys, numpy, networkx; print('python', sys.version.split()[0], 'numpy', numpy.__version__, 'networkx', networkx.__version__)"
fi
run_cmp() {   # run_cmp <expected output file> <command...>: run, then compare its output with the recorded file
  local expected=$1; shift
  "$@" > "$TMP/out.txt"
  cmp "$TMP/out.txt" "$expected"
}
echo "== original programs, run on a copy with their outputs removed first"
cp -r "$ROOT/construct" "$ROOT/data" "$ROOT/graphs" "$TMP/"
rm -f "$TMP/data/R.txt" "$TMP/data/sample.txt" "$TMP"/graphs/*.g6
cd "$TMP/construct"
run_cmp certificate.txt "$PY" -I -B certificate.py
run_cmp construct.txt "$PY" -I -B construct.py
run_cmp family.txt "$PY" -I -B family.py
for f in data/R.txt data/sample.txt graphs/srg676_324_154_156.g6 graphs/srg676_351_182_182.g6 graphs/sample.g6; do
  cmp "$TMP/$f" "$ROOT/$f"
done
echo "certificate, construction and family reproduce their recorded output and all data and graph files byte for byte"
echo "== search replay (construct/discovery)"
cd "$TMP/construct/discovery"
g++ -O3 -std=c++17 merge.cpp -o "$TMP/merge676"
"$TMP/merge676" > "$TMP/replay.txt" 2> /dev/null
"$PY" -I -B decode.py hit.txt > /dev/null
if cmp -s "$TMP/replay.txt" hit.txt; then
  echo "the replay reproduces discovery/hit.txt, which decodes to the certificate"
else   # the search order may depend on the C++ standard library; the saved hit is what matters
  "$PY" -I -B decode.py "$TMP/replay.txt" > /dev/null
  echo "note: the replay found a different candidate on this system; it and the saved hit both decode to the certificate"
fi
echo "== independent checks from the note"
cd "$ROOT/verify"
$PY -I -B rebuild.py
$PY -I -B formulas.py
$PY -I -B tournaments.py
if [ "${FULL:-0}" = 1 ]; then
  echo "== computed properties"
  $PY -I -B props.py
  cd "$TMP/construct"
  run_cmp audit.txt "$PY" -I -B audit.py
  echo "audit.py reproduces audit.txt"
  g++ -O3 -std=c++17 sample_check.cpp -o "$TMP/check676"
  "$TMP/check676" < "$ROOT/graphs/sample.g6" > "$TMP/profiles.txt"
  cmp "$TMP/profiles.txt" "$ROOT/data/profiles.txt"
  echo "sample_check reproduces data/profiles.txt"
fi
echo "ALL DONE"
