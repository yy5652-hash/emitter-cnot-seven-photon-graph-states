#!/bin/bash
# Reproduce every number in PAPER_emitter.tex.  Offline; Python 3.12 with numpy and scipy.
# Usage: bash run_all.sh PATH_TO_ARCHIVE_MAT [--with-search]
set -euo pipefail
if [[ $# -lt 1 || $# -gt 2 || -z "$1" || "$1" == -* || (${2:-} != "" && ${2:-} != "--with-search") ]]; then
  echo "Usage: bash run_all.sh PATH_TO_ARCHIVE_MAT [--with-search]" >&2
  exit 2
fi
case "$1" in
  /*) ARCHIVE=$1 ;;
  *) ARCHIVE="$PWD/$1" ;;
esac
cd "$(dirname "$0")"
PY=${PY:-python3}
export OMP_NUM_THREADS=1
E92="13 15 16 24 25 26 27 34 36 37 45 57"
E73="13 14 15 16 17 23 27 34 37 45 56 67"
mkdir -p out

echo "[1] cut ranks and archive census"
"$PY" -B cuts_and_archive.py "$ARCHIVE" > out/cuts_and_archive.txt
cat out/cuts_and_archive.txt | cut -c1-200

echo "[2] exact verification of the protocols in the paper"
{
  "$PY" -B verify_protocols.py "$E92" 1234567 search protocols/row92_order1234567.txt
  "$PY" -B verify_protocols.py "$E92" 1234756 search protocols/row92_order1234756.txt
  "$PY" -B verify_protocols.py "$E73" 1234567 search protocols/row73_order1234567.txt
  "$PY" -B verify_protocols.py "$E92" 1234756 primitive protocols/round4_stated_row92_order1234756.txt
} > out/verify_main.txt
grep -E "==|charged|VERDICT|affine" out/verify_main.txt

echo "[3] the eleven archived graphs LC+relabel equivalent to row 92 (archived order 1234567)"
: > out/verify_class92.txt
while read -r r e; do
  "$PY" -B verify_protocols.py "$e" 1234567 search "protocols/class92_row${r}_order1234567.txt" >> out/verify_class92.txt
done < out/row92_class_rows.txt
grep -c "VERDICT: VERIFIED" out/verify_class92.txt | sed 's/^/verified class protocols: /'

echo "[4] negative controls (must FAIL)"
grep -v "CZ a b Y Y" protocols/row92_order1234567.txt > out/neg_drop_one_cz.txt
if "$PY" -B verify_protocols.py "$E73" 1234567 search protocols/row92_order1234567.txt > out/neg1.txt; then echo "NEGATIVE CONTROL 1 UNEXPECTEDLY PASSED"; exit 1; else echo "control 1 (wrong graph) fails as expected"; fi
if "$PY" -B verify_protocols.py "$E92" 1234567 search out/neg_drop_one_cz.txt > out/neg2.txt; then echo "NEGATIVE CONTROL 2 UNEXPECTEDLY PASSED"; exit 1; else echo "control 2 (one CZ removed) fails as expected"; fi

if [[ "${2:-}" == "--with-search" ]]; then
  echo "[5] re-run the witness searches (about 10-200 s each)"
  "$PY" -B search_protocol.py "$E92" 1234567 4 > out/search_row92_1234567_b4.txt
  "$PY" -B search_protocol.py "$E73" 1234567 4 > out/search_row73_1234567_b4.txt
  diff <(grep -v '^#' out/search_row92_1234567_b4.txt) protocols/row92_order1234567.txt && echo "row 92 search reproduces protocol A"
  diff <(grep -v '^#' out/search_row73_1234567_b4.txt) protocols/row73_order1234567.txt && echo "row 73 search reproduces protocol B"
fi
echo "done"
