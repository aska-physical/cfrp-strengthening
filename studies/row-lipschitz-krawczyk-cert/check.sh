#!/usr/bin/env bash
set -euo pipefail

export CUDA_VISIBLE_DEVICES=""
export HF_HUB_OFFLINE=1
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1

HERE="$(cd "$(dirname "$0")" && pwd)"
TMPDIR_WORK="$(mktemp -d)"
trap 'rm -rf "$TMPDIR_WORK"' EXIT

echo "[1/5] Building ISO C11 oracles (-O3 and ASan/UBSan)..."
cc -std=c11 -O3 -Wall -Wextra -Werror -pedantic "$HERE/certify.c" -o "$TMPDIR_WORK/certify_o3"
cc -std=c11 -O1 -g -Wall -Wextra -Werror -pedantic \
   -fsanitize=address,undefined -fno-omit-frame-pointer \
   "$HERE/certify.c" -o "$TMPDIR_WORK/certify_asan"

echo "[2/5] Checking 5-way exact byte-identical SHA-256 parity..."
python3 -I -B "$HERE/krawczyk_cert.py" --generate > "$TMPDIR_WORK/py_ib.txt"
python3 -I -O -B "$HERE/krawczyk_cert.py" --generate > "$TMPDIR_WORK/py_iob.txt"
python3 -I -B -W error "$HERE/krawczyk_cert.py" --generate > "$TMPDIR_WORK/py_iw.txt"
"$TMPDIR_WORK/certify_o3" --generate > "$TMPDIR_WORK/c_o3.txt"
"$TMPDIR_WORK/certify_asan" --generate > "$TMPDIR_WORK/c_asan.txt"

CERT_SHA="$(sha256sum "$HERE/certificate.txt" | awk '{print $1}')"
for f in py_ib.txt py_iob.txt py_iw.txt c_o3.txt c_asan.txt; do
    GOT="$(sha256sum "$TMPDIR_WORK/$f" | awk '{print $1}')"
    if [ "$GOT" != "$CERT_SHA" ]; then
        echo "FAIL: parity mismatch on $f ($GOT != $CERT_SHA)" >&2
        exit 1
    fi
done
echo "PASS: 5-way SHA-256 = $CERT_SHA"

echo "[3/5] Running --verify across all 5 modes..."
python3 -I -B "$HERE/krawczyk_cert.py" --verify "$HERE/certificate.txt"
python3 -I -O -B "$HERE/krawczyk_cert.py" --verify "$HERE/certificate.txt"
python3 -I -B -W error "$HERE/krawczyk_cert.py" --verify "$HERE/certificate.txt"
"$TMPDIR_WORK/certify_o3" --verify "$HERE/certificate.txt"
"$TMPDIR_WORK/certify_asan" --verify "$HERE/certificate.txt"

echo "[4/5] Running semantic mutation & AST/source suite in all 3 isolated Python modes..."
python3 -I -B "$HERE/test_mutations.py"
python3 -I -O -B "$HERE/test_mutations.py"
python3 -I -B -W error "$HERE/test_mutations.py"

echo "[5/5] Verifying SHA256SUMS..."
(cd "$HERE" && sha256sum -c SHA256SUMS)
echo "ALL CHECKS PASSED."
