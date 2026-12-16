#!/bin/sh
# Run from any directory. Build only in a private temporary directory.
set -eu
cd "$(dirname "$0")"
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
export ASAN_OPTIONS=halt_on_error=1:detect_leaks=1 UBSAN_OPTIONS=halt_on_error=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cc=${CC:-cc}
python=${PYTHON:-python3}

"$cc" -std=c11 -Wall -Wextra -Werror -pedantic -O3 sweep.c -lm -o "$tmp/sweep"
"$cc" -std=c11 -Wall -Wextra -Werror -pedantic -O1 -g -fsanitize=address,undefined \
    -fno-omit-frame-pointer -no-pie sweep.c -lm -o "$tmp/sanitized"
"$tmp/sweep" > "$tmp/rows"
"$tmp/sanitized" > "$tmp/san-rows"
cmp "$tmp/rows" "$tmp/san-rows"
"$tmp/sweep" --bench
"$tmp/sanitized" --bench > /dev/null

run_mode() {
    "$python" "$@" test_companion.py
    "$python" "$@" replay.py "$tmp/rows" > "$tmp/report"
    diff -u expected.txt "$tmp/report"
}
run_mode -I -B
run_mode -I -O -B
run_mode -I -B -W error
grep '^VERIFIED' "$tmp/report"
