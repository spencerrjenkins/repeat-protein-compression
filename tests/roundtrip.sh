#!/bin/sh
# End-to-end test of a compressor binary (ideally the sanitizer build):
#  1. byte-exact round trip of real corpus files through every coder;
#  2. corrupted archives must end in a clean error or a CRC failure, never a crash.
# Usage: sh tests/roundtrip.sh BINARY [FILE...]
set -u
BIN=$1
shift
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
FILES=${*:-tests/fixtures/mini.cif tests/fixtures/mini.fa}
fail=0

for f in $FILES; do
    for coder in delta dict s1 s2 s3; do
        "$BIN" c -s "$coder" "$f" "$TMP/a.rpz" || { echo "FAIL compress $f $coder"; fail=1; continue; }
        "$BIN" d "$TMP/a.rpz" "$TMP/a.out" || { echo "FAIL decompress $f $coder"; fail=1; continue; }
        cmp -s "$f" "$TMP/a.out" || { echo "FAIL not identical: $f $coder"; fail=1; }
    done
done
[ "$fail" -eq 0 ] && echo "round trips passed"

# Corruption test: flip one byte at many positions, plus truncation.  A sanitizer
# report or a signal (exit status above 128) is a failure; a diagnostic is not.
for f in $FILES; do
    for coder in s2 s3; do
        "$BIN" c -s "$coder" "$f" "$TMP/good.rpz"
        size=$(wc -c < "$TMP/good.rpz")
        step=$((size / 150 + 1))
        pos=0
        while [ "$pos" -lt "$size" ]; do
            cp "$TMP/good.rpz" "$TMP/bad.rpz"
            printf '\377' | dd of="$TMP/bad.rpz" bs=1 seek="$pos" conv=notrunc 2>/dev/null
            "$BIN" d "$TMP/bad.rpz" "$TMP/bad.out" 2>"$TMP/err"
            status=$?
            if [ "$status" -gt 1 ] || grep -q Sanitizer "$TMP/err"; then
                echo "FAIL crash on corrupted byte $pos of $f ($coder), status $status"
                head -8 "$TMP/err"
                fail=1
                break
            fi
            pos=$((pos + step))
        done
        for keep in 1 4 10 $((size / 2)) $((size - 1)); do
            head -c "$keep" "$TMP/good.rpz" > "$TMP/bad.rpz"
            "$BIN" d "$TMP/bad.rpz" "$TMP/bad.out" 2>"$TMP/err"
            status=$?
            if [ "$status" -gt 1 ] || grep -q Sanitizer "$TMP/err"; then
                echo "FAIL crash on truncation to $keep of $f ($coder), status $status"
                head -8 "$TMP/err"
                fail=1
            fi
        done
    done
done
[ "$fail" -eq 0 ] && echo "corruption tests passed"
exit "$fail"
