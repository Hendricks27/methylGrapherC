#!/bin/sh
# Test src/pyout.c, the file object with which PrepareGenome writes its report, against a Python.
#
#   tests/unit/report_buffers.sh <python> [<directory> [<count> [<size>...]]]
#
# <python>     the interpreter to compare with
# <directory>  where the test file is written (default: /tmp). The block size of its file system
#              is the size of a buffer, so a test on the file system of the real reports is the
#              one that says most.
# <count>      the number of random sequences of writes (default 2000)
# <size>...    sizes around which the lengths of the writes are drawn (default: the block size
#              of <directory>, and 131072 with Python 3.14 or later)
#
# Prints "same" (exit status 0) or the first lines that differ (exit status 1).
set -eu
HERE=$(cd "$(dirname "$0")" && pwd)
SRC=$HERE/../../src
[ $# -ge 1 ] || { sed -n '2,13p' "$0" >&2; exit 2; }
PY=$1
DIR=${2:-/tmp}
COUNT=${3:-2000}
if [ $# -gt 3 ]; then shift 3; else set --; fi
T=$(mktemp -d "${TMPDIR:-/tmp}/report_buffers.XXXXXX")
F=$(mktemp "$DIR/report_buffers.XXXXXX")
trap 'rm -rf "$T" "$F"' EXIT
${CC:-cc} -O2 -std=gnu11 -I"$SRC" -o "$T/driver" "$HERE/report_buffers.c" \
    "$SRC/pyout.c" "$SRC/pytext.c" "$SRC/util.c" "$SRC/pynum.c" -lm
VERSION=$("$PY" -I -c 'import sys; print(*sys.version_info[:3])')
if [ $# -eq 0 ]; then
    set -- "$(stat -c %o "$DIR")"
    case "$VERSION" in "3 14 "* | "3 1[5-9] "* | "3 [2-9][0-9] "*) set -- "$@" 131072 ;; esac
fi
"$PY" -I "$HERE/report_buffers.py" 1 "$COUNT" "$F" "$@" > "$T/python.out"
# shellcheck disable=SC2086
"$T/driver" $VERSION "$F" < "$T/python.out" > "$T/c.out"
if cmp -s "$T/python.out" "$T/c.out"; then
    echo "same: Python $(echo "$VERSION" | tr ' ' .), $COUNT sequences in $DIR, sizes $*"
else
    echo "DIFFERENT: Python $(echo "$VERSION" | tr ' ' .), in $DIR, sizes $* (< Python, > src/pyout.c)"
    diff "$T/python.out" "$T/c.out" | head -6
    exit 1
fi
