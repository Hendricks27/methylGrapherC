#!/bin/bash
# Run the toy example with the Python program and with methylGrapherC for a list of variants
# (see toy_pipeline.sh) and compare the two runs of every variant.
#
#   TOY_DATA=<dir> PYSRC=<methylGrapher src dir> run_variants.sh <out_dir> <variant> [<variant>...]
#
# The Python run of a variant is kept in <out_dir>/ref/py_<name> and reused when it is there; the
# C run goes to <out_dir>/c/<name> and is made again every time. <name> is the variant with
# "," and "=" replaced, "default" for "-".
#
# Variants with more than one thread are for threads_check.sh: there the order of the lines, and
# in the Python MethylCall even the numbers, are not the same in two runs.
#
# Environment:
#   TOY_DATA    the directory with gg.gfa, lambda.fa, R1.fastq and R2.fastq (see toy_pipeline.sh)
#   PYSRC       the src directory of methylGrapher
#   PYTHON      the interpreter that runs it (default: python3)
#   C_PROGRAM   the methylGrapherC to test (default: the one two directories up)
#   C_PYTHON_VERSION   methylGrapherC is told the version of the Python it is compared with, since
#               Pythons differ in a few results: "-python_version <version of PYTHON>" is put
#               behind its commands. Set this to another version, or to "none" for runs without
#               that option.
# vg has to be on the PATH.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
PYTHON=${PYTHON:-python3}
PYSRC=${PYSRC:?set PYSRC to the src directory of methylGrapher}
C_PROGRAM=${C_PROGRAM:-$HERE/../../methylGrapherC}
: "${TOY_DATA:?set TOY_DATA to the directory with gg.gfa, lambda.fa, R1.fastq and R2.fastq}"
[ $# -ge 2 ] || { echo "usage: run_variants.sh <out_dir> <variant> [<variant>...]" >&2; exit 2; }
command -v vg > /dev/null || { echo "vg is not on the PATH" >&2; exit 2; }
C_PYTHON_VERSION=${C_PYTHON_VERSION:-$("$PYTHON" -I -c 'import sys; print("%d.%d.%d" % sys.version_info[:3])')}
[ -n "$C_PYTHON_VERSION" ] || { echo "cannot run $PYTHON" >&2; exit 2; }
C_OPTIONS=; [ "$C_PYTHON_VERSION" != none ] && C_OPTIONS="-python_version $C_PYTHON_VERSION"
mkdir -p "$1"; OUT=$(cd "$1" && pwd); shift
export TOY_DATA PYTHONDONTWRITEBYTECODE=1

status=0
for variant in "$@"; do
    name=$(printf '%s' "$variant" | tr ',=' '__'); [ "$variant" = - ] && name=default
    if [ ! -d "$OUT/ref/py_$name/snap" ]; then
        EXTRA_OPTIONS='' "$HERE/toy_pipeline.sh" "$OUT/ref/py_$name" "$variant" "$PYTHON" "$PYSRC/main.py" > /dev/null 2>&1
    fi
    EXTRA_OPTIONS=$C_OPTIONS "$HERE/toy_pipeline.sh" "$OUT/c/$name" "$variant" "$C_PROGRAM" > /dev/null 2>&1
    echo "=== $variant: exit statuses Python $(cat "$OUT/ref/py_$name"/logs/*.rc | tr '\n' ' ') C $(cat "$OUT/c/$name"/logs/*.rc | tr '\n' ' ')"
    "$HERE/compare_runs.sh" "$OUT/ref/py_$name" "$OUT/c/$name" || status=1
done
exit $status
