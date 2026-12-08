#!/bin/bash
# The toy example with several threads.
#
#   TOY_DATA=<dir> PYSRC=<methylGrapher src dir> threads_check.sh <out_dir> [<threads> [<variant>]]
#
# <threads> is 4 if it is not given; <variant> is a list of more settings of toy_pipeline.sh.
#
# With more than one thread vg does not write its alignments in a fixed order, and it does not
# lay out its minimizer index (*.min) the same way in two runs; the Python program writes its
# lines in the order in which its workers finish, and its MethylCall does not give the same
# numbers in two runs (README.md, "What 'the same result' means"). So the two programs are
# compared in two parts:
#
#   1. PrepareGenome and Align, both programs with <threads>: the same files, with the same
#      lines in alignment.gaf in whatever order, and the same 8-byte words in the minimizer
#      indexes in whatever order.
#   2. MethylCall: methylGrapherC with <threads> on its own alignment.gaf, against the Python
#      program with one thread on a copy of that very file: the same lines in graph.methyl and
#      genotype.info.txt, the same report.txt, the same files left in the directory.
#
# The runs are kept in <out_dir>/py, <out_dir>/c (both made by toy_pipeline.sh) and
# <out_dir>/py1 (the Python MethylCall with one thread). Environment: as run_variants.sh.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
PYTHON=${PYTHON:-python3}
PYSRC=${PYSRC:?set PYSRC to the src directory of methylGrapher}
C_PROGRAM=${C_PROGRAM:-$HERE/../../methylGrapherC}
: "${TOY_DATA:?set TOY_DATA to the directory with gg.gfa, lambda.fa, R1.fastq and R2.fastq}"
[ $# -ge 1 ] || { echo "usage: threads_check.sh <out_dir> [<threads> [<variant>]]" >&2; exit 2; }
command -v vg > /dev/null || { echo "vg is not on the PATH" >&2; exit 2; }
C_PYTHON_VERSION=${C_PYTHON_VERSION:-$("$PYTHON" -I -c 'import sys; print("%d.%d.%d" % sys.version_info[:3])')}
[ -n "$C_PYTHON_VERSION" ] || { echo "cannot run $PYTHON" >&2; exit 2; }
C_OPTIONS=; [ "$C_PYTHON_VERSION" != none ] && C_OPTIONS="-python_version $C_PYTHON_VERSION"
mkdir -p "$1"; OUT=$(cd "$1" && pwd)
T=${2:-4}
VARIANT="t=$T${3:+,$3}"
export TOY_DATA PYTHONDONTWRITEBYTECODE=1

EXTRA_OPTIONS='' "$HERE/toy_pipeline.sh" "$OUT/py" "$VARIANT" "$PYTHON" "$PYSRC/main.py" > /dev/null 2>&1
EXTRA_OPTIONS=$C_OPTIONS "$HERE/toy_pipeline.sh" "$OUT/c" "$VARIANT" "$C_PROGRAM" > /dev/null 2>&1
if [ ! -e "$OUT/c/logs/3_call.args" ]; then
    echo "threads_check.sh: the variant has to run Align and MethylCall apart (no main=1)" >&2
    exit 2
fi

status=0
echo "=== $VARIANT, PrepareGenome and Align: exit statuses Python $(cat "$OUT"/py/logs/[12]_*.rc | tr '\n' ' ') C $(cat "$OUT"/c/logs/[12]_*.rc | tr '\n' ' ')"
STEPS="1_prepare 2_align" UNORDERED=alignment.gaf VG_THREADS=$T "$HERE/compare_runs.sh" "$OUT/py" "$OUT/c" || status=1

# MethylCall of the Python program with one thread, on what methylGrapherC had after Align
read -ra CALL < "$OUT/c/logs/3_call.args"
for i in "${!CALL[@]}"; do
    [ "${CALL[$i]}" = -t ] && CALL[i + 1]=1
done
rm -rf "$OUT/py1"
mkdir -p "$OUT/py1"
cp -a "$OUT/c/snap/2_align" "$OUT/py1/run"
(
    cd "$OUT/py1/run" || exit 2
    "$PYTHON" "$PYSRC/main.py" "${CALL[@]}" > ../call.out 2> ../call.err
    echo $? > ../call.rc
)
ref=$OUT/py1/run; new=$OUT/c/snap/3_call
echo "=== $VARIANT, MethylCall: methylGrapherC with $T threads (exit status $(cat "$OUT/c/logs/3_call.rc")), Python with one (exit status $(cat "$OUT/py1/call.rc"))"
[ "$(cat "$OUT/py1/call.rc")" = "$(cat "$OUT/c/logs/3_call.rc")" ] || { echo "DIFFERENT      the exit status"; status=1; }
if ! cmp -s <(cd "$ref" && find . -type f | LC_ALL=C sort) <(cd "$new" && find . -type f | LC_ALL=C sort); then
    echo "DIFFERENT      the files that are there after MethylCall"; status=1
fi
for f in graph.methyl genotype.info.txt; do
    [ -e "$ref/$f" ] || [ -e "$new/$f" ] || continue
    if cmp -s <(LC_ALL=C sort "$ref/$f") <(LC_ALL=C sort "$new/$f"); then
        echo "same lines     $f   ($(wc -l < "$new/$f") lines)"
    else
        echo "DIFFERENT      $f"; status=1
    fi
done
if cmp -s "$ref/report.txt" "$new/report.txt"; then echo "same           report.txt"; else echo "DIFFERENT      report.txt"; status=1; fi
if cmp -s "$OUT/py1/call.out" "$OUT/c/logs/3_call.out"; then echo "same           what MethylCall printed"; else echo "DIFFERENT      what MethylCall printed"; status=1; fi
[ $status = 0 ] && echo "OK: $VARIANT"
exit $status
