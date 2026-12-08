#!/bin/bash
# Compare two runs of toy_pipeline.sh (or two directories with snap/ and logs/ of that layout):
# the files that exist after every step, their content, and what the steps printed.
#
#   compare_runs.sh <reference_dir> <tested_dir> [-v]
#
# For every file of every snapshot one of
#   same            the same bytes
#   same (gunzip)   a .gz file with the same content (gzip stores a time and a name)
#   same (vg)       a file that vg itself does not write the same way twice: its distance index,
#                   the timings in the logs of vg giraffe, and with several threads its
#                   minimizer index
#   same lines      the same lines in another order; expected for graph.methyl and
#                   genotype.info.txt only (MethylCall of the C program writes them sorted)
#   DIFFERENT / MISSING / EXTRA
# Only the lines that are not "same" are printed, unless -v is given. Exit status 0 when nothing
# is DIFFERENT, MISSING or EXTRA, and no file other than those two is in another order.
#
# Environment (for runs with several threads, see threads_check.sh):
#   STEPS       the steps to compare (default: all steps of the reference), as in "1_prepare 2_align"
#   UNORDERED   more files whose lines may be in another order, as in "alignment.gaf"
#   VG_THREADS  the number of threads that vg had, if it is more than 1: the minimizer index
#               (*.min) is then compared as a set of 8-byte words
set -u
REF=$1; NEW=$2; VERBOSE=${3:-}
STEPS=${STEPS:-}
UNORDERED=${UNORDERED:-}
VG_THREADS=${VG_THREADS:-1}
bad=0
words() { # words <file>: its 8-byte words, sorted
    od -An -v -t x8 -w8 "$1" | LC_ALL=C sort
}
wanted() { # wanted <step>: is this step compared?
    [ -z "$STEPS" ] && return 0
    case " $STEPS " in *" $1 "*) return 0 ;; esac
    return 1
}
VG_TIMINGS='seconds|^Mapping speed: |CPU-second|^Memory footprint: '
say() { # say <status> <what>
    case "$1" in
        same | "same (gunzip)" | "same (vg)" | "same (failed)") [ "$VERBOSE" = -v ] && printf '%-14s %s\n' "$1" "$2" ;;
        *) printf '%-14s %s\n' "$1" "$2" ;;
    esac
    return 0
}

for refstep in "$REF"/snap/*/; do
    step=$(basename "$refstep")
    wanted "$step" || continue
    newstep="$NEW/snap/$step"
    if [ ! -d "$newstep" ]; then say MISSING "$step/ (the whole step)"; bad=1; continue; fi
    while IFS= read -r f; do
        if [ ! -e "$newstep/$f" ]; then say MISSING "$step/$f"; bad=1; continue; fi
        if cmp -s "$refstep/$f" "$newstep/$f"; then say same "$step/$f"; continue; fi
        case "$f" in
            *.gz)
                if cmp -s <(gzip -dc "$refstep/$f" 2> /dev/null) <(gzip -dc "$newstep/$f" 2> /dev/null); then
                    say "same (gunzip)" "$step/$f"; continue
                fi ;;
            *.dist)
                # vg writes a byte or two of this index differently from run to run (seen at offset
                # 1050 with vg 1.59.0 in about one run of twenty, with the very same command)
                if [ "$(stat -c %s "$refstep/$f")" = "$(stat -c %s "$newstep/$f")" ] &&
                    [ "$(cmp -l "$refstep/$f" "$newstep/$f" | wc -l)" -le 4 ]; then
                    say "same (vg)" "$step/$f   (vg's index: a few bytes differ, as between two runs of vg)"; continue
                fi ;;
            *.min)
                # with several threads vg autoindex puts the entries of this index in another
                # order in every run (vg 1.59.0 with -t 4: three different files in six runs of
                # the very same command; with -t 1 always the same file)
                if [ "$VG_THREADS" -gt 1 ] 2> /dev/null &&
                    [ "$(stat -c %s "$refstep/$f")" = "$(stat -c %s "$newstep/$f")" ] &&
                    cmp -s <(words "$refstep/$f") <(words "$newstep/$f"); then
                    say "same (vg)" "$step/$f   (vg's index: the same 8-byte words in another order, as between two runs of vg with several threads)"
                    continue
                fi ;;
            alignment.Ref_*.log)
                # the command line, then what vg giraffe reports, with its timings
                if cmp -s <(grep -Ev "$VG_TIMINGS" "$refstep/$f") <(grep -Ev "$VG_TIMINGS" "$newstep/$f"); then
                    say "same (vg)" "$step/$f"; continue
                fi ;;
        esac
        if cmp -s <(LC_ALL=C sort "$refstep/$f") <(LC_ALL=C sort "$newstep/$f"); then
            case " graph.methyl genotype.info.txt $UNORDERED " in
                *" $f "*) say "same lines" "$step/$f" ;;
                *) say "same lines" "$step/$f   <-- the order should be the same here"; bad=1 ;;
            esac
            continue
        fi
        say DIFFERENT "$step/$f"; bad=1
    done < <(cd "$refstep" && find . -type f | sed 's|^\./||' | LC_ALL=C sort)
    while IFS= read -r f; do
        [ -e "$refstep/$f" ] || { say EXTRA "$step/$f"; bad=1; }
    done < <(cd "$newstep" && find . -type f | sed 's|^\./||' | LC_ALL=C sort)
done

# what the steps printed: standard output and exit status of every step; standard error too,
# except for the steps with MethylCall, which report their progress there, and for a step that
# failed: there the Python program prints a traceback and the C program a message, and both
# only have to say something
for reflog in "$REF"/logs/*.rc; do
    step=$(basename "$reflog" .rc)
    wanted "$step" || continue
    for kind in rc out err args; do
        case "$kind:$step" in err:3_call | err:2_main) continue ;; esac
        if [ ! -e "$NEW/logs/$step.$kind" ]; then say MISSING "logs/$step.$kind"; bad=1
        elif cmp -s "$REF/logs/$step.$kind" "$NEW/logs/$step.$kind"; then say same "logs/$step.$kind"
        elif [ "$kind" = err ] && [ "$(cat "$reflog")" != 0 ] && [ -s "$REF/logs/$step.err" ] && [ -s "$NEW/logs/$step.err" ]; then
            say "same (failed)" "logs/$step.err   (a failed step: both programs report an error)"
        else say DIFFERENT "logs/$step.$kind"; bad=1; fi
    done
done
[ $bad = 0 ] && echo "OK: $NEW agrees with $REF"
exit $bad
