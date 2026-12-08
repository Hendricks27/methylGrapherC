#!/bin/bash
# The C program with several threads on the inputs of test cases: it has to leave what it leaves with one.
#
#   scale_threads.sh <cases_dir> <work_dir> [<threads> [<case>...]]
#
# <work_dir> is the directory in which run_cases.sh has run the cases: the run of the C program there
# (<work_dir>/<case>/c, c.out, c.rc) is the run with one thread, <work_dir>/_prog/c/methylGrapherC is
# the program. A case is taken if its command is Align, Main, MethylCall or mergegaf (the commands
# that do something with the number of threads), if it asks for one thread ("-t 1", or "-thread 1"
# where there is no -t), and if that run ended with exit status 0. It is run once more on a fresh copy
# of its input in <work_dir>/<case>/t<threads>, with "-t <threads>" after its arguments (8 threads if
# not said), and the two runs are compared: the exit status, the standard output, which files and
# directories there are, and every file byte for byte. One thing is put right before the comparison:
# the logs alignment.Ref_*.log hold the command line of vg giraffe, and with it the number of threads.
#
# This is the other half of the cases of cases_scale.py. The Python program runs MethylCall with one
# thread there, because with more it does not write the same lines in every run; so those cases
# compare the two programs with one thread, and this script compares the C program with itself. It
# works on the usual cases as well.
#
# One line per case that is taken:
#   ok      the same with <threads> threads
#   DIFF    not the same; <work_dir>/<case>/t<threads>.details says what
# and a last line with the counts. Exit status 1 if a case differs.
#
# Environment: PYTHON and C_PYTHON_VERSION as for run_cases.sh. Give what that run was given: the
# C program is told the version of Python in the same way.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
PYTHON=${PYTHON:-python3}

[ $# -ge 2 ] || { echo "usage: scale_threads.sh <cases_dir> <work_dir> [<threads> [<case>...]]" >&2; exit 2; }
CASES=$(cd "$1" && pwd) || exit 2
WORK=$(cd "$2" && pwd) || exit 2
shift 2
THREADS=8
if [ $# -ge 1 ]; then
    THREADS=$1
    shift
fi
case "$THREADS" in '' | *[!0-9]* | 0* | 1) echo "the number of threads has to be 2 or more: $THREADS" >&2; exit 2 ;; esac
BIN=$WORK/_prog/c/methylGrapherC
[ -x "$BIN" ] || { echo "$BIN is not there: run_cases.sh has to run the cases in $WORK first" >&2; exit 2; }
C_PYTHON_VERSION=${C_PYTHON_VERSION:-$("$PYTHON" -I -c 'import sys; print("%d.%d.%d" % sys.version_info[:3])')}
[ -n "$C_PYTHON_VERSION" ] || { echo "cannot run $PYTHON" >&2; exit 2; }

listing() { # every file and directory below the current directory, without the ignored ones (as in run_cases.sh)
    find . -mindepth 1 \( -type d -printf 'd %P\n' -o -type f -printf 'f %P\n' -o -printf 'o %P\n' \) | LC_ALL=C sort |
        while IFS= read -r entry; do
            path=${entry#? }
            skip=0
            for pattern in "${IGNORE[@]}"; do
                # shellcheck disable=SC2254
                case "$path" in $pattern) skip=1 ;; esac
            done
            [ $skip = 0 ] && printf '%s\n' "$entry"
        done
}

one_thread() { # whether the arguments of a case ask for one thread, read as main.py reads them: an option and its value, -t before -thread
    local t="" thread=""
    shift # the command
    while [ $# -ge 2 ]; do
        case "$1" in
            -t) t=$2 ;;
            -thread) thread=$2 ;;
            -*) ;;
            *) return 1 ;;
        esac
        shift 2
    done
    [ $# -eq 0 ] && [ "${t:-$thread}" = 1 ]
}

if [ $# -ge 1 ]; then
    names=("$@")
else
    mapfile -t names < <(cd "$CASES" && ls | LC_ALL=C sort)
fi

ok=0 different=0 others=0 stopped=0
for name in "${names[@]}"; do
    c=$CASES/$name w=$WORK/$name
    [ -e "$c/args" ] || { echo "no case: $name" >&2; exit 2; }
    args=()
    while IFS= read -r line || [ -n "$line" ]; do args+=("${line//@VG@/$HERE/fakevg}"); done < "$c/args"
    taken=0
    if [ ${#args[@]} -ge 1 ]; then
        case "${args[0],,}" in align | main | methylcall | mergegaf) one_thread "${args[@]}" && taken=1 ;; esac
    fi
    if [ $taken = 0 ]; then
        others=$((others + 1))
        continue
    fi
    out=$w/t$THREADS
    : > "$out.details" 2> /dev/null
    rc1=$(cat "$w/c.rc" 2> /dev/null)
    if [ -z "$rc1" ] || [ ! -d "$w/c" ]; then
        printf 'DIFF      %s   %s\n' "$name" "there is no run of run_cases.sh in $w"
        different=$((different + 1))
        continue
    fi
    if [ "$rc1" != 0 ]; then
        stopped=$((stopped + 1))
        continue
    fi

    # the run with several threads, in the way of run_cases.sh
    [ -d "$out" ] && chmod -R u+rwX "$out" 2> /dev/null
    rm -rf "$out"
    mkdir -p "$out"
    [ -d "$c/input" ] && cp -a "$c/input/." "$out/"
    if [ -e "$c/modes" ]; then
        while read -r mode path; do chmod "$mode" "$out/$path"; done < "$c/modes"
    fi
    bin=$BIN
    [ -d "$c/progdir" ] && bin=$w/prog_c/methylGrapherC
    cargs=("${args[@]}" -t "$THREADS")
    [ "$C_PYTHON_VERSION" != none ] && cargs=("${args[0]}" -python_version "$C_PYTHON_VERSION" "${args[@]:1}" -t "$THREADS")
    limit=60
    [ -e "$c/timeout" ] && limit=$(cat "$c/timeout")
    (
        cd "$out" || exit 2
        if [ -e "$c/env" ]; then
            while IFS= read -r line; do [ -n "$line" ] && export "$line"; done < "$c/env"
        fi
        export PATH=$WORK/_prog/bin:$PATH PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1
        timeout -k 5 "$limit" "$bin" "${cargs[@]}" > "$out.out" 2> "$out.err" < /dev/null
        echo $? > "$out.rc"
    )
    [ -e "$c/modes" ] && chmod -R u+rwX "$out"

    # the same as with one thread?
    rcN=$(cat "$out.rc" 2> /dev/null)
    [ "$rcN" = "$rc1" ] || echo "exit status: $rc1 with one thread, ${rcN:-none} with $THREADS" >> "$out.details"
    cmp -s "$w/c.out" "$out.out" || echo "the standard output differs" >> "$out.details"
    IGNORE=()
    if [ -e "$c/ignore" ]; then
        while IFS= read -r line; do [ -n "$line" ] && IGNORE+=("$line"); done < "$c/ignore"
    fi
    (cd "$w/c" && listing) > "$out.list1"
    (cd "$out" && listing) > "$out.list"
    if ! cmp -s "$out.list1" "$out.list"; then
        {
            echo "not the same files and directories (< with one thread, > with $THREADS):"
            diff "$out.list1" "$out.list" | grep '^[<>]' | head -20
        } >> "$out.details"
    fi
    while IFS= read -r entry; do
        case "$entry" in "f "*) ;; *) continue ;; esac
        path=${entry#f }
        [ -f "$out/$path" ] || continue
        cmp -s "$w/c/$path" "$out/$path" && continue
        case "/$path" in
            */alignment.Ref_*.log) # "vg giraffe -p -t <threads> ...", and what the stand-in for vg says of its arguments
                cmp -s "$w/c/$path" <(sed "s/ -t $THREADS / -t 1 /g" "$out/$path") && continue ;;
        esac
        echo "content differs: $path" >> "$out.details"
    done < "$out.list1"

    if [ -s "$out.details" ]; then
        printf 'DIFF      %s   %s\n' "$name" "$(head -1 "$out.details")"
        different=$((different + 1))
    else
        printf 'ok        %s   exit %s with %s threads as with one\n' "$name" "$rcN" "$THREADS"
        ok=$((ok + 1))
    fi
done
echo "---- $ok ok, $different different   ($THREADS threads; not taken: $stopped that did not end with status 0, $others of other commands or other numbers of threads)"
[ $different = 0 ]
