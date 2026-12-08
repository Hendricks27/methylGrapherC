#!/bin/bash
# Run test cases with the Python program and with methylGrapherC and compare what they do.
#
#   PYSRC=<methylGrapher src dir> run_cases.sh <cases_dir> <work_dir> [<case>...]
#                                                          (all cases if none is named)
#
# <cases_dir> is written by make_cases.py; <work_dir> receives a directory for every case.
#
# A case is a directory <cases_dir>/<name> with
#   args      the arguments, one in a line; @VG@ stands for the path of fakevg
#   input/    the files the run starts with (the run has a copy of it as its current directory)
#   env       optional: NAME=value lines for the environment of both programs
#   timeout   optional: seconds after which a program is stopped (default 60)
#   ignore    optional: files (shell patterns, one in a line) that are not compared
#   unordered optional: files (shell patterns) of which the lines are compared without their order
#             (the results of a run with several workers)
#   progdir/  optional: files to put beside the programs (config.ini)
#   modes     optional: "<octal mode> <path>" lines, permissions to set in the copies of input/
#   accept    optional: a known difference, for which nothing is compared. "python-hangs": the
#             Python program does not end while the C program goes on. "c-stops": the Python
#             program ends with status 0 (or not at all) without the result, the C program
#             with status 1. "python-does-not-start": the interpreter of an old release ends
#             with a fatal error before it reads the program (an argument that it cannot take),
#             the C program goes on; where the interpreter starts, the case is compared like
#             any other.
#
# Both programs get fakevg as "vg" on their PATH. The C program is told which Python it is
# compared with: "-python_version <version of PYTHON>" is put behind its command (set
# C_PYTHON_VERSION to another version, or to "none" for a run without that option).
# For every case one line is printed:
#   ok        same exit status, same standard output, same files with the same content, and
#             both or neither wrote to the standard error
#   ok (...)  the same, with a remark: the Python program did not end and was stopped where the
#             C program ends with exit status 1; or only one of them wrote to the standard error;
#             or one of the known differences of "accept" (nothing was compared then)
#   DECLINED  the C program ended with exit status 3 (input that it does not follow)
#   DIFF      anything else; <work_dir>/<name>/details says what
#
# Environment:
#   PYSRC             the src directory of methylGrapher (main.py and the modules beside it)
#   PYTHON            the interpreter that runs it (default: python3)
#   CBIN              the methylGrapherC to test (default: the one two directories up)
#   JOBS              cases run at a time (default 4)
#   C_PYTHON_VERSION  see above
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
PYTHON=${PYTHON:-python3}
PYSRC=${PYSRC:?set PYSRC to the src directory of methylGrapher}
CBIN=${CBIN:-$HERE/../../methylGrapherC}
JOBS=${JOBS:-4}
[ -e "$PYSRC/main.py" ] || { echo "no main.py in $PYSRC" >&2; exit 2; }
[ -x "$CBIN" ] || { echo "$CBIN is not there (build it, or set CBIN)" >&2; exit 2; }
C_PYTHON_VERSION=${C_PYTHON_VERSION:-$("$PYTHON" -I -c 'import sys; print("%d.%d.%d" % sys.version_info[:3])')}
[ -n "$C_PYTHON_VERSION" ] || { echo "cannot run $PYTHON" >&2; exit 2; }
export PYTHON PYSRC CBIN C_PYTHON_VERSION

listing() { # every file and directory below the current directory, without the ignored ones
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

run_one() {
    local name=$1 c=$CASES/$1 w=$WORK/$1
    [ -d "$w" ] && chmod -R u+rwX "$w" 2> /dev/null
    rm -rf "$w"
    mkdir -p "$w/py" "$w/c"
    if [ -d "$c/input" ]; then
        cp -a "$c/input/." "$w/py/"
        cp -a "$c/input/." "$w/c/"
    fi
    local mode path line
    if [ -e "$c/modes" ]; then
        while read -r mode path; do chmod "$mode" "$w/py/$path" "$w/c/$path"; done < "$c/modes"
    fi
    local py_main=$WORK/_prog/py/main.py c_bin=$WORK/_prog/c/methylGrapherC
    if [ -d "$c/progdir" ]; then
        mkdir -p "$w/prog_py" "$w/prog_c"
        cp "$PYSRC"/*.py "$w/prog_py/"
        cp "$CBIN" "$w/prog_c/methylGrapherC"
        cp -a "$c/progdir/." "$w/prog_py/"
        cp -a "$c/progdir/." "$w/prog_c/"
        py_main=$w/prog_py/main.py
        c_bin=$w/prog_c/methylGrapherC
    fi
    local args=()
    while IFS= read -r line || [ -n "$line" ]; do args+=("${line//@VG@/$HERE/fakevg}"); done < "$c/args"
    local cargs=("${args[@]}")
    if [ ${#args[@]} -ge 1 ] && [ "$C_PYTHON_VERSION" != none ]; then
        cargs=("${args[0]}" -python_version "$C_PYTHON_VERSION" "${args[@]:1}")
    fi
    local t=60
    [ -e "$c/timeout" ] && t=$(cat "$c/timeout")
    IGNORE=()
    if [ -e "$c/ignore" ]; then
        while IFS= read -r line; do [ -n "$line" ] && IGNORE+=("$line"); done < "$c/ignore"
    fi

    local UNORDERED=()
    if [ -e "$c/unordered" ]; then
        while IFS= read -r line; do [ -n "$line" ] && UNORDERED+=("$line"); done < "$c/unordered"
    fi

    local side
    for side in py c; do
        (
            cd "$w/$side" || exit 2
            if [ -e "$c/env" ]; then
                while IFS= read -r line; do [ -n "$line" ] && export "$line"; done < "$c/env"
            fi
            export PATH=$WORK/_prog/bin:$PATH PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1
            if [ $side = py ]; then
                timeout -k 5 "$t" "$PYTHON" "$py_main" "${args[@]}" > ../py.out 2> ../py.err < /dev/null
            else
                timeout -k 5 "$t" "$c_bin" "${cargs[@]}" > ../c.out 2> ../c.err < /dev/null
            fi
            echo $? > "../$side.rc"
        )
    done

    # ---- compare ----
    local prc crc hang=0 bad=0 remark=
    prc=$(cat "$w/py.rc"); crc=$(cat "$w/c.rc")
    : > "$w/details"
    [ -e "$c/modes" ] && chmod -R u+rwX "$w/py" "$w/c"
    if [ "$prc" = 124 ] || [ "$prc" = 137 ]; then hang=1; fi
    if [ $hang = 1 ] && [ -e "$c/accept" ] && grep -qx 'python-hangs' "$c/accept" && [ "$crc" != 124 ] && [ "$crc" != 137 ]; then
        # a known difference: the Python program never ends here and the C program goes on
        printf 'ok        %s   exit %s   (Python does not end, C goes on: a known difference)\n' "$name" "$crc" > "$w/verdict"
        return
    fi
    if [ -e "$c/accept" ] && grep -qx 'python-does-not-start' "$c/accept" && [ "$prc" = 1 ] && [ ! -s "$w/py.out" ] &&
        [ "$(head -c 19 "$w/py.err")" = "Fatal Python error:" ] && { [ "$crc" = 0 ] || [ "$crc" = 1 ]; }; then
        # a known difference: the interpreter of an old release cannot take one of the arguments and
        # ends before it reads main.py; the C program reads the argument as the later releases do
        printf 'ok        %s   exit %s   (the Python interpreter does not start, C goes on: a known difference)\n' "$name" "$crc" > "$w/verdict"
        return
    fi
    if [ "$crc" = 124 ] || [ "$crc" = 137 ]; then
        echo "the C program did not end" >> "$w/details"; bad=1
    fi
    if [ -e "$c/accept" ] && grep -qx 'c-stops' "$c/accept" && [ "$crc" = 1 ] && { [ "$prc" = 0 ] || [ $hang = 1 ]; }; then
        # a known difference: the Python program loses one of its processes and ends with status 0
        # (or never), without the result; the C program stops with status 1
        printf 'ok        %s   exit 1   (Python: exit %s without the result, C stops: a known difference)   %s\n' "$name" "$prc" \
            "$(head -c 200 "$w/c.err" | head -1)" > "$w/verdict"
        return
    fi
    if [ "$crc" = 3 ]; then
        printf 'DECLINED  %s   (Python: exit %s)   %s\n' "$name" "$prc" "$(head -c 300 "$w/c.err" | head -1)" > "$w/verdict"
        return
    fi
    if [ $hang = 1 ]; then
        [ "$crc" = 1 ] || { echo "exit status: Python did not end, C $crc" >> "$w/details"; bad=1; }
        remark="Python does not end, C exit 1: $(head -c 230 "$w/c.err" | head -1 | sed 's/^methylGrapherC: //')"
        # what is in the result when the Python program is stopped is a matter of its buffers
        IGNORE+=("alignment.gaf" "*/alignment.gaf")
    elif [ "$prc" != "$crc" ]; then
        echo "exit status: Python $prc, C $crc" >> "$w/details"; bad=1
    fi
    if ! cmp -s "$w/py.out" "$w/c.out"; then
        { echo "standard output differs:"; diff <(head -c 2000 "$w/py.out") <(head -c 2000 "$w/c.out") | head -20; } >> "$w/details"; bad=1
    fi
    (cd "$w/py" && listing) > "$w/py.list"
    (cd "$w/c" && listing) > "$w/c.list"
    if ! cmp -s "$w/py.list" "$w/c.list"; then
        { echo "not the same files (< Python, > C):"; diff "$w/py.list" "$w/c.list" | grep '^[<>]' | head -20; } >> "$w/details"; bad=1
    fi
    local entry
    while IFS= read -r entry; do
        case "$entry" in f\ *) ;; *) continue ;; esac
        path=${entry#f }
        [ -f "$w/c/$path" ] || continue
        cmp -s "$w/py/$path" "$w/c/$path" && continue
        case "$path" in
            *.gz) cmp -s <(gzip -dc "$w/py/$path" 2> /dev/null) <(gzip -dc "$w/c/$path" 2> /dev/null) && continue ;;
        esac
        local pattern same=0
        for pattern in "${UNORDERED[@]}"; do
            # shellcheck disable=SC2254
            case "$path" in $pattern) cmp -s <(LC_ALL=C sort "$w/py/$path") <(LC_ALL=C sort "$w/c/$path") && same=1 ;; esac
        done
        [ $same = 1 ] && continue
        echo "content differs: $path" >> "$w/details"; bad=1
    done < "$w/py.list"
    if [ $hang = 0 ]; then
        if [ -s "$w/py.err" ] && [ ! -s "$w/c.err" ]; then remark="${remark:+$remark; }only Python writes to stderr"; fi
        if [ ! -s "$w/py.err" ] && [ -s "$w/c.err" ]; then remark="${remark:+$remark; }only C writes to stderr"; fi
    fi
    if [ $bad = 1 ]; then
        printf 'DIFF      %s   %s\n' "$name" "$(head -1 "$w/details")" > "$w/verdict"
    else
        printf 'ok        %s   exit %s%s\n' "$name" "$crc" "${remark:+   ($remark)}" > "$w/verdict"
    fi
}

if [ "${1:-}" = --one ]; then
    CASES=$2; WORK=$3
    run_one "$4"
    exit 0
fi

CASES=$(cd "$1" && pwd); mkdir -p "$2"; WORK=$(cd "$2" && pwd); shift 2
mkdir -p "$WORK/_prog/py" "$WORK/_prog/c" "$WORK/_prog/bin"
cp "$PYSRC"/*.py "$WORK/_prog/py/"
cp "$CBIN" "$WORK/_prog/c/methylGrapherC"
ln -sf "$HERE/fakevg" "$WORK/_prog/bin/vg"

if [ $# -gt 0 ]; then names=("$@"); else mapfile -t names < <(cd "$CASES" && ls | LC_ALL=C sort); fi
printf '%s\n' "${names[@]}" | xargs -P "$JOBS" -I{} bash "$0" --one "$CASES" "$WORK" {}
status=0
for n in "${names[@]}"; do
    cat "$WORK/$n/verdict" 2> /dev/null || { echo "DIFF      $n   (no verdict)"; status=1; }
done > "$WORK/_verdicts"
cat "$WORK/_verdicts"
echo "---- $(grep -c '^ok' "$WORK/_verdicts") ok, $(grep -c '^DECLINED' "$WORK/_verdicts") declined, $(grep -c '^DIFF' "$WORK/_verdicts") different"
grep -q '^DIFF' "$WORK/_verdicts" && status=1
exit $status
