#!/bin/bash
# Run the toy example (example/example_bs of methylGrapher) with one program and keep a copy of
# the directory after every step.
#
#   TOY_DATA=<dir> toy_pipeline.sh <out_dir> <variant> <program> [leading program arguments...]
#
# TOY_DATA is a directory with gg.gfa, lambda.fa, R1.fastq and R2.fastq: the files of
# example/example_bs after "python3 make_example.py" has run there (the reads are random, so
# two programs can only be compared on the same copy). vg has to be on the PATH.
#
# <variant> is a comma-separated list of settings, "-" for the defaults:
#   t=<n>          threads (default 1)
#   trim=Y         PrepareGenome -trim Y
#   compress=Y     Align -compress Y
#   directional=N  Align -directional N
#   se=1           single-end (no -fq2)
#   lambda=0       PrepareGenome without -lp (ConversionRate then fails)
#   cg_only=N, genotyping=N, mapq=<n>, discard=N   MethylCall options
#   vg=<path>      -vg_path (default: vg from PATH)
#   main=1         use the "main" command instead of Align + MethylCall
#
# Everything runs with the output directory as the current directory and with relative paths,
# so that two programs write the same paths into their logs.
#
# EXTRA_OPTIONS, if it is set, is a list of options that are put behind the command of every
# step, as in EXTRA_OPTIONS="-python_version 3.10.12": this is how run_variants.sh and
# threads_check.sh tell methylGrapherC the version of the interpreter. They are not written to
# logs/<step>.args, which are compared between the two programs.
set -u
OUT=$1; VARIANT=$2; shift 2
DATA=${TOY_DATA:?set TOY_DATA to the directory with gg.gfa, lambda.fa, R1.fastq and R2.fastq}

T=1; TRIM=; COMPRESS=; DIRECTIONAL=Y; SE=0; LAMBDA=1; CG_ONLY=Y; GENO=Y; MAPQ=; DISCARD=; VG=; MAIN=0
IFS=, read -ra SETTINGS <<< "$VARIANT"
for s in "${SETTINGS[@]}"; do
    case "$s" in
        -) ;;
        t=*) T=${s#t=} ;;
        trim=*) TRIM=${s#trim=} ;;
        compress=*) COMPRESS=${s#compress=} ;;
        directional=*) DIRECTIONAL=${s#directional=} ;;
        se=*) SE=${s#se=} ;;
        lambda=*) LAMBDA=${s#lambda=} ;;
        cg_only=*) CG_ONLY=${s#cg_only=} ;;
        genotyping=*) GENO=${s#genotyping=} ;;
        mapq=*) MAPQ=${s#mapq=} ;;
        discard=*) DISCARD=${s#discard=} ;;
        vg=*) VG=${s#vg=} ;;
        main=*) MAIN=${s#main=} ;;
        *) echo "unknown setting $s" >&2; exit 2 ;;
    esac
done

rm -rf "$OUT"; mkdir -p "$OUT/run" "$OUT/logs" "$OUT/snap"
cp "$DATA"/gg.gfa "$DATA"/lambda.fa "$DATA"/R1.fastq "$DATA"/R2.fastq "$OUT/run/"
cd "$OUT/run" || exit 2

step() { # step <name> <command> <args...>: run the program, keep stdout, stderr, exit status and a snapshot
    local name=$1; shift
    "${PROG[@]}" "$1" "${EXTRA[@]}" "${@:2}" > "../logs/$name.out" 2> "../logs/$name.err"
    echo $? > "../logs/$name.rc"
    printf '%s\n' "$*" > "../logs/$name.args"
    cp -a . "../snap/$name"
}
PROG=("$@")
read -ra EXTRA <<< "${EXTRA_OPTIONS:-}"
VGOPT=(); [ -n "$VG" ] && VGOPT=(-vg_path "$VG")

PREP=(PrepareGenome -gfa ./gg.gfa -prefix methylgrapher.genome -t "$T" "${VGOPT[@]}")
[ "$LAMBDA" = 1 ] && PREP+=(-lp ./lambda.fa)
[ -n "$TRIM" ] && PREP+=(-trim "$TRIM")
step 1_prepare "${PREP[@]}"

ALIGN=(-t "$T" -fq1 ./R1.fastq -index_prefix methylgrapher.genome -work_dir ./ -directional "$DIRECTIONAL")
[ "$SE" = 0 ] && ALIGN+=(-fq2 ./R2.fastq)
[ -n "$COMPRESS" ] && ALIGN+=(-compress "$COMPRESS")
CALL=(-t "$T" -index_prefix methylgrapher.genome -work_dir ./ -cg_only "$CG_ONLY" -genotyping_cytosine "$GENO")
[ -n "$MAPQ" ] && CALL+=(-minimum_mapq "$MAPQ")
[ -n "$DISCARD" ] && CALL+=(-discard_multimapped "$DISCARD")

if [ "$MAIN" = 1 ]; then
    # "main" ignores -vg_path, so vg has to be on PATH
    step 2_main Main "${ALIGN[@]}" "${CALL[@]:6}"
else
    step 2_align Align "${ALIGN[@]}" "${VGOPT[@]}"
    step 3_call MethylCall "${CALL[@]}"
fi
step 4_mergecpg MergeCpG -index_prefix methylgrapher.genome -work_dir ./
step 5_conversionrate ConversionRate -index_prefix methylgrapher.genome -work_dir ./
