# Tests

Every test compares methylGrapherC with Python: `make check` compares its building blocks with
the interpreter, the others compare whole runs with the Python program. Those need the `src`
directory of methylGrapher 0.3.0pre (`main.py` and the modules beside it, called `<src>` below)
and a Python that runs it; none needs real data.

Pythons differ in a few things that show in the files (see "What 'the same result' means" in
the README), so the tests tell methylGrapherC the version of the interpreter it is compared
with (`-python_version`). The suites of `methylcall/` tell it the first two numbers, and only
for an interpreter older than 3.12, where Python changed how it adds floats; from 3.12 on
methylGrapherC runs with its default there. A test with the Python that runs methylGrapher for
you is the one that says most. `PYTHON=<interpreter>` chooses it for the shell scripts; the
Python scripts compare with the interpreter that runs them.

| test | what is compared | needs | takes |
|---|---|---|---|
| `unit/` (`make check`) | the building blocks: numbers, JSON, `config.ini`, file buffers | Python | 1 minute |
| `stdout/` | the exit status when the standard output cannot be written | Python, `<src>` | seconds |
| `difftest/` | whole runs of every command on 4491 small made-up inputs, with a stand-in for vg (MethylCall as the second half of Main) | Python, `<src>` | 18 minutes |
| `difftest/`, the large cases | the same on 30 inputs of megabytes, and methylGrapherC with several threads against itself with one | Python, `<src>`, 1.5 GB of memory, 11 GB of disk | 5 minutes |
| `methylcall/` | MethylCall on random and on hand-made inputs | Python, `<src>` | 10 minutes |
| `toy/` | the whole pipeline on the toy example of methylGrapher, with the real vg | Python, `<src>`, vg | 15 seconds for a variant |

The times were measured on a shared machine with 32 cores, with the work directories on a local
disk (the large cases: on a node with 16 cores).

The command lines below are given from the top directory of methylGrapherC, after `make`.

## unit/

    make check                      # with python3
    make check PYTHON=<interpreter>

Compiles small programs around single source files (three into `build/`; `report_buffers.sh`
compiles its own into a temporary directory) and compares them with Python:

- `check_pynum.py` with `pynum_tool.c`: `src/pynum.c` against Python's `str(float)`, `sum()` of
  floats in both of its forms (Python 3.12 changed it), `int()`, and the two functions of
  methylGrapher that turn qualities and counts into probabilities (`phred_to_prob` of
  `utility.py` and `heterozygous_prob` of `mcall.py`: copies in the script, or methylGrapher's
  own when `<src>` is given as a second argument).
- `check_files.py` with `json_tool.c` and `config_tool.c`: 6000 node replacement tables, valid
  and damaged, read by `src/replacement.c` and by Python's `json`; 4000 `config.ini` files read
  by `src/config.c` and by the lines of `main.py` and `utility.py` that read them.
- `report_buffers.sh` with `report_buffers.c` and `report_buffers.py`: 2000 random sequences of
  writes to a file through `src/pyout.c` and through a Python file object; the size of the file
  after every write has to be the same. This is what decides the bytes of the report of
  PrepareGenome. The sizes of Python's buffers come from the file system, so
  `tests/unit/report_buffers.sh <python> <directory>` on the file system that holds the real
  reports says more than the default (`/tmp`).

## stdout/

    python3 tests/stdout/stdout_unwritable.py ./methylGrapherC <src>

Python keeps what `print()` writes and hands it on when the program ends; if that fails, the
exit status becomes 120, unless the text was larger than a buffer whose size depends on the
Python. 15 command lines are run by both programs with the standard output on `/dev/full` and
on a pipe that nobody reads, and the exit statuses are compared.

## difftest/

    python3 tests/difftest/make_cases.py <cases_dir>
    PYSRC=<src> PYTHON=<interpreter> tests/difftest/run_cases.sh <cases_dir> <work_dir> [<case>...]

`make_cases.py` writes the cases (the same ones every time), `run_cases.sh` runs each with both
programs in a directory of its own and compares the exit status, the standard output, and every
file that is there afterwards. `<work_dir>` grows to about 1 GB, and it should be on the kind of
file system that the real runs use if the report of PrepareGenome matters to you (see above).
About two cases in three name `fakevg` by its full path, so the cases belong to the place where
the project was when they were written: write them again when it has moved.
The header of `run_cases.sh` describes a case directory and the settings (`JOBS`, `CBIN`,
`C_PYTHON_VERSION`).

| cases | number | what they are about |
|---|---|---|
| `cli_*`, `config_*`, `vgcheck_*` | 489 | the command line as `main.py` reads it, `config.ini`, `vg_check` |
| `prep_*` | 2407 | PrepareGenome: graphs in every shape that `gfa.py` and `utility.py` treat differently, the lambda genome, `-trim`, the report at the sizes where a buffer of Python fills up, the CpG table |
| `align_*` | 464 | Align: the conversion of the reads, plain and compressed, what is done with the output of `vg giraffe`, the logs, the files that are removed |
| `merge_*` | 213 | `mergegaf`: which alignment of a read end is kept |
| `conv_*` | 476 | ConversionRate |
| `mcpg_*` | 442 | MergeCpG |

`fakevg` stands in for vg: it answers `version`, `autoindex` and `giraffe` the same way every
time (alignments made up from the reads, or taken from a file of the case), so that the two
programs can be compared byte by byte and without vg.

The last line of the output counts the verdicts:

- `ok`: the same exit status, standard output and files. `ok (...)` adds a remark, as when the
  Python program does not end and was stopped where methylGrapherC ends with status 1.
- `DECLINED`: methylGrapherC ended with status 3. About 100 cases are there to show that it
  declines what it does not follow (README, "Limits").
- `DIFF`: anything else; `<work_dir>/<case>/details` says what. There should be none.

A few cases expect a known difference (a file `accept` in the case): the Python program hangs,
or ends with status 0 and without its result, where methylGrapherC goes on or stops with an
error; or the interpreter of an old release (up to 3.8.8, 3.9.0 to 3.9.2) ends before it reads
the program, because of an argument that it cannot take (README, "Differences on purpose").
Nothing is compared then, and the remark of the `ok` line says which of them it was. Under an
interpreter that starts, the cases of the last kind are compared like any other.

With Python 3.14 the Python program does not get as far as its work in Align, `mergegaf`,
MethylCall and Main (README, "Differences on purpose"). To compare with 3.14 all the same, give
it the start method of the earlier Pythons: a directory with a file `sitecustomize.py` that
holds

    import multiprocessing
    multiprocessing.set_start_method("fork")

and `PYTHONPATH=<that directory>` in the environment of `run_cases.sh`.

### The large cases, and several threads

    python3 tests/difftest/make_cases.py --scale <cases_dir>
    PYSRC=<src> PYTHON=<interpreter> tests/difftest/run_cases.sh <cases_dir> <work_dir>
    PYTHON=<interpreter> tests/difftest/scale_threads.sh <cases_dir> <work_dir> 8

The usual cases are small: no line is longer than a buffer, no file is read in more than one
piece, no table has to grow. With `--scale`, `make_cases.py` writes 30 other cases that cross
these sizes (`cases_scale.py`, the same files every time):

| cases | number | what is large |
|---|---|---|
| `prep_scale_*` | 12 | PrepareGenome: a chromosome of more than 2^18 short segments with walks of megabytes, segment names that are numbers far from each other and lines in no order, segments and a lambda genome in lines of megabytes; each with and without `-lp` and `-trim` |
| `align_scale_*`, `align_gaf_scale_*` | 6 | Align: 120,000 read pairs, 100,000 compressed single reads with `-directional N`, reads of up to 2.6 million bases, megabytes of alignments for one of the 1000 temporary files, alignment lines of up to 4.5 MB |
| `merge_scale_*` | 3 | `mergegaf`: four of the 1000 temporary files with megabytes, with one thread and with six; lines of up to 4.5 MB |
| `conv_scale_*` | 2 | ConversionRate: 1.5 million lines, counts on the lambda segment that add up to more than 2^32; a segment name and report lines of megabytes |
| `mcpg_scale_*` | 2 | MergeCpG: a million CpGs, counts that do not fit in 32 bits; names and fields of megabytes |
| `align_main_scale_*` | 5 | Main: 280,000 read pairs from a graph of 30,000 segments in which 330,000 cytosines and guanines are not what the sample has; the same with 800,000 more segments in the graph (64 MB); with the CpG validation, a CpG table of 16 MB and 87,596 genotyped cytosines; a table of replaced segments with a million entries, and one written as PrepareGenome would not write it |

They are 1.6 GB (written in two minutes, with 1.5 GB of memory), `<work_dir>` grows to 9 GB, and
a case may take an hour before it is stopped. `--scale=0.02` writes the same kinds of cases at a
fiftieth of the size, to try the scripts; only at the full size does `make_cases.py` check that
the sizes are what they are meant to be.

MethylCall of the Python program gives the same lines in every run only with one thread, so the
large Main cases run with `-t 1`, as nearly all of the usual ones do. `scale_threads.sh` is the
other half: it takes every case of Align, Main, MethylCall and `mergegaf` that asks for one
thread and ended with status 0 in the run of `run_cases.sh`, runs methylGrapherC once more with
`-t <threads>` on a fresh copy of the input, and compares the two runs of methylGrapherC: the
exit status, the standard output and every file, byte for byte (the logs of `vg giraffe` name
the number of threads; that is put right first). It prints `ok` or `DIFF` for every case that
it takes, 12 of the large cases and 355 of the usual ones;
`<work_dir>/<case>/t<threads>.details` says what differs.

## methylcall/

    python3 tests/methylcall/compare_with_python.py ./methylGrapherC <src> [rounds] [seed]
    python3 tests/methylcall/edge_cases.py ./methylGrapherC <src>
    python3 tests/methylcall/cases_around_input.py ./methylGrapherC <src>
    python3 tests/methylcall/sum_modes.py ./methylGrapherC <src>

These are the tests of [mgcall](../../mgcall), whose MethylCall this is, with the name of the
program changed. Each ends with a line `DONE ...` that counts the mismatches (`0 mismatches`
when all is well; `mismatches=0` in the line of `compare_with_python.py`), and each describes
itself in its first lines.

- `compare_with_python.py`: random graphs and alignment files that are rich in the awkward cases
  (indels, clipped ends, paths that visit a segment twice, replaced SNV segments, records that
  the Python program skips), random options; `graph.methyl`, `genotype.info.txt` and the report
  are compared as sets of lines.
- `edge_cases.py`: such inputs rewritten in one specific way each (CRLF line ends, an empty
  alignment file, odd but legal forms of numbers).
- `cases_around_input.py`: everything else that the Python program is sensitive to: text that
  does not decode, files that are pipes, temporary files of an interrupted run, links in the
  work directory, `config.ini`, a directory that cannot be written, the command line.
- `sum_modes.py`: an input full of sites where the two forms of Python's `sum()` give another
  last digit.

The Python program is run with one thread, the only way in which its MethylCall gives the same
result twice.

## toy/

The toy example is `example/example_bs` of methylGrapher: a graph of 8 segments, the lambda
phage genome, and 6000 read pairs. Its reads are made with random numbers that are not seeded,
so make the data once and run both programs on that copy:

    cp -r <methylGrapher>/example/example_bs <somewhere>/toy_data
    (cd <somewhere>/toy_data && python3 make_example.py)     # writes gg.gfa, R1.fastq, R2.fastq

    export TOY_DATA=<somewhere>/toy_data PYSRC=<src> PYTHON=<interpreter>      # and vg on the PATH
    tests/toy/run_variants.sh <out_dir> - trim=Y compress=Y directional=N se=1 lambda=0 cg_only=N \
        genotyping=N cg_only=N,genotyping=N mapq=30 discard=N directional=N,se=1 compress=Y,se=1 \
        directional=N,compress=Y main=1
    tests/toy/threads_check.sh <out_dir>/threads 4

- `toy_pipeline.sh` runs PrepareGenome, Align, MethylCall (or Main), MergeCpG and ConversionRate
  with one program, and keeps a copy of the directory after every step. A variant is a list of
  settings, `-` for the defaults; the header of the script lists them.
- `run_variants.sh` runs every variant with both programs (methylGrapherC with
  `-python_version <version of PYTHON>` behind every command) and compares them with
  `compare_runs.sh`: the files that are there after every step, their bytes, and the exit
  status, the standard output and the standard error of every step (not the standard error of
  MethylCall, which reports its progress there). Each variant ends with `OK` or with the list of
  what differs. Files that vg does not write the same way twice (its distance index, the timings in
  the logs of `vg giraffe`) are compared as far as they can be; compressed files by their
  content; `graph.methyl` and `genotype.info.txt` as sorted lines.
- `threads_check.sh` is for runs with several threads. There the order of the lines of
  `alignment.gaf` is not fixed (in either program, and in vg itself), vg puts the entries of its
  minimizer index (`*.min`) in another order in every run, and MethylCall of the Python program
  does not give the same numbers twice. So PrepareGenome and Align are compared with
  `alignment.gaf` as a set of lines and the minimizer indexes as sets of 8-byte words, and
  MethylCall of methylGrapherC with several threads is compared with MethylCall of the Python
  program with one thread on the same `alignment.gaf`. It ends with `OK: t=<threads>...` when
  all of that agrees.

## A build that checks itself

Memory errors and undefined behaviour show in a build with the sanitizers of the compiler:

    cc -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=undefined -fno-omit-frame-pointer \
       -std=gnu11 -pthread -ffp-contract=off -DMG_PROGRAM_NAME='"methylGrapherC"' src/*.c \
       -o <dir>/methylGrapherC -lz -lm
    export ASAN_OPTIONS=exitcode=99:detect_leaks=0 UBSAN_OPTIONS=halt_on_error=1:exitcode=99:print_stacktrace=1
    CBIN=<dir>/methylGrapherC PYSRC=<src> tests/difftest/run_cases.sh <cases_dir> <work_dir>

A finding ends the run of a case with status 99, which shows as a `DIFF`. The suites of
`methylcall/` take that program as their first argument in the same way.
