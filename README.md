# methylGrapherC

[methylGrapher](https://github.com/twlab/methylGrapher) for short reads (whole-genome bisulfite
sequencing on a genome graph) as one compiled C program. Every command of `methylGrapher` is
here: PrepareGenome, Align, MethylCall, Main, ConversionRate, MergeCpG and Help, and the two
helpers `mergegaf` and `vg_check`. The command line is the one of the Python program, and each
command reads and writes the files that the Python program reads and writes. No Python is
involved at run time; `vg` is needed for PrepareGenome and Align, as it is for methylGrapher.

The long-read program (`methylGrapherL`) is not part of it.

The reference is methylGrapher 0.3.0pre (commit `c7adcad`; its help text says version 0.2.1).
MethylCall is the code of [mgcall](../mgcall), which has been compared with the Python program
on real data. The other commands have been compared with the Python program on the toy example
(`example/example_bs` of methylGrapher), on about 4500 small made-up cases and on 30 larger ones
(the largest has 256 MB of input), and not on real data yet. `docs/BEHAVIOUR.md` ends with what
was checked, and what was not.

## Build

    make

needs GNU make, a C compiler and zlib (C11, POSIX threads, the math library). It takes a few
seconds and leaves the single file `./methylGrapherC`, which can be copied anywhere. Linux on
x86-64 is what it has been tested on.

    make check      # build, then compare numbers, JSON, config.ini and file buffers with Python (needs python3, about a minute)
    make install    # copy the program to $(PREFIX)/bin; PREFIX is /usr/local unless given, as in: make install PREFIX=$HOME/.local
    make clean      # remove what make built

`CC` and `CFLAGS` choose the compiler and the optimisation, for example `make CFLAGS=-O3`, and
`PYTHON` the interpreter of the check. make does not notice that they have changed, so
`make clean` comes first when a build is there already. The Makefile always adds
`-ffp-contract=off` and refuses fast-math: genotype likelihoods have to be computed one IEEE
operation at a time, as Python does.

## Use

Replace `methylGrapher` (or `python3 .../main.py`) by `methylGrapherC` and keep the rest of the
line:

    methylGrapherC PrepareGenome -gfa graph.gfa -lp lambda.fa -prefix index/pan -t 8
    methylGrapherC Align -t 8 -fq1 R1.fastq -fq2 R2.fastq -index_prefix index/pan -work_dir ./
    methylGrapherC MethylCall -t 8 -index_prefix index/pan -work_dir ./ -cg_only Y -genotyping_cytosine Y
    methylGrapherC MergeCpG -index_prefix index/pan -work_dir ./
    methylGrapherC ConversionRate -index_prefix index/pan -work_dir ./

The command is read without regard to case; every option is `-name value`.

| command | what it does | options |
|---|---|---|
| `PrepareGenome` | adds the lambda phage genome to the graph, writes the C-to-T and the G-to-A converted graph, the table of SNV segments and the list of all CpGs, and has `vg autoindex` index both converted graphs | `-gfa` `-prefix` `-lp` `-trim` `-compress` `-t` `-vg_path` |
| `Align` | converts the reads, aligns them to both converted graphs with `vg giraffe`, and puts the alignments together in `<work_dir>/alignment.gaf` | `-fq1` `-fq2` `-index_prefix` `-work_dir` `-directional` `-compress` `-t` `-vg_path` |
| `MethylCall` | methylation calls (`graph.methyl`) and cytosine genotypes (`genotype.info.txt`) from `alignment.gaf` | `-index_prefix` `-work_dir` `-discard_multimapped` `-minimum_identity` `-minimum_mapq` `-cg_only` `-genotyping_cytosine` `-t` `-batch_size` |
| `Main` | Align, then MethylCall | those of both (`vg` is taken from the `PATH`, whatever `-vg_path` and `config.ini` say, as in methylGrapher) |
| `ConversionRate` | prints the conversion rate seen on the lambda phage segment | `-index_prefix` `-work_dir` |
| `MergeCpG` | puts the two cytosines of every CpG together (`<work_dir>/graph.cpg.tsv`) | `-index_prefix` `-work_dir` |
| `Help`, `-h`, `--help` | prints the help text of methylGrapher | |
| `mergegaf` | the last part of Align alone: the temporary files `alignment.<n>.gaf` put together and removed | `-work_dir` `-t` |
| `vg_check` | runs `vg version` and says what it found | `-vg_path` |

| option | meaning |
|---|---|
| `-gfa <file>` | the graph (GFA, not compressed: PrepareGenome of methylGrapher reads it as plain text, and a `.gz` file ends the run) |
| `-prefix <prefix>` | where PrepareGenome writes the index: `<prefix>.wl.gfa`, `<prefix>.wl.C2T.gfa`, `<prefix>.wl.G2A.gfa`, the files of `vg autoindex` for the two converted graphs, `<prefix>.wl.node.replacement.json`, `<prefix>.cpg.tsv`, `<prefix>.prepare.genome.report.txt` |
| `-lp <file>` | the lambda phage genome (FASTA); without it the conversion rate cannot be estimated |
| `-trim <Y/N>` | default N; Y writes the converted graphs without the SNV segments that the conversion makes equal (an option of `main.py` that its help text does not list) |
| `-index_prefix <prefix>` | the `-prefix` of PrepareGenome |
| `-fq1 <file>`, `-fq2 <file>` | the reads (FASTQ, plain or `.gz`); without `-fq2` the reads are single-end |
| `-work_dir <dir>` | holds `alignment.gaf`, receives the results and `report.txt` (default `./`) |
| `-directional <Y/N>` | default Y |
| `-compress <Y/N>` | default N; Y keeps the converted reads compressed while Align runs. PrepareGenome accepts it and does nothing with it, as in methylGrapher |
| `-discard_multimapped <Y/N>` | default Y |
| `-minimum_identity <n>` | default 20 |
| `-minimum_mapq <n>` | default 0 |
| `-cg_only <Y/N>` | default Y |
| `-genotyping_cytosine <Y/N>` | default N |
| `-t <threads>`, `-thread <threads>` | default 1, or the `thread` entry of `config.ini` |
| `-batch_size <n>` | default 4096; accepted, not used (see below) |
| `-vg_path <path>` | the `vg` to run (default `vg`, or the `vg_path` entry of `config.ini`) |

A yes/no value is one of `Y`, `yes`, `true`, `t`, `1` or `N`, `no`, `false`, `f`, `0`, in any
case. Options that a command does not use, and options that no command knows, are accepted and
ignored, as methylGrapher does.

`config.ini` is looked for where methylGrapher looks for it: in the current directory, in a
directory named `~` in the current directory (the Python program does not expand the `~`), and
beside the program. A file beside the program is read rather than one in the current directory,
and one in `./~/` rather than either. Two entries of its `[default]` block are used, `vg_path`
and `thread`. The file in this directory is methylGrapher's own. `make install` copies the
program alone: without a `config.ini` it runs `vg` from the `PATH` with one thread, which is
what that file says as well.

Two options are not methylGrapher 0.3.0pre's:

| option | meaning |
|---|---|
| `-tmp_dir <dir>` | MethylCall: where its temporary data is kept (default: the work directory). It is about 8% of the size of `alignment.gaf` and is gone when the program ends, however it ends. A fast local disk is a good choice. |
| `-python_version <X.Y>` or `<X.Y.Z>` | the Python whose behaviour is followed where Python versions differ (default: 3.12, its latest releases), see below |

Exit status: 0 done; 1 error (where the Python program ends with an exception or with a
message, and in a few cases where it would do worse, see "Differences on purpose"); 3 the input
is outside what methylGrapherC reproduces exactly (see "Limits"). MethylCall declines before it
writes anything; another command that declines says that its output is incomplete. Status 120
is Python's for text that could not be written to the standard output.

## What "the same result" means

For every command: the same files with the same bytes as the Python program leaves, the same
text on the standard output, and the same exit status. The exceptions:

- **MethylCall** writes the lines of `graph.methyl` and `genotype.info.txt` that the Python
  program writes **when it runs with one thread** (`-t 1`), sorted by segment and position; the
  order of the Python program's lines is arbitrary. `report.txt` gets the same three counts.
  With more than one thread the Python program is not reproducible itself: the reads of a site
  are piled up in an order that depends on scheduling, and where two bases are equally frequent
  or a likelihood is rounded, the outcome changes from run to run (about 0.3% of the genotype
  lines on a real sample). methylGrapherC gives the one-thread result with any number of
  threads. `-batch_size` only sets how the Python program hands work to its processes.
- **Align** (and `mergegaf`) writes `alignment.gaf` in the order of the 1000 temporary files,
  which is what the Python program does with one thread. With more threads the Python program
  writes the same blocks of lines in the order in which its workers finish. (With more than one
  thread `vg giraffe` itself does not give its alignments in a fixed order, so two runs of
  either program have the same lines in another order.)
- **Compressed files** (`-compress Y`) hold the same text; gzip stores a time and a name, so the
  bytes are not the same in two runs of the Python program either.
- **The files of vg** (indexes, the alignment logs with their timings) are vg's. vg gets the
  same graphs and the same command lines from both programs, but two runs of vg itself do not
  always write the same bytes: a byte or two of the distance index now and then, and with
  several threads the order of the entries of the minimizer index (seen with vg 1.59.0).
- **The standard error** is methylGrapherC's own: messages instead of Python tracebacks, a
  warning when a `vg` command ends with a status other than 0, and the progress of MethylCall.

Four things depend on the version of Python that runs methylGrapher, and `-python_version`
says which one to follow (`docs/BEHAVIOUR.md`, "Where the version of Python matters"):

- `sum()` of floats became more accurate in Python 3.12, and the last digit of a genotype
  likelihood can differ between files written by Python 3.11 and 3.12.
- `int()` refuses numbers of more than 4300 digits from 3.11 on (and in the late releases of
  3.7 to 3.10). This is only about what happens with absurd numbers, in an option or in a
  file.
- The report of PrepareGenome. The Python program keeps `<prefix>.prepare.genome.report.txt`
  open while the shell appends the output of `vg autoindex` to the same file, so its own lines
  overwrite the start of what vg wrote. Which bytes survive depends on Python's file buffers:
  their rules changed in 3.8.9 and 3.9.3, in 3.11.10 and 3.12.5, in 3.13 and in 3.14, and their
  size comes from the block size of the file system. methylGrapherC writes the file through the
  same buffers; the first lines, which ConversionRate reads, are the same in every version.
- The exit status when the standard output cannot be written (a full disk, a pipe that was
  closed). Python ends with status 120 if the text that it printed was still in its buffer,
  and the rule and the size of that buffer changed in 3.13 and in 3.14.

## Limits

methylGrapherC declines (exit status 3) what it does not reproduce exactly:

- MethylCall, as mgcall: segment names that are not plain numbers, or very sparse ids;
  alignment records that vg does not write (fewer than 13 fields, no `AS:i:` tag, a strand other
  than `+`, characters outside printable ASCII, and similar); text in the GFA that is not valid
  UTF-8; input or result files that are pipes or devices, or an input file that holds more data
  than its size says; temporary files of an interrupted run of the Python program
  (`gcall.*.tmp`) in the work directory when genotyping is off; a work directory in which no
  file can be created. `METHYLGRAPHERC_SURVEY=1` lists every alignment record that is declined
  instead of stopping at the first.
- a number that is written with digits outside ASCII (Python reads those too), on the command
  line, in `config.ini`, or in a file; a number of more than 18 digits in a file, or as the
  number of threads
- segment sequences with characters outside ASCII (PrepareGenome); more than 2^32 - 3 links,
  segments or other names in one input
- reads in a `.gz` file whose text is not UTF-8 or whose compressed data is damaged: the Python
  program converts part of the reads and goes on, and how many depends on its version. Also a
  gzip header with a header checksum or with flags that are not defined
- a conversion rate from counts beyond 2^53
- a command name written with characters outside ASCII; a `vg_path` in `config.ini` with a NUL
  character

Names of files are taken as they are; where the Python program prints or stores one (the report
of PrepareGenome, the alignment logs), a UTF-8 locale is assumed.

## Differences on purpose

Where the Python program hangs, loses its result without saying so, or depends on something
outside the input, methylGrapherC stops with a message (exit status 1) or simply goes on:

- A missing or unreadable input file of MethylCall is an error. The Python program writes an
  empty table or waits forever.
- `alignment.gaf` cannot be created, a temporary alignment file is missing or cannot be read,
  one of its lines is not an alignment as Align writes it, or none of several alignments of a
  read end has a mapping quality and a score of -1 or more (vg does not write such numbers):
  an error. In the Python program a worker process ends there, and the program waits forever,
  or it ends with status 0 and without `alignment.gaf`.
- `-t` below 1 for Align or `mergegaf` is an error (the Python program waits forever); for
  MethylCall `-t` must be between 1 and 65536. Align and `mergegaf` put the temporary files
  together with at most 1000 threads, whatever `-t` says.
- Text files are read and written as UTF-8 whatever the locale; the Python program uses the
  encoding of the locale.
- More than 64 KiB of output from `vg version`, or on the standard error of `vg autoindex`: the
  Python program waits forever (a full pipe that nobody reads); methylGrapherC reads it.
- The Python program sleeps for 5 seconds at the end of Align; methylGrapherC does not.
- With Python 3.14 the Python program's Align, `mergegaf`, MethylCall and Main fail when they
  start their worker processes (the new default way of starting processes does not go together
  with how `main.py` handles its arguments). methylGrapherC does what the Python program does
  under 3.13 and earlier, and under 3.14 when it is made to start its processes the old way.
- An argument with bytes that are written like UTF-8 for a number above U+10FFFF: the Python
  interpreters up to 3.8.8 and from 3.9.0 to 3.9.2 end with a fatal error before they read the
  program. methylGrapherC reads such an argument as the later releases do.
- `-engine` and `-tmp_dir` of the unpublished fast-engine branch: `-engine` is ignored like any
  option that methylGrapher 0.3.0pre does not know, `-tmp_dir` is described above.

`docs/BEHAVIOUR.md` has the full list, and the behaviour of the Python program that is
reproduced although it looks like a mistake.

## Layout

    methylGrapherC/
    ├── Makefile                  how the program is built, checked and installed
    ├── README.md
    ├── LICENSE.txt
    ├── config.ini                methylGrapher's config.ini (the program reads the one beside it)
    ├── src/                      the program
    ├── docs/
    │   └── BEHAVIOUR.md          each part of the Python program and the C code that replaces it;
    │                             what is reproduced on purpose; all differences
    ├── tests/                    comparisons with the Python program, see tests/README.md
    │   ├── unit/                 single source files against Python (make check)
    │   ├── stdout/               the exit status when the standard output cannot be written
    │   ├── difftest/             whole runs of every command on made-up inputs
    │   ├── methylcall/           MethylCall on random and on hand-made inputs
    │   └── toy/                  the toy example of methylGrapher, with the real vg
    └── tools/
        └── make_help_text.py     makes src/help_text.inc from utility.py

`make` adds `build/` (the object files, and the small programs of `make check`) and the program
itself, `./methylGrapherC`.

Each part of the program is one `.c` file in `src/` with its header beside it. `main.c` has no
header; it takes the commands through `commands.h`, and the help text from `help_text.inc`,
which `tools/make_help_text.py` writes. The headers are the program's own (there is no library
to be used from elsewhere), so there is no `include/`.

| file | what it is |
|---|---|
| `src/main.c` | the command line as `main.py` reads it, and what each command starts |
| `src/config.c` | `config.ini` |
| `src/prepare.c` | PrepareGenome: the sequence of steps and the report |
| `src/gfaprep.c` | the lambda genome added, the converted graphs, the table of SNV segments |
| `src/cpgtable.c` | the list of all CpGs of the graph (`<prefix>.cpg.tsv`) |
| `src/align.c` | Align: `vg giraffe`, the temporary files, `alignment.gaf` |
| `src/fastq.c` | the conversion of the reads |
| `src/methylcall.c` | MethylCall: the sequence of steps and `report.txt` |
| `src/kernel.c` | reading the graph and the alignments, methylation calls, genotype pile-up, `graph.methyl` |
| `src/genotype.c` | the final genotype decision and `genotype.info.txt` |
| `src/cgval.c` | the CpG validation step (with `-cg_only Y -genotyping_cytosine Y`) |
| `src/replacement.c` | the node replacement table through a full JSON reader |
| `src/workdir.c` | checks on the files around MethylCall, left-over temporary files |
| `src/convrate.c` | ConversionRate |
| `src/mergecpg.c` | MergeCpG |
| `src/sysexec.c` | commands run through the shell, `vg_check` |
| `src/pynum.c` | numbers as Python computes and prints them: `str(float)`, `sum()`, `int()`, the quality table |
| `src/pytext.c` | strings as Python handles them: `strip()`, `split()`, a dict that keeps its order |
| `src/pyio.c` | text files read and written as Python does: UTF-8, universal newlines, gzip |
| `src/pyout.c` | a file written through Python's two buffers (the report of PrepareGenome) |
| `src/util.c` | messages, exits, the standard output |

`kernel.c`, `genotype.c` and `cgval.c` are those of mgcall (`kernel.c` is `src/fastcall.c` of
methylGrapher's own compiled engine with its interface moved to `kernel.h`); a change to the
calling logic belongs in all of them.

## Tests

All tests compare with Python, all but the first with the Python program itself;
`tests/README.md` describes them.

    make check                                                          # numbers, JSON, config.ini, file buffers against the running Python
    python3 tests/difftest/make_cases.py <cases_dir>                    # about 4500 cases: command line, PrepareGenome, Align, mergegaf, MergeCpG, ConversionRate
    PYSRC=<methylGrapher/src> tests/difftest/run_cases.sh <cases_dir> <work_dir>
    python3 tests/difftest/make_cases.py --scale <cases_dir>            # 30 large cases instead (1.6 GB), run in the same way
    tests/difftest/scale_threads.sh <cases_dir> <work_dir> 8            # after run_cases.sh: methylGrapherC with 8 threads against itself with one
    python3 tests/methylcall/compare_with_python.py ./methylGrapherC <methylGrapher/src>   # MethylCall on random inputs; three more suites beside it
    TOY_DATA=<dir> PYSRC=<methylGrapher/src> tests/toy/run_variants.sh <out_dir> - trim=Y compress=Y main=1   # the toy example, with vg
    TOY_DATA=<dir> PYSRC=<methylGrapher/src> tests/toy/threads_check.sh <out_dir> 4     # the toy example with several threads
    python3 tests/stdout/stdout_unwritable.py ./methylGrapherC <methylGrapher/src>   # exit statuses when the output cannot be written
