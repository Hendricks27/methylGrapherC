# What methylGrapherC reproduces, and where

Notes for anyone reading or reviewing the C code against the Python code of methylGrapher
0.3.0pre (commit `c7adcad`): `main.py`, `utility.py`, `gfa.py`, `alignments.py` and `mcall.py`.
The README says what the program is for and how it is used. This file says how closely it
follows the Python program, which habits of the Python program it keeps on purpose, and where
it differs.

## The claim

For input that the Python program processes, a command of methylGrapherC does one of three
things:

- it leaves the same files with the same bytes, prints the same text on the standard output and
  ends with the same exit status as the Python program;
- it declines (exit status 3), because the input is outside what it reproduces exactly;
- it stops with an error (exit status 1).

The first includes the runs in which the Python program fails: where it ends with an exception
or a message in the middle of a command, methylGrapherC stops at the same step with status 1,
and the files written until then are the same. In a few places the Python program does not end
at all, or ends without its result and without saying so; there methylGrapherC stops with an
error as well, or goes on. These places are listed under "Differences".

"The same" is meant byte for byte, with these exceptions:

- **MethylCall**: `graph.methyl` and `genotype.info.txt` hold the lines that the Python program
  writes when it runs with **one** worker (`-t 1`). methylGrapherC writes them sorted by segment
  and position; the order of the Python program is arbitrary. A decline comes before anything
  is written or removed.
- **Align and `mergegaf`**: `alignment.gaf` holds its lines in the order of the 1000 temporary
  files, which is the order of the Python program with one worker.
- Compressed files hold the same text; their bytes differ between two runs of the Python
  program too, because gzip stores a time and a name.
- What `vg` writes is vg's: its indexes, and what it says in the report and in the logs. Both
  programs give vg the same files and the same command lines, but vg 1.59.0 does not write the
  same bytes in every run: now and then a byte or two of the distance index differs, and with
  several threads the entries of the minimizer index and the alignments come in another order.
- The standard error is methylGrapherC's own (messages, warnings, the progress of MethylCall).
- Where the releases of Python differ, the one named with `-python_version` is followed
  ("Where the version of Python matters").

Why one worker. In MethylCall with more workers, the Python program reads the genotype evidence
of a site back in an order that depends on which worker happened to take which batch. Ties
between equally frequent bases and the last digits of the likelihood products then change from
run to run. With one worker the order is the order of `alignment.gaf`; that is what
methylGrapherC reproduces, with any number of threads. In Align, each worker of the Python
program puts the alignments of one temporary file together and hands the text to a writer
process, which writes the texts as they arrive. With one worker they arrive in the order of the
files, and methylGrapherC writes them in that order with any number of threads. (Which reads
are in a temporary file is fixed by a number in the read name; their order inside the file is
the order in which `vg giraffe` writes them, which is not fixed when vg runs with several
threads.)

## Python function to C function

| Python | C |
|---|---|
| `main.py`: `config.ini`, arguments, defaults, asserts, what each command starts | `main.c` (`main`) |
| `utility.ConfigParser` (`find`, `parse`, `get`) and the lines of `main.py` around it | `config.c`: `config_read`, `config_threads` |
| `utility.parse_bool` and the `sys.exit` around it | `main.c`: `parse_bool` |
| `int()` of an option, of a field of a file, of the number in a read name | `pynum.c`: `py_parse_int`; `pytext.c`: `py_int_field` |
| `utility.HelpDocument.help_text` | `src/help_text.inc`, made from `utility.py` by `tools/make_help_text.py` |
| the lines that `alignments.py` runs when it is imported (limit of open files) | `main.c`: `limit_open_files` |
| `print()`, and what the interpreter does with the standard output when it ends | `util.c`: `out_write`, `out_printf`; `main.c`: `finish_standard_output` |
| `utility.SystemExecute` (`subprocess.Popen(cmd, shell=True)`) | `sysexec.c`: `command_start`, `command_collect`, `command_wait` |
| `utility.vg_binary_check` | `sysexec.c`: `vg_binary_check` |
| PrepareGenome in `main.py`: the sequence of steps, the report | `prepare.c`: `prepare_genome`; the report file through `pyout.c` |
| `gfa.add_lambda_genome_to_gfa` | `gfaprep.c`: `gfa_add_lambda` |
| `utility.gfa_converter` (the converted graphs without `-trim`) | `gfaprep.c`: `gfa_convert` |
| `GraphicalFragmentAssemblyMemory.parse` | `gfaprep.c`: `gfa_memory_parse` |
| `get_replacement_SNV` | `gfaprep.c`: `gfa_memory_replacement` |
| `write_converted` (the converted graphs with `-trim`) | `gfaprep.c`: `gfa_memory_write_converted`, `walk_node` |
| `json.dump(replacement_ndoes, ..., indent=4)` | `gfaprep.c`: `gfa_replacement_json`; `pytext.c`: `json_add_string` |
| `utility.GFASimple.parse` | `cpgtable.c`: `simple_parse` |
| `utility.get_all_cpg_from_graph` | `cpgtable.c`: `graph_cpg_table` |
| `utility.fastq_converter`, `fastq_converter_worker_function` | `fastq.c`: `fastq_converter`, `convert_worker` |
| `alignments.alignment` | `align.c`: `alignment`, `distribute_alignments` |
| `alignments.tmp_gaf_processing` | `align.c`: `tmp_gaf_processing`; for the `mcall.alignment_path_parse` in it `path_segments`, `have_shared_segment` |
| `alignment_merge_main`, its workers and its writer | `align.c`: `alignment_merge_main`, `merge_worker`, `merge_one` |
| `alignment_clenup` | `align.c`: `alignment_clenup` |
| `alignment_main`; the `mergegaf` lines of `main.py` | `align.c`: `alignment_main`, `alignment_merge_command` |
| `utility.estimate_conversion_rate`, `estimate_conversion_rate_print` | `convrate.c`: `conversion_rate_print` |
| `utility.graph_methyl_cytosine_reader` | `mergecpg.c`: `read_cytosines` |
| `utility.merge_graph_cytosines` | `mergecpg.c`: `merge_graph_cytosines`, `read_genotyped` |
| the MergeCpG lines of `main.py` | `mergecpg.c`: `merge_cpg` |
| text files: `open(path)`, `gzip.open(path, "rt")`, `for l in f` | `pyio.c`: `lr_open`, `lr_next` |
| `open(path, "w")`, `gzip.open(path, "wt")`, `f.write()` | `pyio.c`: `tw_open`, `tw_write`, `tw_close` |
| `str.strip`, `str.split`, `dict` and `set` with names as keys | `util.c`: `py_strip`; `pytext.c`: `split_tabs`, `split_blank`, `strtab_*` |
| `mcall.mcall_main`: the sequence of steps; the report | `methylcall.c`: `methylcall_main` |
| `gfa.load_segment_sequences` | `kernel.c`: `mg_load_gfa`, `gfa_chunk` |
| text mode of `open()` on the GFA (decoding, universal newlines) | `kernel.c`: `text_ok`, `utf8_step`, the checks in `lr_skip_line` and `gfa_chunk` |
| reading the replacement JSON in `alignment_parse_worker` | `kernel.c`: `mg_load_replacements` for the usual layout, otherwise `replacement.c` |
| `alignment_parse` (lines, read groups, counters) | `kernel.c`: `map_chunk`, `seek_group_start` |
| `get_best_alignment_from_same_read_pair` (AS/mp tags, filters, integer columns) | `kernel.c`: first half of `process_line` |
| `alignment_path_parse` and the node replacement | `kernel.c`: path loop in `process_line` |
| `_decode_methylation_tags` | `kernel.c`: tag loop at the end of `process_line` |
| `cs_tag_parse` | `kernel.c`: first part of `process_alignment` |
| `alignment_to_methylation` (slices, gap reconstruction, calls) | `kernel.c`: rest of `process_alignment` |
| the per-read-pair `set()`s | `kernel.c`: `sort_dedup` in `flush_group` |
| `alignment_to_methylation_worker` writing `mcall.*.tmp` / `gcall.*.tmp` | `kernel.c`: `flush_group`, `flush_chunk` (binary records) |
| `merge_methylation_func`, the lines of `graph.methyl` | `kernel.c`: `reduce_m_bucket`; the level's text from `pynum.c` (`py_float_repr`) |
| `merge_genotype_func` up to the two likelihood products | `kernel.c`: `reduce_g_bucket` |
| `merge_genotype_func` from `heterozygous_prob` on; the lines of `genotype.info.txt` | `genotype.c`, `pynum.c` (`py_heterozygous_prob`, `py_sum3`, `py_float_repr`) |
| `utility.phred_to_prob` | `pynum.c`: `py_phred_table` |
| skipping genotyped sites in `extraction_merge_and_cleanup_by_split` | `kernel.c`: the exclusion list in `reduce_m_bucket` |
| `cytosine_CG_validation` | `cgval.c` |
| what the workers do to `mcall.*.tmp` / `gcall.*.tmp` left by an earlier run | `workdir.c` |

Not ported: `longread.py` and `mainL.py` (methylGrapherL), `mgmp.py` and the multiprocessing
plumbing of the other modules (threads take its place), and the classes of `gfa.py` and
`utility.py` that no command of `main.py` uses.

## Behaviour of the Python code that is reproduced on purpose

A reader may be tempted to "fix" these. They are what the Python program does, and its files,
its output or its exit status depend on them.

### The command line and `config.ini`

- `config.ini` is read first, in every run, whatever the command. Three places are tried in
  turn: `./`, a directory literally named `~` in the current directory (the `~` is not
  expanded), and the directory of the program (of `utility.py` there, of the executable here).
  Each place is joined with the path found so far, and a path that exists becomes the path
  found so far. So a file beside the program is read rather than one in the current directory,
  and a file `./~/config.ini` rather than either, because the last path tried is then
  `<program directory>/~/config.ini`.
- The parser: lines are stripped; empty lines and lines that start with `#` are skipped; a line
  that starts with `[` begins a block, named by the line without its first and its last
  character, and a block that is named again starts empty; any other line is cut at `=` into a
  key and a value, both stripped; a line without `=` sets the key of the last `key = value`
  line to nothing. `main.py` asks for `vg_path` and `thread` of the block `default`. If the
  parser fails anywhere (no file, text that is not UTF-8, a line with two `=`, an entry before
  the first block), both keep their defaults, `vg` and 1. If the file is read to its end and
  has no `vg_path`, the path of vg is the word `None`. A `thread` that `int()` does not take
  is 1.
- Without an argument: `No command specified. Use 'help' for more information.` and the help
  text, status 0. The first argument is the command, in any mix of upper and lower case. One
  that is not known: `Unknown command: <command>` (in lower case) on the standard output,
  status 1.
- The rest are `-name value` pairs. The name is the argument without its first `-` (so `--x`
  sets the name `-x`), the value is the next argument whatever it looks like, and the last
  value given for a name is the one that counts. A name at the end without a value:
  `<argument> requires a value` on the standard error, status 1. An argument where a name is
  expected that does not start with `-`: `Unknown argument: <argument>`, three line ends, the
  help text, status 1. Names that the program does not know are ignored, as are options that
  the command does not use.
- All options are read and checked before the command is looked at, in the order of `main.py`:
  the six yes/no options (`discard_multimapped`, `cg_only`, `genotyping_cytosine`, `compress`,
  `directional`, `trim`), then `thread`, `t`, `minimum_identity`, `minimum_mapq`, `batch_size`
  through `int()`, then the two asserts that the thresholds are not negative. The first one
  that fails ends the run with status 1, whatever the command: `help -cg_only maybe` and
  `help -minimum_mapq -1` fail.
- `-t` wins over `-thread`, and both win over `config.ini`. `-batch_size` is read and handed
  on; it only sets how the Python program passes work between its processes.
- A yes/no value is stripped and lower-cased, then one of `true`, `t`, `yes`, `y`, `1` or
  `false`, `f`, `no`, `n`, `0`. Anything else:
  `-<option>: Expected Y/N, yes/no, true/false, or 1/0, got '<value>'` on the standard error
  (the value as Python's `repr()` writes it), status 1.
- What a command needs: PrepareGenome `-gfa` and `-prefix` (KeyError without them); Align and
  Main `-fq1` and `-index_prefix`; MethylCall, ConversionRate and MergeCpG `-index_prefix`
  (AssertionError). `-work_dir` is `./` when it is not given.
- `Main` does not pass the path of vg on: Align inside `Main` runs `vg` from the `PATH`,
  whatever `-vg_path` and `config.ini` say.
- `-compress` has no effect in PrepareGenome. `-trim` is read although the help text does not
  list it.
- `vg_check` prints what `vg version` gave and one empty line; status 0 if a version was found,
  else 1. `mergegaf` is the last part of Align alone (see there).
- `alignments.py` sets the limit of open files (the soft limit) to 1500 when it is imported,
  which is at the start of every run, and it wants the hard limit above 1500 (AssertionError;
  an unlimited hard limit fails too, because Python sees it as -1). vg is started with that
  limit, and so is every other command.
- Paths are put together as the Python program puts them together: the work directory, a `/`
  and the name in most places; `os.path.join` for `alignment.gaf` and the temporary files it
  is made from, and for `graph.methyl` and `genotype.info.txt` where MethylCall writes them
  (the two ways differ for an empty `-work_dir`); the files of the index by adding to the
  prefix. Commands for the shell are made by putting the paths into the text of the command
  as they are: a blank or a shell character in `-vg_path`, `-prefix`, `-index_prefix`,
  `-work_dir` or the name of a read file is read by the shell.

### PrepareGenome

The steps, in the order of `main.py`. A run that fails at a step leaves what the steps before
it wrote.

1. `<prefix>.prepare.genome.report.txt` is opened for writing. It stays open until the end.
2. `vg version` is run, and its text goes to the report: `Checking vg binary @ <vg_path>`, what
   vg printed, then `Success: vg binary seems to be fine` or `Error: Cannot find vg version`.
   The check is a search for `vg version v` with at least two more characters behind it on the
   same line, anywhere in that text, its first line included. Its result is not used: without
   a working vg the graphs are converted all the same, `vg autoindex` fails twice, and the
   command ends with status 0.
3. `<prefix>.wl.gfa`, the graph with the lambda genome, is written by
   `add_lambda_genome_to_gfa`.
   - The graph is read as plain text whatever its name: a compressed graph ends the run here
     (UnicodeDecodeError). A graph that is the same file as `<prefix>.wl.gfa` ends it too
     (ValueError).
   - Without `-lp` the lines are copied (every line end becomes `\n`), and the report gets
     `NO lambda phage genome provided. ` and `NOT able to estimate conversion rate.` on two
     lines, the second without a line end.
   - With `-lp`, every line that starts with `S` has to have at least three fields, and the
     second, the name of the segment, has to be a whole number as `int()` reads it (ValueError
     otherwise). The lambda segment gets the largest of these numbers plus 1, or 1 if none is
     above 0. Its sequence is every line of the FASTA file that does not start with `>`,
     stripped and joined, as it is written there (several records become one sequence, lower
     case stays). After the last line of the graph come two lines with tabs between the
     fields, `S <id> <sequence>` and `W LambdaPhage 0 lambdaphagegenome 0 <length> ><id>`; if
     the last line of the graph has no line end, the first of them continues it. The report
     gets `Insert lambda phage genome into genome graph as segment: <id>`.
4. Without `-trim Y`, `gfa_converter` writes `<prefix>.wl.C2T.gfa` and `<prefix>.wl.G2A.gfa` from
   `<prefix>.wl.gfa`: every line is stripped (blanks and tabs at its two ends are gone) and
   written back; in a line whose first field is `S` the sequence is put in upper case first,
   and then every `C` becomes `T` (or every `G` an `A`). An `S` line with fewer than three
   fields ends the run (IndexError).
5. `<prefix>.wl.gfa` is read into memory (`GraphicalFragmentAssemblyMemory.parse`). Only lines
   whose first field is `H`, `S` or `L`, with nothing in front of it, count. Of several `H`
   lines the last is kept. The tags of a segment are dropped. A segment that is defined again
   keeps its place in the order and starts anew, without its links and without its count of
   parents. The overlap of a link has to be `*` or `0M` (`NotBluntEndLink` otherwise), and a
   link has to come after the `S` lines of both of its segments (KeyError otherwise). An `S`
   line with fewer than three fields or an `L` line with fewer than six ends the run
   (ValueError).
6. With `-trim Y`, `write_converted` writes the two converted graphs from memory instead:
   - one `H` line, always: `H`, a tab, and the fields of the header that was read (nothing if
     there was none);
   - every segment that is not replaced (see 7), in the order in which the segments were
     first defined: `S`, the name, the sequence with every `C` replaced by `T` (or `G` by `A`;
     **not** put in upper case, unlike step 4), and an empty field, so the line ends with a
     tab;
   - after each segment its links to segments that are not replaced, with six fields; the
     two orientations are the first two characters of the two orientation fields joined
     (IndexError if they have fewer than two characters together);
   - then the lines of `<prefix>.wl.gfa` whose first character is `W`, stripped, with the walk
     (the seventh field) rewritten: a `>` or `<` begins a step; the step before it is kept only
     if it has a sign and a name; the last step is kept whatever it has; a name that is
     replaced is exchanged for the name that replaces it; a `W` line with fewer than seven
     fields ends the run (IndexError);
   - nothing else. `P` lines and all other lines are not in the converted graphs.
7. The table of SNV segments (`get_replacement_SNV`), for C/T and for G/A. For every segment
   with at least two links to children: the children that have exactly one parent link and
   exactly one link of their own, and whose sequence is found in `CT` (in `GA`) as a piece of
   it: `C`, `T`, `CT` or an empty sequence. The orientation of the link to the child is not
   looked at. There have to be exactly two such children. If the sequence of one is `C` and of
   the other `T`, the own links of both have the orientations `++`, and both lead to the same
   segment, the `T` segment is replaced by the `C` segment (for G/A: the `A` segment by the
   `G` segment). The table is made with and without `-trim Y` and written to
   `<prefix>.wl.node.replacement.json` as `json.dump(..., indent=4)` writes it: the two tables
   `CT` and `GA`, the entries in the order in which they were found, characters outside ASCII
   as `\u` escapes.
8. `vg autoindex` once for each converted graph, through the shell:
   `<vg_path> autoindex -g <graph> -p <graph without its last 4 characters> -w giraffe -t <threads> >> <report> 2>&1`.
   The exit status is not looked at.
9. `<prefix>.cpg.tsv`, the list of all CpGs, is made from the graph given with `-gfa`, not from
   `<prefix>.wl.gfa`: the lambda genome is not in it. (`GFASimple.parse` would read this graph
   through gzip if its name ended in `.gz`; step 3 has read the same file as plain text, so no
   graph of that name gets through both.)
   - Lines whose first field is `S` or `L`, with nothing in front of it. Sequences are put in
     upper case. A segment that is defined again keeps its place in the order and takes the
     new sequence. From one segment to another one link counts: the last one read, at the
     place of the first. An `S` line with fewer than three fields or an `L` line with fewer
     than five ends the run (ValueError).
   - A segment with a tag `SN:Z:GRCh38.<chromosome>` is a reference segment; its offset is the
     tag `SO:i:`, read with `int()` on every segment that has one (ValueError if it is not a
     whole number). Both are stored only for a segment with more than two tags; a reference
     segment with a CpG and fewer tags ends the run (KeyError), one without an offset too
     (TypeError).
   - Inside a segment: `C<n>`, segment, position of the C, segment, position of the G, and
     `Other` or `hg38(<chromosome>:<offset + position>)`, for every `CG` in the sequence.
   - Across a link: the last base of the first segment and the first base of the second. For
     a segment that the link takes in reverse (`-`), it is the complement of the base at the
     other end, and the link is skipped when that base is not one of `ACGT`. If the two give
     `CG`: `E<n>`, the two segments with the two positions, and `SV` (neither is a reference
     segment), `SNV` (one is) or `hg38(<chromosome>:<the smaller of the two positions>)`
     (both; they have to be on the same chromosome, AssertionError otherwise). An empty
     sequence at a link ends the run (IndexError), a link to a segment that is not in the
     graph too (KeyError).
   - `C` and `E` lines are numbered apart, each from 0.
10. The report is closed.

The report. The Python program writes its own lines through a file object that it holds from
step 1 to step 10, at its own place in the file, which starts at 0. `vg autoindex` is told by
the shell to add to the end of the same file as it is at that moment. In a usual run nothing
of the Python program's text has reached the file when vg starts, so the output of vg begins
at the first byte, and the Python program's lines, written when the file is closed, replace
the first bytes of it. The lines that ConversionRate looks for are therefore at the start of
the file, and what follows them is the rest of what vg wrote, beginning in the middle of a
line. When the text of step 2 or the lambda line is longer than a buffer of Python, a part of
it is written earlier, and vg's text lands behind it. methylGrapherC writes the file through
the same two buffers (`pyout.c`), so the bytes of the file are the same; the sizes of the
buffers and the rules by which they are emptied are under "Where the version of Python
matters".

### Align and `mergegaf`

1. The reads are converted (`fastq_converter`), one worker for each file and conversion: with
   `-directional Y` read 1 is converted C to T and read 2 G to A; with `N` both files are
   converted both ways. The files are `<work_dir>/<C2T|G2A>.R<1|2>.fastq`, with `.gz` when
   `-compress Y`. An input file is read through gzip when its name ends in `.gz`, `.gzip`,
   `.GZ` or `.GZIP`.
   - A read is four lines, each stripped. The first has to start with `@`, the third has to be
     `+` after stripping (AssertionError in the worker). A file that ends in the middle of a
     read gives a last read with what was there.
   - The new name is `<name up to the first space>_<C2T|G2A>_<n>_<sequence as it was read>`.
     `<n>` is the number of the read in the file, counted from 1, modulo 1000; but for the
     last read of a file it is always 1. Only upper-case `C` (or `G`) is converted.
   - How a worker ended is not looked at. When all are done, the numbers of reads that the
     workers counted have to be one and the same number (AssertionError if they differ, and if
     no worker counted any). A worker that failed has counted nothing; one whose file is empty
     fails at its end, after it has written a read without name and sequence. `report.txt` in
     the work directory, which is opened before the workers
     start, gets that number added to its end: `Total reads for R1: <n>`, and with `-fq2` also
     `Total reads for R2: <n>` (the same number) and an empty line.
2. The 1000 files `<work_dir>/alignment.<n>.gaf` are created, and `vg giraffe` is run for each
   reference (`C2T`, `G2A`) and each pair of differently converted read files: twice with
   `-directional Y`, four times with `N`. Each run prints
   `Aligning R1(<conversion>) & R2(<conversion>) on reference(<conversion>)`, in a single-end
   run too.
   - The index files have to be there (AssertionError otherwise): `<index_prefix>.wl.<ref>.dist`,
     `.giraffe.gbz`, and `.min` (as vg up to 1.62 writes it) or `.shortread.withzip.min` with
     `.shortread.zipcodes` (as later ones do); `.min` is the one used when both are there.
   - The command is
     `<vg_path> giraffe -p -t <threads> -o gaf -M 2 --named-coordinates -Z <gbz> -d <dist> -m <min> [-z <zipcodes>] -f <read 1> [-f <read 2>]`;
     the second read file is given when `-fq2` was and the converted file exists.
   - `<work_dir>/alignment.Ref_<ref>.R1_<conversion>.R2_<conversion>.log` gets `Command used: `,
     the command and an empty line, and then what vg writes on its standard error.
   - Every line that vg prints is stripped and cut at tabs. It is dropped when one of the
     fields 3, 4 and 7 to 12 is `*` (a read that was not aligned); a line too short for that
     check ends the run (IndexError). Otherwise it goes, as it came, to the file
     `<work_dir>/alignment.<n>.gaf`, where `<n>` is the number in the read name: the name is
     cut at its last three `_`, and the number is the part before the last. A name without
     it, or with a number outside 0 to 999, ends the run (IndexError, ValueError, KeyError).
   - The exit status of vg is not looked at.
3. The 1000 files are put together in `<work_dir>/alignment.gaf` (`alignment_merge_main`,
   `tmp_gaf_processing`). For each file:
   - A line is stripped and cut at tabs. The read name loses its last three parts (conversion,
     number, original sequence). A field that starts with `fn:Z:` makes the line an alignment
     of read 1, one that starts with `fp:Z:` of read 2 (both in one line: AssertionError in the
     worker); the last such field of the line is removed. Three tags are added at the end:
     `ri:i:1` or `ri:i:2`, `os:Z:<original sequence>`, `rc:Z:<CT|GA>` (the first and the third
     character of the conversion). A line with neither field, which is every line of a
     single-end run, is `ri:i:2`.
   - The alignments of one read end (same name, same `ri`) are reduced to one, in the order in
     which the names first appear in the file, read 1 before read 2. A single one is written
     as it is. Of several, those with the highest mapping quality (field 12 of the new line)
     are kept; if these are not all the same line, those of them with the highest `AS:i:`; if
     there is still more than one, the first of them is written, and it gets the tag `mp:i:1`
     at its end unless all of them share a segment of their paths.
   - Both searches for the highest value start at -1. A mapping quality below -1 is never the
     highest, nor is a score below -1, and an alignment without `AS:i:` has no score. When
     that leaves none of the several alignments (vg does not write such numbers), the worker
     ends with an IndexError.
4. Align waits 5 seconds here (methylGrapherC does not), and then removes the converted read
   files and the 1000 files. `mergegaf` is steps 3 and 4 without the wait, on whatever
   `alignment.<n>.gaf` files are in the work directory; all 1000 have to be there.

### MethylCall

This part is the code of mgcall, and so is this list.

1. **cs tag** (`cs_tag_parse`): the string is cut before every `+ - : *` (except at position 0).
   A first token starting with `+` is removed and its length added to the query start. A last
   token starting with `-` is removed and its length subtracted from the query end. `:n` adds n,
   `*..` adds 1, `-..` is a deletion at the current reference offset, `+..` an insertion there.
   A token that starts with none of these is ignored.
2. **Slices follow Python**: start and end are clamped to the string length, and a negative end
   counts from the end of the string.
3. **Gap reconstruction** is the literal sequence of string operations: a deletion inserts
   spaces, an insertion removes bases, both with clamping. A trailing insertion therefore also
   "works" when the bases are not inside the query interval.
4. An alignment is silently skipped when the reconstructed read, the qualities and the path
   stretch do not all have the reference length, or when the cs, os or rc tag is missing.
5. **Context** (`CG`, `CHG`, `CHH`) is taken from the next bases on the read's own path; when
   the path ends before the context is known it is `U`.
6. Only upper-case `C`/`G` in the graph are looked at; the graph sequence is used as stored in
   `<index_prefix>.wl.gfa`. Reverse complement maps `ACGTN` only.
7. **Methylation calls**: C-type reads (`rc:Z:CT`) at path `C` with read base `C`/`T`; G-type
   reads at path `G` with read base `G`/`A`. **Genotype evidence**: the other read type at the
   same positions, any read base. On a reversed node the base is complemented and anything but
   `ACGTN` becomes `N`; on a forward node it is kept as it is.
8. Base quality below 20 is ignored for both. Gap positions are ignored.
9. The calls of one read group (consecutive records with the same name) form a **set**: the
   same call from both mates counts once, two different calls at one site count twice.
10. **Top two bases** of a site: by count, ties in the order of first appearance. Within one
    read group the order is by base, then quality character (the Python sorts the set).
11. The site is considered only if the converted base (`T` for `C`, `A` for `G`) is among the
    top two and their coverage is at least 3. All reads converted: `*` line with one base.
    Reference base not among the top two: `*` line with both. Otherwise the two likelihoods
    start at 1/3 and are multiplied read by read, first all reference-base reads, then all
    converted-base reads, each in input order. The kernel passes a site on only if the second
    product is larger than the first; dividing both by the same positive sum cannot reverse that
    comparison.
12. `heterozygous_prob(n, k)` is the binomial coefficient halved n times, as an integer (the
    remainder dropped) while it is even or above 1e40, then as a float. The three likelihoods
    are divided by `sum()` of them, and `sum()` of floats changed in Python 3.12 (see
    `-python_version`).
13. A site that appears in `genotype.info.txt` is left out of `graph.methyl` in every context.
    With `-cg_only Y -genotyping_cytosine Y` the CpG validation also removes the other cytosine
    of every CpG that has a removed one, following the order of `<index_prefix>.cpg.tsv`.
14. Counters: every record counts as aligned; a multi-mapped record is counted (and dropped)
    only with `-discard_multimapped Y`; then mapping quality, then match count decide "low
    confidence".
15. GFA: only lines starting with `S<tab>`; name and sequence are the 2nd and 3rd tab-separated
    fields; a later record with the same name replaces the earlier one.
16. Node replacement is applied once (not transitively) and only with `-genotyping_cytosine Y`.
17. Numbers are printed with `str()`: the shortest decimal that reads back as the same double,
    with an exponent below 1e-4.
18. The work directory: `mcall.<worker>.<split>.tmp` and (with genotyping)
    `gcall.<worker>.<split>.tmp` of an earlier run are overwritten by the workers and deleted by
    the merge step, so methylGrapherC deletes them; `genotype.info.txt` is opened for writing in
    every run and removed again when no site is reported.

### ConversionRate

- The lambda segment is the last word of the first line of
  `<index_prefix>.prepare.genome.report.txt` that starts with
  `Insert lambda phage genome into genome graph as segment: `. Without such a line the run ends
  with the exception that asks whether PrepareGenome was run with a spike-in genome.
- Of `<work_dir>/graph.methyl`, the lines whose first word is that segment are taken, cut at
  blanks of any kind (not only at tabs): the context is the fourth word, the count of
  unmethylated reads the fifth, the coverage the seventh, both read with `int()` (a line of
  the segment with fewer words, or with another kind of number there, ends the run). Lines
  with coverage 0 are skipped. The rate of a context is unmethylated reads over coverage; the
  overall rate is the same over all contexts, whatever they are called. Numbers below 0 are
  taken as they are, and a context whose coverages add up to 0 ends the run
  (ZeroDivisionError).
- Four lines are printed and an empty one: `Overall conversion rate: <rate * 100>` as
  `str()` writes a float, without `%`, then `CG context conversion rate: <rate * 100 with
  two decimals>%`, the same for `CHG` and for `CHH`. Where there is no coverage, of the
  segment or of a context, the line says `Not available`.

### MergeCpG

- `<work_dir>/graph.methyl` is read first and completely. Every line has to have exactly eight
  fields, and the counts in the sixth and the seventh have to be whole numbers, also on lines
  of another context (ValueError). Only `CG` lines are kept; of two lines for one position the
  later one counts.
- `<work_dir>/genotype.info.txt`, if it is there, gives the positions to leave out: its first
  two fields.
- For every line of `<index_prefix>.cpg.tsv`: skipped when one of its two cytosines is to be
  left out; otherwise the methylated counts and the coverages of the two are added (a cytosine
  without a line adds nothing); skipped when the coverage is 0; else the name of the CpG, the
  methylated count and the coverage go to `<work_dir>/graph.cpg.tsv`.
- Positions are compared as text, not as numbers: `7` and `07` are two positions.
- The command has no exit of its own in `main.py`; it runs on to the end of the script, which
  gives status 0. `graph.validated.CG.methyl` is named there and never written.

### Text, numbers and files

- Text files are read as Python's text mode reads them: as UTF-8, where a wrong byte ends the
  run when the block that holds it is read (which can be before the lines in front of it have
  been used); with `\n`, `\r\n` and a lone `\r` as line ends. Written lines end with `\n`.
- `strip()` and `split()` without an argument work on what Unicode calls white space, which
  includes the no-break space, the line and paragraph separators and the control characters
  28 to 31. `split("\t")` cuts at tabs only and keeps empty fields.
- `int()` takes blanks around the number, a sign, and single underscores between digits.
- A dictionary keeps the order in which its keys were first set, and a key that is set again
  keeps its place. The order of the lines of `<prefix>.cpg.tsv`, of the converted graphs with
  `-trim Y`, of the replacement table and of `alignment.gaf` inside one temporary file comes
  from that.
- A file is created, or emptied, at the moment the Python program opens it for writing, and
  gets its text when it is closed or a buffer is full. After a run that failed, the same files
  are there.
- A command is run by `/bin/sh -c`, with the two signals that Python ignores (`SIGPIPE`,
  `SIGXFSZ`) set back to their defaults, as `subprocess.Popen(cmd, shell=True)` does.
- What `print()` writes to a standard output that is not a terminal is kept until the program
  ends or starts its worker processes (`multiprocessing` writes it out before it starts one,
  and the run ends there with an OSError if that fails). If it cannot be written at the end (a
  pipe that nobody reads, a full disk), the exit status becomes 120 when the text was still in
  Python's buffer ("Where the version of Python matters"). methylGrapherC follows this for runs
  that print less than 8192 bytes; more is printed only by `vg_check` after a `vg version` of
  that length, and when a command or an argument of that length is not known.

## Where the version of Python matters

The Python program does not give the same result under every release of CPython. There are
six places where the releases differ. In the first four, methylGrapherC follows the release
that is named with `-python_version X.Y` or `X.Y.Z` (from 3.0 on): `X.Y` stands for the last
releases of that line, the default is 3.12, and a value that is not such a version ends the
run with status 1. The last two are not followed.

1. **`sum()` of floats.** Up to 3.11 the numbers are added one after the other. From 3.12 on a
   correction term is carried along (Neumaier's method), and the result is the correctly
   rounded sum more often. The three likelihoods of a genotype are divided by their `sum()`,
   so the last digit of a likelihood in `genotype.info.txt` can differ between the two
   (`pynum.c`: `py_sum3`).
2. **`int()` of a very long number.** 3.11 and the later releases of the older lines (3.10.7,
   3.9.14, 3.8.14 and 3.7.14 on) do not read a text of more than 4300 digits (ValueError); the
   releases before them do. It shows only with input that nobody writes:
   - Such a value of `-t`, `-thread`, `-minimum_identity`, `-minimum_mapq` or `-batch_size`
     ends the run with status 1 where the limit exists. Where it does not, it is a number
     like any other long one: a threshold from 10^18 on acts like 10^18, and a number of
     threads of more than 18 digits is declined by the commands that use it.
   - Such a `thread` entry in `config.ini` counts as 1 where the limit exists, like every
     entry that `int()` does not take. Where it does not, it is a number of threads of more
     than 18 digits.
   - Such a number in a file (the name of a segment with `-lp`, the offset of a segment, a
     mapping quality in a temporary alignment file, a count in `graph.methyl`) is not a
     number where the limit exists (ValueError). Where it does not, it is declined like
     every number of more than 18 digits.
3. **The report of PrepareGenome.** The Python program's own text reaches
   `<prefix>.prepare.genome.report.txt` through the two buffers of a Python file object, the
   text buffer (`io.TextIOWrapper`) and the byte buffer under it (`io.BufferedWriter`), while
   vg writes to the end of the same file ("The report" above). Which bytes of the file are
   whose depends on when the two buffers hand on what they hold, and that has changed several
   times:

   | buffer | releases | what `write()` does |
   |---|---|---|
   | text, 8192 bytes | up to 3.8.8; 3.9.0 to 3.9.2 | the new text is added; all of it is handed on when it is more than 8192 bytes |
   | | 3.8.9 on; 3.9.3 on; 3.10; 3.11.0 to 3.11.9; 3.12.0 to 3.12.4 | what is kept is handed on first when it would be more than 8192 bytes with the new text; the new text is added; all of it is handed on when it is 8192 bytes or more |
   | | 3.11.10 on; 3.12.5 on; 3.13 on | what is kept is handed on first when the new text alone is 8192 bytes or more; the new text is added; all of it is handed on when it is 8192 bytes or more |
   | bytes, N bytes | up to 3.12 | bytes that fit into the free part of the buffer are put there; otherwise the buffer is written to the file, and then the new bytes too if they are more than N, else they are kept |
   | | 3.13 on | the same, but N bytes or more are never kept |
   | N | up to 3.13 | the block size that the file system gives for the file (`st_blksize`): 4096 on ext4 and tmpfs, 512 KiB on BeeGFS |
   | | 3.14 on | the block size, but at least 128 KiB and at most 8 MiB |

   The Python program writes three kinds of text to the report: what the check of vg gave,
   with two line ends, in one piece; the text about the lambda genome, in one piece; and, line
   by line, what comes back through the pipes of the two `vg autoindex` commands, which is
   nothing as long as the shell sends the output of vg to the file. In a usual run that is a
   few hundred bytes, all of it is kept until the report is closed, and the releases do not
   differ. They can differ when `vg version` prints 8192 bytes or more, and when output comes
   back through the pipes because the shell reads the command in another way (a `;` in
   `-prefix` or in `-vg_path`, for example). `pyout.c` has both buffers with all of these
   rules, and `tests/unit/report_buffers.sh` compares them with a Python file object.
4. **A standard output that cannot be written.** `sys.stdout` is such a file object too. Text
   that was printed and is still kept when the script ends is handed to the byte buffer, and
   an error at that point is ignored. If the text stayed in the buffer (up to 3.12: when it is
   not larger than N; from 3.13 on: when it is smaller than N), the interpreter cannot write
   it when it ends either, and the exit status becomes 120, whatever it was going to be. Text
   that is larger is tried once and is lost, and the status stays. N is the one of the table,
   for what the standard output is: 4096 for a pipe or a device up to 3.13, 128 KiB from 3.14
   on. So `help > /dev/full` ends with status 0 under 3.12, where the help text (4400 bytes) is
   larger than the buffer, and with 120 under 3.14 (`main.c`: `finish_standard_output`).
5. **How worker processes are started.** Up to 3.13 `multiprocessing` starts a process as a
   copy of the running one (`fork`). From 3.14 on it asks a server process for it
   (`forkserver`), and that server first runs `main.py` again as a module. `main.py` has taken
   its arguments off `sys.argv` by then, down to an empty list, and the server needs the first
   entry: it ends with an IndexError, and the start of the first worker fails
   (ConnectionResetError, status 1). Under 3.14 the Python program therefore does not get as
   far as its work in Align, `mergegaf`, MethylCall and Main; the other commands are not
   affected. methylGrapherC does not follow that. With `-python_version 3.14` it does what the
   Python program does under 3.14 when it is told to start its processes the old way
   (`multiprocessing.set_start_method("fork")`).
6. **An argument that the interpreter cannot take.** In a UTF-8 locale, the interpreters up to
   3.8.8 and from 3.9.0 to 3.9.2 end before they read `main.py` when an argument of the
   command line holds bytes that are written like UTF-8 for a number above U+10FFFF
   (`f4 90 80 80`, for example): `Fatal Python error`, status 1, nothing on the standard
   output. This was corrected in 3.8.9 and 3.9.3 (bpo-35883); since then such bytes are taken
   one by one, like every byte that is not UTF-8. It was seen here with 3.8.8, 3.9.1 and
   3.9.2, and not with 3.8.10, 3.9.4 and the later releases that were tried. methylGrapherC
   does not follow that: it reads such an argument as the later releases do, whatever
   `-python_version` says.

## Differences

Everything in which a run of methylGrapherC is not a run of the Python program.

**The order of lines.** `graph.methyl` and `genotype.info.txt` are sorted by segment and
position, and `alignment.gaf` holds the texts of the temporary files in the order of the files
("The claim").

**Where the Python program does not end, or ends without its result.** methylGrapherC stops
with a message and status 1, or goes on:

| situation | the Python program | methylGrapherC |
|---|---|---|
| Align or `mergegaf` with `-t` below 1 | starts no workers, and the process that writes `alignment.gaf` waits forever for their end marks | error when the files are to be put together; `alignment.gaf` is there and empty, as it is while the Python program waits |
| Align or `mergegaf` with `-t` above 1000 | starts that many worker processes to put the files together, as far as the system lets it | uses at most 1000 threads for that, one for each file; `vg` is given the number as it is |
| a temporary file `alignment.<n>.gaf` is missing or cannot be read, a line of it is not what step 3 of Align expects, or none of several alignments of a read end has a mapping quality and a score of -1 or more (an exception in the worker) | the worker ends without its end mark, and the writer waits forever | error; `alignment.gaf` holds the texts of the files before that one |
| `alignment.gaf` cannot be created | the writer ends with the exception. With few alignments the workers end, and the program removes the temporary files and ends with status 0, without `alignment.gaf`. With more than a pipe holds, the workers wait forever | error when the files are to be put together; the temporary files stay |
| `vg version` prints more than 64 KiB (PrepareGenome, `vg_check`) | waits forever: it waits for the command to end before it reads what the command wrote | reads it |
| the command line of `vg autoindex` writes more than 64 KiB to its standard error past the redirection | waits forever: it reads the standard output to its end first | reads both |
| an input file of MethylCall is missing or cannot be read | writes an empty table, or waits forever | error |
| MethylCall with `-t` above 65536 | would start that many processes | error (`-t` below 1 is an error in both) |
| Python 3.14 (see above) | Align, `mergegaf`, MethylCall and Main fail when they start their workers | do their work |
| Python up to 3.8.8 or 3.9.0 to 3.9.2 in a UTF-8 locale, with an argument that holds bytes written like UTF-8 for a number above U+10FFFF (see above) | the interpreter ends with a fatal error before it reads the program | reads the argument as the later releases do |

**What is declined.** Input that the Python program takes and that methylGrapherC does not
follow ends the run with status 3 and a message that names it. MethylCall declines before it
writes or removes anything; another command says that the output of its step is incomplete.

- Every command: a command name with characters outside ASCII; a number in an option that is
  written with characters outside ASCII (`int()` of Python reads the digits and the blanks of
  every script).
- The commands that use threads (PrepareGenome, Align, `mergegaf`, MethylCall, Main): a number
  of threads of more than 18 digits, from the command line or from `config.ini`; a `thread`
  entry in `config.ini` with characters outside ASCII, unless `-t` or `-thread` is given.
- The commands that run the vg of `config.ini` (PrepareGenome, Align, `vg_check`): a `vg_path`
  entry with a NUL character, unless `-vg_path` is given.
- PrepareGenome: a segment sequence with characters outside ASCII; a segment name with `-lp`,
  or the offset of a segment (`SO:i:`), that is a number of more than 18 digits or is written
  with digits outside ASCII; a graph with more than 2^32 - 3 links or names, or with 2^31
  different pairs of orientation fields.
- Align: a compressed read file whose text is not UTF-8 or whose data is damaged (the Python
  program goes on with the reads that it converted before that, and how many these are
  depends on the release); a gzip header with a header checksum or with flags that are not
  defined (the `gzip` module of Python does not look at either); a number in a read name
  that is written with digits outside ASCII.
- Align and `mergegaf`, for a read end with several alignments: a mapping quality or an
  alignment score (`AS:i:`) of more than 18 digits or written with characters outside ASCII.
  Also a line with about 2^32 fields, or a temporary file with that many alignments.
- ConversionRate and MergeCpG: a count of more than 18 digits or written with digits outside
  ASCII. In ConversionRate also counts on the lambda segment that add up to more than 2^53
  (Python divides whole numbers of any size).
- MethylCall: what mgcall declines. The README lists it under "Limits".

**The rest.**

- The standard error is methylGrapherC's own: its messages in the place of the tracebacks of
  the Python program and of its worker processes; a warning when a command that it started
  ends with a status other than 0 or by a signal, and one when the conversion of a read file
  stopped and the run goes on (the Python program goes on in both cases, and says nothing);
  the progress of MethylCall.
- Align does not wait 5 seconds before it removes its temporary files.
- Two options are not methylGrapher's: `-tmp_dir` (where MethylCall keeps its temporary data)
  and `-python_version`. `-engine` of the unpublished fast-engine branch is ignored, like every
  option that methylGrapher 0.3.0pre does not know.
- While MethylCall runs, its temporary data is not in the files `mcall.*.tmp` and `gcall.*.tmp`
  of the Python program, and it is gone when the program ends, however it ends. After a run
  that came to its end the work directory holds the same files; a run that is stopped from
  outside leaves other files than a stopped run of the Python program, in every command.
- Text files are read and written as UTF-8. The Python program uses the encoding of the locale
  for them, which is UTF-8 on nearly every system; under another one the two programs read
  text outside ASCII differently. Where the Python program prints or stores the name of a
  file, a UTF-8 locale is assumed as well.
- Settings of the interpreter are not looked at: the asserts of the Python program always
  hold (as without `-O`), and the standard output is kept as described (as without `-u` and
  `PYTHONUNBUFFERED`).
- The text on the standard output is the same, but it can reach a terminal or a slow reader
  at other moments.

## Terms used in kernel.c

- **graph coordinate**: all segments are laid end to end in id order; coordinate = start of the
  segment + position. `seg_off[id]` is the start, `eff[id]` the id used after node replacement.
- **chunk**: a piece of `alignment.gaf` (up to 256 MB) that starts and ends between read groups.
  Chunks are numbered in file order; that number orders the genotype evidence.
- **bucket**: a range of 2^22 graph coordinates. Records are grouped by bucket so that each
  bucket can be aggregated in memory.
- **block**: the records of one chunk for one bucket. Record formats are described above
  `flush_group`.

## How it was checked

One build was checked: these sources, compiled by `make` with gcc 11.4.0 and `-O2` on Linux
x86-64 (glibc 2.35), against the Python program of commit `c7adcad`. `tests/README.md` says
what each test compares and how it is run; this is what the tests gave.

**The building blocks.** `make check` passes under Python 3.9.23, 3.10.12, 3.11.16, 3.12.14,
3.13.15 and 3.14.7.

**Whole runs on made-up inputs.** The 4491 usual cases of `tests/difftest`, under fifteen
releases of Python:

| Python | the same | declined | different |
|---|---|---|---|
| 3.9.23, 3.10.12, 3.10.21, 3.11.9, 3.11.16, 3.12.4, 3.12.12, 3.12.14, 3.13.15, 3.14.7 | 4388 | 103 | 0 |
| 3.8.8, 3.8.10, 3.9.1, 3.9.2, 3.9.4 | 4384 | 107 | 0 |

Not everything is compared in every case that counts as the same. In 94 of them the Python
program waits forever and was stopped; methylGrapherC ended with status 1, and the standard
output and the files other than `alignment.gaf` were the same. In 7 nothing is compared: the
Python program waits forever, or ends with status 0 and without its result, where
methylGrapherC goes on or stops with an error. Under 3.8.8, 3.9.1 and 3.9.2 nothing is compared
in 12 more, in which the interpreter ends before it reads the program. These are the situations
of the table under "Differences".

The four further declines of the second row are files with a number of 5000 digits, for
ConversionRate and MergeCpG. Those releases read such a number, and methylGrapherC declines one
of more than 18 digits; the later releases refuse a number of more than 4300 digits, and there
both programs stop with an error.

Python 3.14.7 was given the start method of the earlier releases (`tests/README.md`); with its
own, the Python program fails in Align, `mergegaf`, MethylCall and Main.

**Large inputs.** The 30 large cases (1.6 GB; the largest has 256 MB of input), under 3.10.12
and 3.12.14: 30 the same, none declined.

**Several threads.** methylGrapherC with 8 threads against methylGrapherC with one, on every
case of Align, Main, MethylCall and `mergegaf` that asks for one thread and ends with status 0:
355 of the usual cases and 12 of the large ones, all the same.

**The file system of the real runs.** The runs above had their work directories on a local
disk. Python sizes its buffers by the file system, and that decides the bytes of the report of
PrepareGenome, so the usual cases were run once more with the work directories on BeeGFS: all
of them under 3.12.14 (4385 the same, 103 declined, 3 different), and the 358 cases about the
report and about vg under 3.10.12, 3.13.15 and 3.14.7 as well (all the same).

The three are cases of Align in which both programs stop with an error. Their standard output
and their files were the same, and the messages of methylGrapherC were complete; what differed
is the exit status that the comparison recorded, 125 in the place of 1. That 125 is the status
of `timeout`, through which the comparison starts both programs. On this file system (BeeGFS
client 7.4.3) a process can get an error ("Remote I/O error") when it closes a file that it
shares with a program that has just ended while one of its threads was still on its way out,
and `timeout` then reports 125. A test program of a few lines, with nothing of methylGrapherC
in it, does the same there. methylGrapherC does nothing about this at present.

**MethylCall.** `compare_with_python.py` (random inputs and options; methylGrapherC with 1, 2,
3 or 7 threads against the Python program with one): 900 rounds under 3.9.23, 3.10.12, 3.11.16,
3.12.14, 3.13.15 and 3.14.7. 795 of them were compared, with 192,717 methylation lines and
11,244 genotype lines, and 105 were declined; no mismatch. `edge_cases.py` (63 cases),
`cases_around_input.py` (129 cases), `sum_modes.py` and `tests/stdout/stdout_unwritable.py`
(30 runs): no mismatch under 3.10.12 and 3.12.14.

**Other builds.** Three more builds of the same sources went through the usual cases, the large
cases, the comparison of 8 threads with one, and 100 random rounds of MethylCall each, under
3.12.14: one with the address and undefined-behaviour sanitizers of gcc, one with its thread
sanitizer, and one made by gcc 12.3.0 with `-O3`. The verdicts were those above, the random
rounds had no mismatch, and the sanitizers reported nothing.

**The toy example.** With the real vg (1.59.0), under 3.10.12 and 3.12.14, the 15 variants of
`tests/README.md` end with `OK`, and so do seven runs of `threads_check.sh`, with 2, 3, 4 and 8
threads.

**What comes from mgcall.** `kernel.c`, `genotype.c` and `cgval.c` are the files of mgcall;
`kernel.c` differs only in the name of the program, which is in one message and in the names of
its temporary files. mgcall has been compared with the Python program on real data: a sample
whose `alignment.gaf` has 216 GB, three subsets of real data, and three sets of options.

**What was not checked.**

- methylGrapherC on real data: PrepareGenome on a real pangenome graph, Align on real reads,
  ConversionRate and MergeCpG on real tables, and MethylCall as it is built here. Nor its time
  and its memory at that size.
- vg other than 1.59.0, and that one on the toy example only: every other test has a stand-in
  for vg.
- Compilers other than gcc 11.4.0 and 12.3.0; C libraries other than glibc 2.35 (`str(float)`
  needs a `printf` and a `strtod` that round correctly); processors other than x86-64 and
  systems other than Linux.
- Releases of Python other than the fifteen above.
- A locale other than UTF-8 ("Differences").
