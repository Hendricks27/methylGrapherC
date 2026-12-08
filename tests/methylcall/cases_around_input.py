#!/usr/bin/env python3
"""methylGrapherC against methylGrapher's Python MethylCall in situations around the input.

The random comparison (compare_with_python.py) varies the records. This one varies everything
else the Python program is sensitive to: text that does not decode, files that are pipes or sit
in /proc, temporary files left behind by an interrupted run, links in the work directory,
thresholds beyond 64 bits, config.ini, a read-only directory, and the command line itself.

Every case states what methylGrapherC has to do:

  same      exit status 0, and graph.methyl, genotype.info.txt, the report and what is left in
            the work directory are those of the Python program (run with one thread)
  declined  exit status 3 and nothing written or removed
  fails     the Python program fails or hangs here; methylGrapherC must end with status 1 or 3 and must
            not have written a result

    cases_around_input.py <methylGrapherC> <methylGrapher src dir> [seeds]
"""
import os
import sys
import time
import random
import shutil
import signal
import tempfile
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
MGCALL, ORIGINAL = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
SEEDS = int(sys.argv[3]) if len(sys.argv) > 3 else 2
PY = sys.executable
PYTHON_VERSION = f"{sys.version_info[0]}.{sys.version_info[1]}"
TIMEOUT = 150
DECLINED = 3

# the generator of the random comparison, without its main loop
source = open(os.path.join(HERE, "compare_with_python.py")).read().rsplit("\nmain()\n", 1)[0]
ns = {"__name__": "compare_with_python"}
saved = sys.argv
sys.argv = ["compare_with_python.py", MGCALL, ORIGINAL, "1", "1"]
exec(compile(source, "compare_with_python.py", "exec"), ns)
sys.argv = saved
make_case = ns["make_case"]
REFERENCE_ARGS, MATCH_PYTHON = ns["REFERENCE_ARGS"], ns["MATCH_PYTHON"]


def listing(directory):
    """What is in a directory, precisely enough to notice a file that was rewritten or replaced."""
    entries = []
    for name in sorted(os.listdir(directory)):
        st = os.lstat(os.path.join(directory, name))
        entries.append((name, st.st_mode, st.st_ino, st.st_size, st.st_mtime_ns))
    return entries


def run(program, wd, opts, extra, env=None, prepare=None, timeout=TIMEOUT, arguments=None, closed=()):
    """One run in a fresh work directory wd/out. Returns the exit status and what is in the directory afterwards.

    `closed`: standard descriptors (0, 1, 2) the program is started without.
    """
    out = os.path.join(wd, "out")
    shutil.rmtree(out, ignore_errors=True)
    os.makedirs(out)
    os.symlink(f"{wd}/alignment.gaf", f"{out}/alignment.gaf")
    helpers = prepare(wd, out) if prepare else []
    if arguments is None:
        arguments = ["methylcall", "-index_prefix", f"{wd}/g", "-work_dir", out]
        for k, v in opts.items():
            arguments += [f"-{k}", str(v)]
        arguments += extra
    e = dict(os.environ)
    e.update(env or {})
    before = listing(out)
    p = subprocess.Popen(program + arguments, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=e, cwd=out, start_new_session=True,
                         preexec_fn=(lambda: [os.close(fd) for fd in closed]) if closed else None)
    try:
        _, err = p.communicate(timeout=timeout)
        rc = p.returncode
    except subprocess.TimeoutExpired:
        os.killpg(p.pid, signal.SIGKILL)
        _, err = p.communicate()
        rc = "timeout"
    for h in helpers:
        try:
            # a helper that passes data on ends by itself once the program is done
            h.wait(timeout=0 if getattr(h, "stop_now", False) else 20)
        except subprocess.TimeoutExpired:
            h.kill()
            h.wait()
    after = listing(out)
    os.chmod(out, 0o755)  # a case may have taken the write permission away
    res = {"rc": rc, "stderr": err.decode(errors="replace"), "before": before, "after": after}
    for f in ("graph.methyl", "genotype.info.txt"):
        fp = f"{out}/{f}"
        if os.path.exists(fp) and not os.path.isfile(fp):
            fp += ".received"  # the output went into a pipe; this is what came out of it
        res[f] = sorted(open(fp).readlines()) if os.path.exists(fp) else None
    rp = f"{out}/report.txt"
    res["report"] = open(rp).read() if os.path.isfile(rp) else None
    # temporary files of the Python program that are (still) there, and what became of other
    # files a case has put into the directory
    res["left"] = sorted(n for n in os.listdir(out) if n.endswith(".tmp") and n.split(".")[0] in ("mcall", "gcall"))
    for extra_file in ("keep.txt", "other.txt"):
        if os.path.lexists(f"{out}/{extra_file}"):
            with open(f"{out}/{extra_file}", "rb") as fh:
                # as a set of lines: the two programs write their tables in different orders
                res["left"].append((extra_file, os.path.islink(f"{out}/{extra_file}"), sorted(fh.read().splitlines())))
    return res


def rewrite(path, fn):
    with open(path, "rb") as fh:
        data = fh.read()
    with open(path, "wb") as fh:
        fh.write(fn(data))


def first_s_line(data, addition):
    lines = data.split(b"\n")
    for i, line in enumerate(lines):
        if line.startswith(b"S\t"):
            lines[i] = line + addition
            break
    return b"\n".join(lines)


def few_alignments(wd):
    # Once one of its workers has died the Python program cannot finish a large input (its
    # queues fill up and it waits forever), so such cases use a handful of records.
    rewrite(f"{wd}/alignment.gaf", lambda d: b"".join(d.splitlines(keepends=True)[:20]))


def stale(name, lines=3):
    """Leave a temporary file of an 'earlier run' of the Python program in the work directory."""
    def prepare(wd, out):
        with open(f"{wd}/g.wl.gfa", "rb") as fh:  # as bytes: a case may have put text into it that does not decode
            segment = next(l.split(b"\t")[1] for l in fh if l.startswith(b"S\t") and len(l.split(b"\t")[2].strip()) > 0).decode()
        with open(f"{out}/{name}", "w") as fh:
            if name.startswith("gcall"):
                fh.write(f"{segment}\t0\tC\tT\tF\n" + "0\tC\tT\tF\n" * (lines - 1))
            else:
                fh.write(f"{segment}\t0\t+\tCG\t1\n" + "0\t+\tCG\t1\n" * (lines - 1))
        return []
    return prepare


def second_name(name):
    """A left-over temporary file that has a second name (hard link) somewhere else."""
    def prepare(wd, out):
        stale(name)(wd, out)
        os.link(f"{out}/{name}", f"{out}/keep.txt")
        return []
    return prepare


def linked_genotype_table(wd, out):
    """genotype.info.txt is a symbolic link to another file."""
    with open(f"{out}/other.txt", "w") as fh:
        fh.write("something else\n")
    os.symlink("other.txt", f"{out}/genotype.info.txt")
    return []


def read_only_work_dir(wd, out):
    """The result files exist, a temporary file is left over, and nothing can be created or deleted."""
    for name in ("graph.methyl", "genotype.info.txt", "report.txt"):
        open(f"{out}/{name}", "w").close()
    stale("mcall.0.3.tmp")(wd, out)
    os.chmod(out, 0o555)
    return []


def name_taken(name):
    """A temporary file name of the Python program exists as a directory."""
    def prepare(wd, out):
        os.mkdir(f"{out}/{name}")
        return []
    return prepare


def config_with_threads(threads, leftover, directory=""):
    """config.ini sets the default number of threads; a temporary file of the last worker is left over.

    The file is in the current directory, or in `directory` below it.
    """
    def prepare(wd, out):
        if directory:
            os.mkdir(f"{out}/{directory}")
        with open(os.path.join(out, directory, "config.ini"), "w") as fh:
            fh.write(f"# test\n[default]\nvg_path = vg\nthread = {threads}\n")
        stale(leftover)(wd, out)
        return []
    return prepare


def leftovers_and_bad_graph(wd, out):
    """Left-over temporary files, with a graph that is declined only once it is being read."""
    stale("mcall.0.5.tmp")(wd, out)
    stale("gcall.0.7.tmp")(wd, out)
    return []


def procfs_gaf(wd, out):
    """alignment.gaf is a file in /proc: a regular file to stat(), with a size of 0, that has content.

    The content is the environment block of a helper process: one string NAME=VALUE that is the
    text of the alignment file ('=' takes the place of the first ':' of the first read name), ended
    by a NUL byte that lands in an unknown tag of the last record.
    """
    with open(f"{wd}/alignment.gaf") as fh:
        lines = [l for l in fh.read().splitlines()[:60] if "=" not in l]
    while lines and ":" not in lines[0].split("\t")[0]:
        lines.pop(0)
    body = "\n".join(lines) + "\tzz:Z:end"
    assert len(lines) >= 20 and len(body) < 100000 and "\0" not in body, "cannot build the /proc case from this input"
    name, value = body.split(":", 1)
    helper = subprocess.Popen(["/bin/sleep", "900"], env={name: value})
    helper.stop_now = True
    source_path = f"/proc/{helper.pid}/environ"
    for _ in range(100):
        with open(source_path, "rb") as fh:
            if fh.read(1):
                break
        time.sleep(0.05)
    assert os.path.isfile(source_path) and os.stat(source_path).st_size == 0
    os.remove(f"{out}/alignment.gaf")
    os.symlink(source_path, f"{out}/alignment.gaf")
    return [helper]


def pipe_for(which):
    """Replace one input file by a named pipe that delivers the same bytes once."""
    def prepare(wd, out):
        if which == "gaf":
            target, content = f"{out}/alignment.gaf", f"{wd}/alignment.gaf"
            os.remove(target)
        else:
            target = f"{wd}/g.wl.gfa" if which == "gfa" else f"{wd}/g.wl.node.replacement.json"
            content = target + ".content"
            if not os.path.exists(content):
                os.rename(target, content)
            elif os.path.lexists(target):
                os.remove(target)
        os.mkfifo(target)
        # the writer waits until somebody opens the pipe for reading, then delivers the bytes once
        feeder = "import sys, shutil; shutil.copyfileobj(open(sys.argv[1], 'rb'), open(sys.argv[2], 'wb'))"
        return [subprocess.Popen([PY, "-c", feeder, content, target], stderr=subprocess.DEVNULL)]
    return prepare


def output_pipe(wd, out):
    """graph.methyl is a named pipe that another program reads."""
    target = f"{out}/graph.methyl"
    os.mkfifo(target)
    reader = "import sys, shutil; shutil.copyfileobj(open(sys.argv[1], 'rb'), open(sys.argv[2], 'wb'))"
    return [subprocess.Popen([PY, "-c", reader, target, target + ".received"], stderr=subprocess.DEVNULL)]


VALID_NOTE = "# caf\u00e9 \u20ac \U0001F600 \u4e2d\u6587\n".encode()
OFF, ON = {"genotyping_cytosine": "N"}, {"genotyping_cytosine": "Y"}

# name: (changes to the generated case, what methylGrapherC has to do)
CASES = {
    "unchanged": ({}, "same"),
    "non-ASCII comment in the GFA": ({"gfa": lambda d: VALID_NOTE + d}, "same"),
    "non-ASCII tag on an S line": ({"gfa": lambda d: first_s_line(d, "\tco:Z:na\u00efve \u4e2d".encode())}, "same"),
    "byte order mark before the header": ({"gfa": lambda d: b"\xef\xbb\xbf" + d}, "same"),
    "invalid byte in a GFA comment": ({"gfa": lambda d: d + b"# \xff\xfe\n", "small": True}, "declined"),
    "invalid byte in the tags of an S line": ({"gfa": lambda d: first_s_line(d, b"\tco:Z:\xc3\x28"), "small": True}, "declined"),
    "cut character at the end of the GFA": ({"gfa": lambda d: d + b"# abc\xe2\x82", "small": True}, "declined"),
    "latin-1 comment in the GFA": ({"gfa": lambda d: "# caf\u00e9\n".encode("latin-1") + d, "small": True}, "declined"),
    "left-over gcall file, genotyping off": ({"opts": OFF, "prepare": stale("gcall.0.7.tmp")}, "declined"),
    "left-over gcall file, genotyping on": ({"opts": ON, "prepare": stale("gcall.0.7.tmp")}, "same"),
    "left-over gcall file of another worker": ({"opts": OFF, "prepare": stale("gcall.5.7.tmp")}, "same"),
    "left-over mcall file": ({"opts": OFF, "prepare": stale("mcall.0.7.tmp")}, "same"),
    "left-over mcall file with a second name": ({"opts": OFF, "prepare": second_name("mcall.0.5.tmp")}, "declined"),
    "left-over gcall file with a second name": ({"opts": ON, "prepare": second_name("gcall.0.5.tmp")}, "declined"),
    "genotype.info.txt is a link, genotyping off": ({"opts": OFF, "prepare": linked_genotype_table}, "same"),
    "genotype.info.txt is a link, genotyping on": ({"opts": ON, "prepare": linked_genotype_table}, "same"),
    "minimum_identity 2^32": ({"opts": {"minimum_identity": 2 ** 32}}, "same"),
    "minimum_identity 2^32 + 20": ({"opts": {"minimum_identity": 2 ** 32 + 20}}, "same"),
    "minimum_mapq 2^32 + 10": ({"opts": {"minimum_mapq": 2 ** 32 + 10}}, "same"),
    "minimum_mapq 2^63": ({"opts": {"minimum_mapq": 2 ** 63}}, "same"),
    "minimum_identity 10^30": ({"opts": {"minimum_identity": 10 ** 30}}, "same"),
    "minimum_mapq written 1_0 with blanks": ({"opts": {"minimum_mapq": " 1_0 "}}, "same"),
    "alignment file is a pipe": ({"prepare": pipe_for("gaf")}, "declined"),
    "GFA is a pipe": ({"prepare": pipe_for("gfa")}, "declined"),
    "replacement table is a pipe": ({"opts": ON, "prepare": pipe_for("json")}, "declined"),
    "replacement table is a pipe, genotyping off": ({"opts": OFF, "prepare": pipe_for("json")}, "same"),
    "graph.methyl is a pipe": ({"prepare": output_pipe}, "declined"),
    "alignment file in /proc, size reported as 0": ({"prepare": procfs_gaf}, "declined"),
    "config.ini sets three threads": ({"opts": OFF, "prepare": config_with_threads(3, "mcall.2.9.tmp"), "threads": None, "no_config_beside": True}, "same"),
    "config.ini beside the program wins": ({"opts": OFF, "prepare": config_with_threads(3, "mcall.2.9.tmp"), "threads": None, "config_beside": True}, "same"),
    "config.ini in a directory named ~": ({"opts": OFF, "prepare": config_with_threads(3, "mcall.2.9.tmp", "~"), "threads": None, "config_beside": True}, "same"),
    "standard error closed": ({"closed": (2,), "methylGrapherC_threads": "5"}, "same"),
    "all standard descriptors closed": ({"closed": (0, 1, 2), "methylGrapherC_threads": "5"}, "same"),
    "left-over files and a graph declined on reading": ({"opts": ON, "prepare": leftovers_and_bad_graph, "small": True,
                                                         "gfa": lambda d: d + b"# \xff\xfe\n"}, "declined"),
    "work directory without write permission": ({"prepare": read_only_work_dir, "small": True, "timeout": 60,
                                                 "extra": lambda wd: ["-tmp_dir", wd]}, "fails"),
    "mcall name taken by a directory": ({"prepare": name_taken("mcall.0.5.tmp"), "small": True, "timeout": 60}, "fails"),
    "gcall name taken by a directory, genotyping": ({"opts": ON, "prepare": name_taken("gcall.0.5.tmp"), "small": True, "timeout": 60}, "fails"),
}

# Command lines: the same arguments to both programs; both succeed with the same result, or both
# fail and leave the same behind. (The generated index has no CpG table, so the one line that
# turns genotyping on with -cg_only left at Y ends, in both programs, at the validation step.)
COMMAND_LINES = [
    ["-t", "0"], ["-t", "-1"], ["-t", "1.5"], ["-t", "two"], ["-thread", "2", "-t", "1"], ["-thread", "x", "-t", "1"],
    ["-batch_size", "0"], ["-batch_size", "many"], ["-minimum_identity", "-1"], ["-minimum_mapq", "-3"], ["-minimum_mapq", "1e3"],
    ["-cg_only", "maybe"], ["-cg_only", " YES "], ["-genotyping_cytosine", "tRuE"], ["-discard_multimapped", "0"], ["-compress", "perhaps"],
    ["-directional", "y", "-trim", "F"], ["-cg_only"], ["stray"], ["-unknown_option", "value"], ["-cg_only", "N", "-cg_only", "Y"],
    ["-minimum_identity", "+30"], ["-minimum_identity", "0_0"], ["-t", " 2 "],
    # CPython 3.11 and later refuse to turn more than 4300 digits into a number
    ["-minimum_mapq", "0" * 4301], ["-minimum_mapq", "0" * 4299 + "5"], ["-t", "0" * 4300 + "1"], ["-batch_size", "9" * 4301],
    # blanks and digits outside ASCII: Python takes them; methylGrapherC takes the blanks and may decline the digits
    ["-cg_only", "\u00a0N\u2003"], ["-genotyping_cytosine", "\u3000n"], ["-minimum_mapq", "\u0663\u0660"], ["-t", "\u0661"],
    ["-minimum_identity", "\u00a020"], ["-cg_only", "\uff39"],
    # bytes that are not UTF-8 (Python sees them as characters of their own, never as blanks)
    ["-cg_only", b"\xe2@AN"], ["-cg_only", b"\xe3\x80@Y"], ["-genotyping_cytosine", b"N\xe2\x80\t"], ["-cg_only", b"\xffN"],
]


def same_result(expect, got):
    return all(expect[k] == got[k] for k in ("graph.methyl", "genotype.info.txt", "report", "left")) and expect["rc"] == 0 and got["rc"] == 0


def untouched(got):
    """Nothing was written, rewritten or removed: the directory is as the case prepared it."""
    return got["before"] == got["after"] and got["report"] in (None, "")


failures = 0
ran = 0
used_seeds = 0
seed = 4999
base = tempfile.mkdtemp(prefix="methylGrapherC_cases_")

# the tested program is run as a copy that has no config.ini beside it: such a file wins over the
# config.ini of the current directory, which some cases are about
alone = os.path.join(base, "program_without_config")
os.makedirs(alone)
shutil.copy(MGCALL, alone)
MGCALL = os.path.join(alone, os.path.basename(MGCALL))

# the Python program as an installed copy has it: no config.ini beside the modules
plain_tree = os.path.join(base, "python_without_config")
os.makedirs(plain_tree)
for name in os.listdir(ORIGINAL):
    if name.endswith(".py"):
        shutil.copy(os.path.join(ORIGINAL, name), plain_tree)
# and methylGrapherC with the config.ini that methylGrapher's source tree carries beside it
beside = os.path.join(base, "methylGrapherC_with_config")
os.makedirs(beside)
shutil.copy(MGCALL, beside)
with open(os.path.join(beside, "config.ini"), "w") as fh:
    fh.write("[default]\n# Provide the path to the executable\nvg_path = vg\nga_path = GraphAligner\nfastuniq_path = fastuniq\n")
with_config_tree = os.path.join(base, "python_with_config")
shutil.copytree(plain_tree, with_config_tree)
shutil.copy(os.path.join(beside, "config.ini"), with_config_tree)

while used_seeds < SEEDS:
    seed += 1
    skip_seed = False
    for name, (change, expected) in CASES.items():
        if skip_seed:
            break
        wd = os.path.join(base, f"s{seed}_{ran}")
        os.makedirs(wd)
        rng = random.Random(seed)
        opts = make_case(rng, wd, "plain")
        opts.update(change.get("opts", {}))
        if opts["cg_only"] == "Y" and opts["genotyping_cytosine"] == "Y":
            opts["cg_only"] = "N"  # no CpG table needed
        if "gfa" in change:
            rewrite(f"{wd}/g.wl.gfa", change["gfa"])
        if change.get("small"):
            few_alignments(wd)
        env, prepare, limit = change.get("env"), change.get("prepare"), change.get("timeout", TIMEOUT)
        more = change["extra"](wd) if "extra" in change else []
        reference_tree = plain_tree if change.get("no_config_beside") else (with_config_tree if change.get("config_beside") else ORIGINAL)
        program = [os.path.join(beside, os.path.basename(MGCALL))] if change.get("config_beside") else [MGCALL]
        threads = ["-t", "1"] if change.get("threads", "1") else []
        reference_args = [a for a in REFERENCE_ARGS if a not in ("-t", "1")] + threads
        expect = run([PY, f"{reference_tree}/main.py"], wd, opts, reference_args + more, env, prepare, limit)
        tune = dict(env or {})
        tune.update({"MGCALL_CHUNK_BYTES": "700", "MGCALL_BUCKET_BITS": "7", "MGCALL_PASS_BYTES": "900", "MGCALL_RATIO_TABLE": "2"})
        # methylGrapherC gives the same result with any number of threads; some cases need several to mean anything
        methylGrapherC_threads = ["-t", change["methylGrapherC_threads"]] if "methylGrapherC_threads" in change else threads
        got = run(program, wd, opts, methylGrapherC_threads + MATCH_PYTHON + more, tune, prepare, limit, closed=change.get("closed", ()))
        if name == "unchanged" and (got["rc"] != 0 or len(expect["graph.methyl"] or []) < 300):
            # no use for these cases: an input methylGrapherC declines anyway, or one that gives next to no output
            print(f"(seed {seed} skipped: {'declined by methylGrapherC' if got['rc'] else 'hardly any output'})")
            shutil.rmtree(wd)
            skip_seed = True
            continue
        if expected == "same":
            ok = same_result(expect, got)
        elif expected == "declined":
            ok = got["rc"] == DECLINED and untouched(got)
        else:
            ok = expect["rc"] != 0 and got["rc"] in (1, DECLINED) and got["graph.methyl"] in (None, []) and got["report"] in (None, "")
        ran += 1
        failures += not ok
        lines = (len(expect["graph.methyl"] or []), len(expect["genotype.info.txt"] or []))
        reason = [l for l in got["stderr"].splitlines() if l.startswith("methylGrapherC: ")]
        how = {0: "result written"}.get(got["rc"], f"status {got['rc']}: " + (reason[0][8:84] if reason else "?"))
        print(f"{'ok      ' if ok else 'MISMATCH'} seed {seed}  {name:44s} python {expect['rc']!s:7s} {lines[0]:6d} + {lines[1]:4d} lines  "
              f"methylGrapherC {expected:8s} [{how}]", flush=True)
        if ok:
            shutil.rmtree(wd)
        else:
            for k in ("graph.methyl", "genotype.info.txt", "report"):
                if expect[k] != got[k]:
                    print(f"   {k} differs: python {None if expect[k] is None else len(expect[k])}, methylGrapherC {None if got[k] is None else len(got[k])}")
            if expect["left"] != got["left"]:
                print(f"   files left in the work directory differ: python {str(expect['left'])[:300]}, methylGrapherC {str(got['left'])[:300]}")
            if got["before"] != got["after"]:
                print(f"   work directory before {got['before']} after {got['after']}")
            print("   kept in", wd, "\n   " + got["stderr"][-400:].replace("\n", "\n   "))
    if not skip_seed and used_seeds == 0:
        # the command line and the settings, once
        wd = os.path.join(base, f"s{seed}_cli")
        os.makedirs(wd)
        opts = make_case(random.Random(seed), wd, "plain")
        few_alignments(wd)
        for arguments in COMMAND_LINES:
            arguments = [os.fsdecode(a) if isinstance(a, bytes) else a for a in arguments]
            common = ["methylcall", "-index_prefix", f"{wd}/g", "-work_dir", f"{wd}/out", "-genotyping_cytosine", "N"]
            expect = run([PY, f"{ORIGINAL}/main.py"], wd, opts, [], timeout=60, arguments=common + ["-t", "1"] + arguments + [a for a in REFERENCE_ARGS if a.startswith("-e") or a == "python"])
            got = run([MGCALL], wd, opts, [], timeout=60, arguments=common + ["-t", "1"] + MATCH_PYTHON + arguments)
            if expect["rc"] == 0:
                ok = same_result(expect, got)
                numbers = ("-t", "-thread", "-minimum_identity", "-minimum_mapq", "-batch_size")
                if not ok and any(a in numbers and any(ord(c) > 127 for c in b) for a, b in zip(arguments, arguments[1:])):
                    ok = got["rc"] == DECLINED and untouched(got)  # a number in another script
            else:
                # both fail, and leave the same behind (nothing, when the command line is at fault)
                ok = got["rc"] == 1 and all(expect[k] == got[k] for k in ("graph.methyl", "genotype.info.txt", "report", "left"))
            ran += 1
            failures += not ok
            shown = " ".join(a if len(a) < 30 else f"{a[:12]}...({len(a)} characters)" for a in map(repr, arguments))
            print(f"{'ok      ' if ok else 'MISMATCH'} command line {shown:44s} python {expect['rc']}, methylGrapherC {got['rc']}"
                  f"{'' if ok else ' ' + got['stderr'][-200:]}", flush=True)
        for arguments, status in (([], 0), (["help"], 0), (["--help"], 0), (["HELP", "-cg_only", "x"], 1), (["frobnicate"], 1), (["align"], 1),
                                  (["methylcall"], 1), (["methylcall", "-index_prefix", f"{wd}/g", "-work_dir", f"{wd}/out", "-engine", "python"], 0),
                                  (["methylcall", "-index_prefix", f"{wd}/g", "-work_dir", f"{wd}/out", "-engine", "FAST", "-t", "1"], 0),
                                  (["methylcall", "-index_prefix", f"{wd}/g", "-work_dir", f"{wd}/out", "-engine", "other"], 0),
                                  (["methylcall", "-index_prefix", f"{wd}/g", "-work_dir", f"{wd}/out", "-python_version", "2"], 1)):
            got = run([MGCALL], wd, opts, [], timeout=60, arguments=arguments)
            ok = got["rc"] == status
            ran += 1
            failures += not ok
            print(f"{'ok      ' if ok else 'MISMATCH'} methylGrapherC {' '.join(arguments[:1] + arguments[5:])!r}: status {got['rc']}", flush=True)
        # a setting that makes no sense must stop the run, not shape it
        for setting, value in (("METHYLGRAPHERC_CHUNK_BYTES", "-1"), ("METHYLGRAPHERC_PASS_BYTES", "many"),
                               ("MGCALL_CHUNK_BYTES", "-1"), ("MGCALL_PASS_BYTES", "many"), ("MGCALL_BUCKET_BITS", "99"),
                               ("METHYLGRAPHER_FASTCALL_CHUNK_BYTES", "-1")):
            got = run([MGCALL], wd, opts, ["-t", "2"], {setting: value})
            ok = got["rc"] == 1 and setting in got["stderr"] and untouched(got)
            ran += 1
            failures += not ok
            print(f"{'ok      ' if ok else 'MISMATCH'} {setting}={value}: status {got['rc']}, {'nothing written' if untouched(got) else 'SOMETHING WRITTEN'}", flush=True)
        shutil.rmtree(wd)
    used_seeds += not skip_seed
print(f"DONE {ran} cases, {failures} mismatches (python {PYTHON_VERSION})")
if not failures:
    shutil.rmtree(base, ignore_errors=True)
sys.exit(1 if failures else 0)
