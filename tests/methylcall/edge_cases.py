#!/usr/bin/env python3
"""methylGrapherC against methylGrapher's Python MethylCall on hand-picked rewrites of the input.

Each case takes a randomly generated input (from compare_with_python.py) and rewrites it in
one specific way (CRLF line ends, empty alignment file, odd but legal number forms, ...).
methylGrapherC has to give the result of the Python program (run with one thread), or decline the
input (exit status 3) without writing anything.

    edge_cases.py <methylGrapherC> <methylGrapher src dir> [seeds]
"""
import os
import re
import sys
import random
import shutil
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
MGCALL, ORIGINAL = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
SEEDS = int(sys.argv[3]) if len(sys.argv) > 3 else 3
PY = sys.executable
PYTHON_VERSION = f"{sys.version_info[0]}.{sys.version_info[1]}"

# reuse the generator and runner of the random comparison without starting its main loop
source = open(os.path.join(HERE, "compare_with_python.py")).read().rsplit("\nmain()\n", 1)[0]
ns = {"__name__": "compare_with_python"}
saved = sys.argv
sys.argv = ["compare_with_python.py", MGCALL, ORIGINAL, "1", "1"]
exec(compile(source, "compare_with_python.py", "exec"), ns)
sys.argv = saved
make_case, run, REFERENCE_ARGS, MATCH_PYTHON = ns["make_case"], ns["run"], ns["REFERENCE_ARGS"], ns["MATCH_PYTHON"]


def rewrite(path, fn):
    with open(path, newline="") as fh:
        text = fh.read()
    with open(path, "w", newline="") as fh:
        fh.write(fn(text))


def per_line(fn):
    return lambda text: "".join(fn(l) for l in text.splitlines(keepends=True))


def column(i, fn):
    def edit(line):
        f = line.rstrip("\n").split("\t")
        if len(f) > i:
            f[i] = fn(f[i])
        return "\t".join(f) + ("\n" if line.endswith("\n") else "")
    return per_line(edit)


CASES = {
    "unchanged": {},
    "CRLF alignment file": {"gaf": lambda t: t.replace("\n", "\r\n")},
    "CRLF graph": {"gfa": lambda t: t.replace("\n", "\r\n")},
    "CRLF both": {"gaf": lambda t: t.replace("\n", "\r\n"), "gfa": lambda t: t.replace("\n", "\r\n")},
    "empty alignment file": {"gaf": lambda t: ""},
    "one record, no newline": {"gaf": lambda t: t.split("\n")[0]},
    "space inside read names": {"gaf": column(0, lambda v: v.replace(":", " ", 1))},
    "zero-padded mapping quality": {"gaf": column(11, lambda v: v if v.startswith(("-", "+")) else "00" + v)},
    "plus sign on numeric columns": {"gaf": column(9, lambda v: v if v.startswith(("-", "+")) else "+" + v)},
    "lower-case conversion tag": {"gaf": lambda t: t.replace("rc:Z:CT", "rc:Z:ct")},
    "one-letter conversion tag": {"gaf": lambda t: t.replace("rc:Z:CT", "rc:Z:C").replace("rc:Z:GA", "rc:Z:G")},
    "unknown conversion tag": {"gaf": lambda t: t.replace("rc:Z:GA", "rc:Z:XX")},
    "negative alignment score": {"gaf": lambda t: re.sub(r"AS:i:(\d+)", r"AS:i:-\1", t)},
    "extra unknown tags": {"gaf": per_line(lambda l: l.rstrip("\n") + "\tzz:Z:hello\tmp:i:0\n" if l.endswith("\n") else l)},
    "multi-mapped everywhere": {"gaf": per_line(lambda l: l.rstrip("\n") + "\tmp:i:1\n" if l.endswith("\n") else l)},
    "sequence with trailing blank": {"gfa": per_line(lambda l: l.rstrip("\n") + " \n" if l.startswith("S\t") and l.count("\t") == 2 else l)},
    "graph without final newline": {"gfa": lambda t: t.rstrip("\n")},
    "H/L/W lines removed": {"gfa": per_line(lambda l: l if l.startswith("S\t") else "")},
    "S lines with many tags": {"gfa": per_line(lambda l: l.rstrip("\n") + "\tLN:i:5\tXX:Z:a b\n" if l.startswith("S\t") else l)},
    "empty replacement table": {"json": lambda t: '{"CT": {}, "GA": {}}'},
    "replacement table with one group": {"json": lambda t: '{"CT": ' + t[t.index("{", 1):t.index("}") + 1] + "}"},
}

failures = 0
ran = 0
base = tempfile.mkdtemp(prefix="edge_cases_")
for seed in range(SEEDS):
    for name, edits in CASES.items():
        wd = os.path.join(base, f"s{seed}_{len(os.listdir(base))}")
        os.makedirs(wd)
        rng = random.Random(1000 + seed)
        opts = make_case(rng, wd, "plain")
        if opts["cg_only"] == "Y" and opts["genotyping_cytosine"] == "Y":
            opts["cg_only"] = "N"  # no CpG table needed
        for key, fn in edits.items():
            rewrite({"gaf": f"{wd}/alignment.gaf", "gfa": f"{wd}/g.wl.gfa", "json": f"{wd}/g.wl.node.replacement.json"}[key], fn)
        expect = run([PY, f"{ORIGINAL}/main.py"], wd, opts, REFERENCE_ARGS)
        got = run([MGCALL], wd, opts, ["-t", "3"] + MATCH_PYTHON,
                  {"MGCALL_CHUNK_BYTES": "700", "MGCALL_BUCKET_BITS": "7", "MGCALL_PASS_BYTES": "900", "MGCALL_RATIO_TABLE": "3"})
        declined = got["rc"] == 3
        if declined:
            ok = got["graph.methyl"] is None and got["genotype.info.txt"] is None and got["report"] is None
        else:
            ok = all(expect[k] == got[k] for k in ("graph.methyl", "genotype.info.txt", "report")) and expect["rc"] == got["rc"] == 0
        ran += 1
        failures += not ok
        lines = (len(expect["graph.methyl"] or []), len(expect["genotype.info.txt"] or []))
        reason = [l for l in got["stderr"].splitlines() if "not supported:" in l]
        how = ("declined: " + reason[0].split("not supported: ", 1)[1][:70]) if declined and reason else ("declined" if declined else "same result")
        print(f"{'ok      ' if ok else 'MISMATCH'} seed {seed}  {name:34s} {lines[0]:6d} + {lines[1]:4d} lines  [{how}]", flush=True)
        if ok:
            shutil.rmtree(wd)
        else:
            print("   kept in", wd)
print(f"DONE {ran} cases, {failures} mismatches")
sys.exit(1 if failures else 0)
