#!/usr/bin/env python3
"""A run whose standard output cannot be written: methylGrapherC against methylGrapher.

    stdout_unwritable.py <methylGrapherC> <methylGrapher src dir>

print() keeps its text, and Python writes it when the program ends. If that fails the exit
status becomes 120 -- unless the text is larger than a buffer, in which case it is lost without
a trace; the size of that buffer is not the same in every Python. Each command below is run by
both programs with the standard output on /dev/full (no space left) and on a pipe that nobody
reads, and the exit statuses are compared. methylGrapher is run by the interpreter that runs
this script, and methylGrapherC is told its version with -python_version.

A run without any argument cannot be told a version; that case is compared only with a Python
before 3.14, where the rule is the one methylGrapherC follows by default.
"""
import os
import shutil
import subprocess
import sys
import tempfile

PROGRAM, ORIGINAL = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
VERSION = "%d.%d.%d" % sys.version_info[:3]

REPORT = """Checking vg binary @ vg
vg version v1.59.0 "Casatico"
Success: vg binary seems to be fine


Insert lambda phage genome into genome graph as segment: L
.
"""
METHYL = "L\t1\t+\toverall\t1\t3\t4\t0.5\nL\t1\t+\tCG\t1\t0\t1\t0.5\n"

COMMANDS = [
    ("help", ["help"]),
    ("no argument", []),
    ("unknown command", ["nosuch"]),
    ("argument that is no option", ["align", "x"]),
    ("argument that is no option, after an option", ["align", "-t", "3", "x"]),
    ("argument that is no option, after an unknown option", ["mergecpg", "-x", "y", "z"]),
    ("option without a value", ["align", "-fq1"]),
    ("yes/no option with another word", ["help", "-trim", "bad"]),
    ("number that is none", ["help", "-t", "x"]),
    ("command without what it needs", ["methylcall"]),
    ("vg_check, vg prints nothing", ["vg_check", "-vg_path", "true"]),
    ("vg_check, vg prints a version", ["vg_check", "-vg_path", "echo vg version v1.2.3 #"]),
    ("ConversionRate", ["conversionrate", "-index_prefix", "p", "-work_dir", "wd"]),
    ("ConversionRate, no report of PrepareGenome", ["conversionrate", "-index_prefix", "q", "-work_dir", "wd"]),
    ("MergeCpG, nothing to read", ["mergecpg", "-index_prefix", "q", "-work_dir", "wd"]),
]


def directory(base, name):
    d = os.path.join(base, name)
    os.makedirs(os.path.join(d, "wd"))
    with open(os.path.join(d, "p.prepare.genome.report.txt"), "w") as f:
        f.write(REPORT)
    with open(os.path.join(d, "wd", "graph.methyl"), "w") as f:
        f.write(METHYL)
    return d


def status(argv, cwd, kind):
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    env.pop("PYTHONUNBUFFERED", None)  # with it print() does not keep its text
    if kind == "/dev/full":
        out = os.open("/dev/full", os.O_WRONLY)
    else:
        closed, out = os.pipe()
        os.close(closed)
    try:
        return subprocess.run(argv, cwd=cwd, env=env, stdin=subprocess.DEVNULL, stdout=out,
                              stderr=subprocess.DEVNULL).returncode
    finally:
        os.close(out)


def main():
    base = tempfile.mkdtemp(prefix="methylGrapherC_stdout_")
    mismatches = compared = 0
    try:
        for n, (name, args) in enumerate(COMMANDS):
            if not args and sys.version_info[:2] >= (3, 14):
                print("skipped  %s: methylGrapherC cannot be told the version of this Python" % name)
                continue
            c_args = args[:1] + ["-python_version", VERSION] + args[1:] if args else []
            for kind in ("/dev/full", "a pipe nobody reads"):
                tag = "%d%s" % (n, kind[1])
                py = status([sys.executable, os.path.join(ORIGINAL, "main.py")] + args, directory(base, "py" + tag), kind)
                c = status([PROGRAM] + c_args, directory(base, "c" + tag), kind)
                compared += 1
                if py == c:
                    print("ok       %s, standard output on %s: exit status %d" % (name, kind, py))
                else:
                    mismatches += 1
                    print("MISMATCH %s, standard output on %s: python %d, methylGrapherC %d" % (name, kind, py, c))
    finally:
        shutil.rmtree(base, ignore_errors=True)
    print("DONE %d runs compared, %d mismatches (python %s)" % (compared, mismatches, VERSION))
    sys.exit(1 if mismatches else 0)


main()
