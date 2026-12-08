#!/usr/bin/env python3
"""Write the test cases of run_cases.sh:   make_cases.py [--scale[=<factor>]] <cases_dir> [<name prefix>...]

Without --scale the usual set is written; with it only the few cases of cases_scale.py, whose
inputs are tens of megabytes (<factor> times that: 0.02 writes small ones, to try them)."""
import importlib
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cases_lib  # noqa: E402

args = sys.argv[1:]
scale = None
if args and (args[0] == "--scale" or args[0].startswith("--scale=")):
    scale = float(args[0][8:] or 1)
    del args[0]
if not args or args[0].startswith("-"):
    sys.exit(__doc__)
for module in ("cases_cli", "cases_mergegaf", "cases_fastq", "cases_prepare", "cases_cpg"):
    if os.path.exists(os.path.join(cases_lib.HERE, module + ".py")):
        importlib.import_module(module)
if scale is not None:
    usual = list(cases_lib.CASES)
    importlib.import_module("cases_scale").add(scale)
    for name in usual:
        del cases_lib.CASES[name]
cases_lib.write_all(args[0], args[1:])
print("%d cases" % len(cases_lib.CASES))
stale = sorted(set(os.listdir(args[0])) - set(cases_lib.CASES))
if stale:
    print("not cases any more (remove them): " + " ".join(stale))
