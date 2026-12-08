#!/usr/bin/env python3
"""The two ways Python adds three floats, from input file to result file.

The three genotype likelihoods of a site are divided by their sum, and sum() carries a
correction term since Python 3.12. For about one site in two thousand that changes a printed
digit. Random inputs rarely contain such a site, so this test builds an input that is full of
them and checks that

  - methylGrapherC, told the version of the interpreter running this script, writes what the Python
    program writes here;
  - methylGrapherC, told a version on the other side of 3.12, writes something else for those sites
    (otherwise this test would prove nothing);
  - methylGrapherC without -python_version agrees with Python 3.12 and later.

    sum_modes.py <methylGrapherC> <methylGrapher src dir>
"""
import os
import sys
import random
import shutil
import tempfile
import subprocess

MGCALL, ORIGINAL = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
PY = sys.executable
THIS = f"{sys.version_info[0]}.{sys.version_info[1]}"
NEW_SUM = sys.version_info >= (3, 12)
OTHER = "3.11" if NEW_SUM else "3.12"
sys.path.insert(0, ORIGINAL)
import mcall  # noqa: E402
import utility  # noqa: E402

rng = random.Random(4)
QUALITIES = "5:?FIJ"  # phred 20, 25, 30, 37, 40, 41
SENSITIVE, ORDINARY = 60, 200


def compensated(values):
    # sum() from Python 3.12 on
    total, c = 0.0 + values[0], 0.0
    for x in values[1:]:
        t = total + x
        if abs(total) >= abs(x):
            c += (total - t) + x
        else:
            c += (x - t) + total
        total = t
    return total + c if c else total


def both_ways(ref_qualities, converted_qualities):
    """What merge_genotype_func() prints for a site, adding one after the other and with the correction term."""
    l = [1 / 3, 1 / 3, 1 / 3]
    for q in ref_qualities:
        l[1] *= utility.phred_to_prob(q)
        l[0] *= (1 - utility.phred_to_prob(q))
    for q in converted_qualities:
        l[1] *= (1 - utility.phred_to_prob(q))
        l[0] *= utility.phred_to_prob(q)
    l[2] *= mcall.heterozygous_prob(len(ref_qualities) + len(converted_qualities), len(ref_qualities))
    result = []
    for total in ((0.0 + l[0] + l[1]) + l[2], compensated(l)):
        total = total or 1
        n = [x / total for x in l]
        result.append((n[1] > n[0] and n[1] > n[2], "\t".join(map(str, n))))
    return result


sites, tried = [], 0
while len(sites) < SENSITIVE:
    tried += 1
    ref = [rng.choice(QUALITIES) for _ in range(rng.randint(1, 3))]
    converted = [rng.choice(QUALITIES) for _ in range(rng.randint(8, 40))]
    (reported_old, text_old), (reported_new, text_new) = both_ways(ref, converted)
    if reported_old and reported_new and text_old != text_new:
        sites.append((ref, converted))
for _ in range(ORDINARY):
    sites.append(([rng.choice(QUALITIES) for _ in range(rng.randint(0, 3))], [rng.choice(QUALITIES) for _ in range(rng.randint(3, 40))]))
print(f"{tried} random sites tried to find {SENSITIVE} whose printed likelihoods depend on the way of adding")

wd = tempfile.mkdtemp(prefix="methylGrapherC_sum_")
with open(f"{wd}/g.wl.gfa", "w") as fh:
    for i in range(len(sites)):
        fh.write(f"S\t{i + 1}\tAACAA\n")  # one cytosine, at position 2
with open(f"{wd}/g.wl.node.replacement.json", "w") as fh:
    fh.write('{"CT": {}, "GA": {}}')
with open(f"{wd}/alignment.gaf", "w") as fh:
    n = 0
    for i, (ref, converted) in enumerate(sites):
        # reads of the G-to-A kind give genotype evidence at a cytosine: C is the reference base, T the converted one
        for base, qualities in (("C", ref), ("T", converted)):
            for q in qualities:
                n += 1
                fh.write("\t".join([f"r{n}", "5", "0", "5", "+", f">{i + 1}", "5", "0", "5", "100", "5", "60", "AS:i:5",
                                    f"bq:Z:FF{q}FF", "cs:Z::5", f"os:Z:AA{base}AA", "rc:Z:GA"]) + "\n")


def run(program, extra):
    out = f"{wd}/out"
    shutil.rmtree(out, ignore_errors=True)
    os.makedirs(out)
    os.symlink(f"{wd}/alignment.gaf", f"{out}/alignment.gaf")
    p = subprocess.run(program + ["methylcall", "-index_prefix", f"{wd}/g", "-work_dir", out, "-cg_only", "N", "-genotyping_cytosine", "Y"] + extra,
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE, cwd=out)
    result = {"rc": p.returncode}
    for name in ("graph.methyl", "genotype.info.txt"):
        result[name] = sorted(open(f"{out}/{name}").readlines()) if os.path.exists(f"{out}/{name}") else None
    result["report"] = open(f"{out}/report.txt").read() if os.path.exists(f"{out}/report.txt") else None
    return result


reference_args = ["-t", "1"] + (["-engine", "python"] if os.path.exists(os.path.join(ORIGINAL, "fastcall.py")) else [])
python = run([PY, f"{ORIGINAL}/main.py"], reference_args)
failures = 0
print(f"python {THIS}: status {python['rc']}, {len(python['genotype.info.txt'] or [])} genotype lines")
for label, extra, must_agree in ((f"-python_version {THIS}", ["-python_version", THIS], True),
                                 (f"-python_version {OTHER}", ["-python_version", OTHER], False),
                                 ("no -python_version", [], NEW_SUM)):
    got = run([MGCALL], ["-t", "3"] + extra)
    a, b = set(python["genotype.info.txt"] or []), set(got["genotype.info.txt"] or [])
    different = len(a - b)
    rest_same = got["rc"] == 0 and got["graph.methyl"] == python["graph.methyl"] and got["report"] == python["report"] and len(a) == len(b)
    if must_agree:
        ok = rest_same and different == 0
        verdict = "the same as python" if different == 0 else f"{different} genotype lines differ from python"
    else:
        ok = rest_same and different >= SENSITIVE
        verdict = f"{different} genotype lines differ from python, at least {SENSITIVE} expected"
    failures += not ok
    print(f"{'ok      ' if ok else 'MISMATCH'} methylGrapherC {label}: {verdict}")
shutil.rmtree(wd, ignore_errors=True)
print(f"DONE {failures} mismatches (python {THIS})")
sys.exit(1 if failures else 0)
