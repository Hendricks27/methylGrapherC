#!/usr/bin/env python3
"""Compare the Python-compatible arithmetic of methylGrapherC (src/pynum.c) with Python itself.

    check_pynum.py <path to build/pynum_tool> [methylGrapher src dir]

Checked: str(float) for methylation levels and for arbitrary doubles, sum() of three floats,
heterozygous_prob(), the quality-to-probability table and int(). With the second argument the
functions are taken from methylGrapher's own mcall.py and utility.py; without it, from the
copies below.

sum() exists in two forms (Python 3.12 changed it for floats). The form of the interpreter
running this script is compared with its own sum(); the other form with the same steps written
out in Python. Running the script once with an old and once with a new Python compares both
forms with a real sum().
"""
import os
import sys
import math
import random
import struct
import subprocess

TOOL = sys.argv[1]
SRC = sys.argv[2] if len(sys.argv) > 2 else None


def heterozygous_prob(n, k):
    # verbatim from methylGrapher's mcall.py
    if k > n - k:  # Take advantage of symmetry
        k = n - k
    result = 1
    for i in range(1, k + 1):
        result = result * (n - i + 1) // i

    for d in range(n):
        if result % 2 == 0 or result > 1e40:
            result = result // 2
        else:
            result = result / 2

    return result


def phred_to_prob(qual_char):
    # utility.phred_lookup_prob
    return 10 ** (-((ord(qual_char) - 33) / 10.0))


if SRC:
    sys.path.insert(0, SRC)
    import mcall
    import utility
    heterozygous_prob = mcall.heterozygous_prob
    phred_to_prob = utility.phred_to_prob

failures = 0


def run(args, text=""):
    return subprocess.run([TOOL] + args, input=text.encode(), stdout=subprocess.PIPE, check=True).stdout.decode().split("\n")[:-1]


def bits(x):
    return "%016x" % struct.unpack("<Q", struct.pack("<d", float(x)))[0]


def report(name, count, bad, examples):
    global failures
    failures += bad
    print(f"{'ok      ' if not bad else 'MISMATCH'} {name}: {count} values, {bad} different", flush=True)
    for example in examples[:5]:
        print("        ", example)


# ---- str(float): methylation levels ----------------------------------------------------
MAX_COVERAGE = 1500
got = run(["ratios", str(MAX_COVERAGE)])
bad, examples, i = 0, [], 0
for coverage in range(1, MAX_COVERAGE + 1):
    for methylated in range(coverage + 1):
        want = f"{methylated / coverage}"
        if got[i] != want:
            bad += 1
            examples.append(f"{methylated}/{coverage}: python {want}, C {got[i]}")
        i += 1
report(f"str(m / c) for every coverage up to {MAX_COVERAGE}", i, bad + (len(got) != i), examples)

# ---- str(float): arbitrary doubles -------------------------------------------------------
rng = random.Random(20261202)
values = [0.0, -0.0, 1.0, 0.5, 0.1, 1e-4, 9.999e-5, 1e-5, 1e15, 1e16, 9999999999999998.0, 1e17, 1e22, 1e23, 5e-324, 2.5e-323,
          2.2250738585072014e-308, 1.7976931348623157e308, float("inf"), float("-inf"), 123456789.125, 1 / 3, 2 / 3, 0.3]
for exponent in range(-1074, 1024):                    # powers of two and their neighbours
    x = math.ldexp(1.0, exponent)
    values += [x, math.nextafter(x, 0.0), math.nextafter(x, math.inf)] if hasattr(math, "nextafter") else [x]
for exponent in range(-323, 309):                      # powers of ten and their neighbours
    x = float(f"1e{exponent}")
    values += [x, x * (1 - 2 ** -53), x * (1 + 2 ** -52)]
for _ in range(300000):                                # any bit pattern
    pattern = rng.getrandbits(64)
    x = struct.unpack("<d", struct.pack("<Q", pattern))[0]
    if x == x:
        values.append(x)
for _ in range(150000):                                # likelihood-like: products of probabilities, normalised
    a = math.prod(10 ** -rng.uniform(2, 4) for _ in range(rng.randint(1, 40)))
    b = math.prod(1 - 10 ** -rng.uniform(2, 4) for _ in range(rng.randint(1, 40))) * rng.random()
    values += [a, b, a / (a + b) if a + b else 0.0, b / (a + b) if a + b else 0.0]
for _ in range(100000):                                # short decimals
    values.append(float(f"{rng.randint(1, 99999)}e{rng.randint(-30, 30)}"))
got = run(["repr"], "\n".join(bits(x) for x in values) + "\n")
bad, examples = 0, []
for x, text in zip(values, got):
    if str(x) != text:
        bad += 1
        examples.append(f"{x.hex()}: python {x!s}, C {text}")
report("str(x) for powers of two and ten, random bit patterns, likelihoods, short decimals", len(values), bad + (len(got) != len(values)), examples)

# ---- sum() -------------------------------------------------------------------------------
compensated = sys.version_info >= (3, 12)
triples = []
for _ in range(400000):
    kind = rng.random()
    if kind < 0.4:      # similar sizes: the cases where the two ways of adding differ
        base = 10 ** rng.uniform(-300, 0)
        triple = [base * rng.random() for _ in range(3)]
    elif kind < 0.8:    # the sizes of likelihoods
        triple = [10 ** -rng.uniform(0, 320) * rng.random() for _ in range(3)]
    else:
        triple = [struct.unpack("<d", struct.pack("<Q", rng.getrandbits(64) & 0x7FEFFFFFFFFFFFFF))[0] * 1e-10 for _ in range(3)]
    triples.append(triple)
triples += [[0.0, 0.0, 0.0], [1 / 3, 1 / 3, 1 / 3], [1e308, 1e308, 1e308], [5e-324, 5e-324, 5e-324], [1.0, 1e-16, 1e-16], [1e-16, 1.0, -1.0]]


def one_after_the_other(values):
    # sum() before Python 3.12
    total = 0.0 + values[0]
    for x in values[1:]:
        total += x
    return total


def compensated_sum(values):
    # sum() from Python 3.12 on: Neumaier's method, as in CPython's bltinmodule.c
    total = 0.0 + values[0]
    c = 0.0
    for x in values[1:]:
        t = total + x
        if abs(total) >= abs(x):
            c += (total - t) + x
        else:
            c += (x - t) + total
        total = t
    if c and math.isfinite(c):
        total += c
    return total


text = "\n".join(" ".join(bits(x) for x in t) for t in triples) + "\n"
two_forms_differ = sum(bits(one_after_the_other(t)) != bits(compensated_sum(t)) for t in triples)
for mode, name, written_out in (("1", "compensated", compensated_sum), ("0", "one after the other", one_after_the_other)):
    got = run(["sum", mode], text)
    native = compensated == (mode == "1")
    bad, examples = 0, []
    for t, answer in zip(triples, got):
        want = sum(t) if native else written_out(t)
        if bits(want) != answer:
            bad += 1
            examples.append(f"{t}: python {want!r}, C bits {answer}")
        if native and bits(written_out(t)) != bits(want):
            bad += 1
            examples.append(f"{t}: the steps written out in this script do not give sum()")
    against = f"sum() of Python {sys.version_info[0]}.{sys.version_info[1]}" if native else "the same steps written out in Python"
    report(f"sum of three floats, {name}, against {against} (the two forms differ for {two_forms_differ} of the triples)",
           len(triples), bad + (len(got) != len(triples)), examples)

# ---- heterozygous_prob() ----------------------------------------------------------------
pairs = [(n, k) for n in range(0, 151) for k in range(0, n + 1)]
pairs += [(n, k) for n in (200, 255, 256, 257, 300, 511, 512, 1000, 1023, 1024, 1025, 1100, 2000, 4097) for k in (0, 1, 2, 3, n // 3, n // 2, n - 1, n)]
for _ in range(3000):
    n = rng.choice([rng.randint(1, 400), rng.randint(1, 5000), rng.randint(1, 30000)])
    k = min(n, rng.choice([rng.randint(0, 5), rng.randint(0, 170), rng.randint(0, min(n, 400))]))
    pairs.append((n, rng.choice([k, n - k])))
pairs += [(n, k) for n in (200000, 10 ** 6, 5 * 10 ** 6) for k in (0, 1, 3, 160)]   # the Python loop runs n times: only a few of these
pairs += [(10 ** 9, 0), (10 ** 9, 1), (2 ** 31 - 1, 2), (4 * 10 ** 9, 3), (3000, 1500), (140, 70), (132, 66), (133, 66), (134, 67), (135, 67)]
got = run(["het"], "\n".join(f"{n} {k}" for n, k in pairs) + "\n")
bad, examples = 0, []
for (n, k), text in zip(pairs, got):
    if n >= 10 ** 8:
        # the Python loop would take minutes for these; after 1100 halvings the float is 0 anyway
        want = 0.0
    else:
        want = heterozygous_prob(n, k)
    if bits(want) != text:
        bad += 1
        examples.append(f"({n}, {k}): python {want!r}, C bits {text}")
report("heterozygous_prob(n, k)", len(pairs), bad + (len(got) != len(pairs)), examples)

# ---- phred_to_prob ------------------------------------------------------------------------
got = run(["phred"])
bad = sum(bits(phred_to_prob(chr(q))) != got[q - 33] for q in range(33, 127))
report("phred_to_prob for the quality characters 33..126", 94, bad, [])

# ---- int() --------------------------------------------------------------------------------
texts = ["0", "7", "-7", "+7", " 12 ", "\t12", "007", "1_000", "1__0", "_1", "1_", "", "-", "+", "1.0", "1e3", "0x10", "12a", "- 3",
         "999999999999999999", "1000000000000000000", "-1000000000000000000", "0" * 30 + "5", "9" * 40, "-" + "9" * 40, "1 2", "\x1c5\x1f",
         "+-1", "00", "-0", "5\x0b", "4_2_", "1_2_3"]
texts += [str(rng.randint(-10 ** 20, 10 ** 20)) for _ in range(2000)]
# CPython 3.11 and later (and patched earlier ones) refuse more than 4300 digits, leading zeros included;
# the tool is told which Python it is compared with
texts += ["0" * 4299 + "7", "0" * 4300 + "7", "9" * 4300, "9" * 4301, "-" + "0" * 4301, "1_" * 4299 + "1", "1_" * 4300 + "1"]
got = run(["int", "%d.%d.%d" % sys.version_info[:3]], "\n".join(texts) + "\n")
bad, examples = 0, []
for text, answer in zip(texts, got):
    try:
        value = int(text)
        want = f"ok {value}" if abs(value) < 10 ** 18 else f"huge {1 if value > 0 else -1}"
    except ValueError:
        want = "invalid"
    if want != answer:
        bad += 1
        examples.append(f"{text!r}: python {want}, C {answer}")
report("int(text)", len(texts), bad + (len(got) != len(texts)), examples)

print(f"DONE {failures} mismatches (Python {sys.version.split()[0]}{', methylGrapher functions from ' + SRC if SRC else ''})")
sys.exit(1 if failures else 0)
