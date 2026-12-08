#!/usr/bin/env python3
"""Compare methylGrapherC with methylGrapher's Python MethylCall on random inputs.

Each round builds a small random graph and a random alignment file that is rich in the
awkward cases (indels, clipped ends, reverse strands, paths that revisit a node, replaced
SNV nodes, mates of the same conversion type, low qualities, filtered records, records the
Python code silently skips, segment names methylGrapherC does not take, ...), runs both programs
with random options and compares graph.methyl, genotype.info.txt and the report as sets of
lines.

    compare_with_python.py <methylGrapherC> <methylGrapher src dir> [rounds] [seed]

The Python program is run with one thread, the only setting in which it is reproducible, by
the interpreter that runs this script. Python 3.12 changed how it adds floats, so with an
older interpreter methylGrapherC is told its version (-python_version); with 3.12 or later methylGrapherC runs
with its default. A round passes when the results are the same, or when methylGrapherC declines the
input (exit status 3) without having written anything. Only inputs with segment names that
are not numbers are expected to be declined; the test fails if much else is.
"""
import os
import sys
import json
import random
import shutil
import subprocess
import tempfile

MGCALL, ORIGINAL = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
ROUNDS = int(sys.argv[3]) if len(sys.argv) > 3 else 20
SEED = int(sys.argv[4]) if len(sys.argv) > 4 else 1
PY = sys.executable
PYTHON_VERSION = f"{sys.version_info[0]}.{sys.version_info[1]}"
# what makes methylGrapherC add floats like this interpreter: nothing from 3.12 on (its default)
MATCH_PYTHON = [] if sys.version_info >= (3, 12) else ["-python_version", PYTHON_VERSION]
# a source tree that has methylGrapher's own fast engine needs to be told to use the Python one
REFERENCE_ARGS = ["-t", "1"] + (["-engine", "python"] if os.path.exists(os.path.join(ORIGINAL, "fastcall.py")) else [])
UNSUPPORTED = 3
COMP = str.maketrans("ACGTN", "TGCAN")


def revcomp(seq):
    return seq.translate(COMP)[::-1]


def rand_seq(rng, n, alphabet="ACGT"):
    return "".join(rng.choice(alphabet) for _ in range(n))


def make_graph(rng, style, allow_empty):
    """Segments {id: sequence}; ids are plain integers, sometimes with gaps."""
    n = rng.choice([3, 8, 20, 60])
    graph = {}
    next_id = rng.choice([1, 1, 1, 0, 5, 100])
    for _ in range(n):
        kind = rng.random()
        if kind < 0.35:
            seq = rng.choice("ACGT")
        elif kind < 0.9:
            seq = rand_seq(rng, rng.randint(2, 60), "ACGT" if rng.random() < 0.9 else "ACGTN")
        else:
            seq = rand_seq(rng, rng.randint(100, 700))
        r = rng.random()
        if r < 0.03 and allow_empty:
            seq = ""   # a segment without bases
        elif r < 0.05:
            seq = "*"  # GFA's "sequence not stored"; treated as a one-letter sequence
        if style == "lowercase" and rng.random() < 0.2:
            seq = seq.lower() if rng.random() < 0.5 else seq[: len(seq) // 2] + seq[len(seq) // 2:].lower()
        graph[next_id] = seq
        next_id += 1 if rng.random() < 0.85 else rng.randint(2, 9)
    return graph


def make_replacements(rng, graph):
    """SNV node replacement table in the layout written by PrepareGenome."""
    singles = [i for i, s in graph.items() if len(s) == 1]
    table = {"CT": {}, "GA": {}}
    if len(singles) >= 2:
        for _ in range(rng.randint(0, len(singles))):
            a, b = rng.sample(singles, 2)
            table[rng.choice(["CT", "GA"])][str(a)] = str(b)
    return table


QUALS = "FFFFFFFFFFFF::::,,#5454?IJ~!"


def make_alignment(rng, graph, ids, repl, use_repl, name, rtype, anchor, style, genotype):
    # --- path ---
    k = rng.choice([1, 1, 1, 2, 2, 3, 4, 6, 12])
    if anchor is not None and rng.random() < 0.8:
        # stay near the mate so that both hit the same positions
        start = max(0, min(len(ids) - 1, anchor + rng.randint(-1, 1)))
        nodes = [ids[min(len(ids) - 1, start + j)] for j in range(k)]
        if rng.random() < 0.2:
            rng.shuffle(nodes)
    else:
        nodes = [rng.choice(ids) for _ in range(k)]
    if rng.random() < 0.1 and k > 1:
        nodes[-1] = nodes[0]  # revisit a node
    strand = rng.choice("><")
    orients = [strand if rng.random() < 0.9 else rng.choice("><") for _ in nodes]
    path = "".join(o + str(n) for o, n in zip(orients, nodes))
    eff = [int(repl.get(str(n), n)) if use_repl else n for n in nodes]
    pseq = "".join(graph[e] if o == ">" else revcomp(graph[e]) for e, o in zip(eff, orients))
    pl = len(pseq)
    # graph position behind every path position, so that all reads agree on the genotype of a site
    sites = []
    for e, o in zip(eff, orients):
        n = len(graph[e])
        sites.extend((e, t if o == ">" else n - 1 - t) for t in range(n))

    # --- aligned stretch of the path ---
    ps = rng.randrange(0, pl) if (pl and rng.random() < 0.85) else rng.choice([0, max(0, pl - 1)])
    alen = rng.randint(1, max(1, min(150, pl - ps)))
    if rng.random() < 0.03:
        alen += rng.randint(1, 5)  # runs past the end of the path: the record must be skipped
    ref = pseq[ps:ps + alen]

    read, cs, run, i = [], [], 0, 0
    error_rate = rng.choice([0.0, 0.01, 0.05, 0.15])

    def flush():
        nonlocal run
        if run:
            cs.append(f":{run}")
            run = 0

    def observed(base, site):
        # bisulfite: the read keeps the converted base, the alignment still counts a match
        if rtype == "C" and base == "C":
            return "C" if rng.random() < meth else "T"
        if rtype == "G" and base == "G":
            return "G" if rng.random() < meth else "A"
        if base in "CG":
            # the other read type sees the true base: evidence for a C>T / G>A variant
            state = genotype.get(site)
            if state is None:
                state = genotype[site] = rng.choices([0.004, 0.5, 0.97, 0.2], [80, 7, 9, 4])[0]
            r = rng.random()
            if r < state:
                return "T" if base == "C" else "A"
            if r > 0.985:
                return rng.choice("ACGTN")  # a third allele now and then
        return base

    meth = rng.choice([0.0, 0.1, 0.5, 0.9, 1.0])
    alphabet = "ACGT" if style != "iupac" else "ACGTNRYacgt"
    if ref and rng.random() < 0.12:
        ins = rand_seq(rng, rng.randint(1, 8))
        cs.append("+" + ins)
        read.append(ins)  # clipped start
    if rng.random() < 0.02 and ref:
        l = rng.randint(1, min(3, len(ref)))
        cs.append("-" + ref[:l])
        i = l  # leading deletion
    while i < len(ref):
        r = rng.random()
        if r < error_rate * 0.5:
            flush()
            b = rng.choice(alphabet + "N")
            cs.append("*" + (ref[i] if ref[i] in "ACGTN" else "N") + (b if b in "ACGTN" else "N"))
            read.append(b)
            i += 1
        elif r < error_rate * 0.7:
            flush()
            ins = rand_seq(rng, rng.randint(1, 5))
            cs.append("+" + ins)
            read.append(ins)
        elif r < error_rate * 0.9:
            flush()
            l = rng.randint(1, min(6, len(ref) - i))
            cs.append("-" + ref[i:i + l])
            i += l
        else:
            read.append(observed(ref[i], sites[ps + i] if ps + i < pl else None) if ref[i] in "ACGTN" else "N")
            run += 1
            i += 1
    flush()
    if ref and rng.random() < 0.15:
        ins = rand_seq(rng, rng.randint(1, 8))
        cs.append("+" + ins)
        if rng.random() < 0.7:
            read.append(ins)  # clipped end, with or without the bases inside the query interval
    if rng.random() < 0.02 and cs:
        cs.append("-" + rand_seq(rng, rng.randint(1, 3)))  # trailing deletion (shortens the query interval)
    read = "".join(read)
    cs = "".join(cs)
    if rng.random() < 0.01:
        cs = rng.choice([":0", "", "*AC", "-AC", cs + ":0", ":0" + cs])  # degenerate but parseable
    qual = "".join(rng.choice(QUALS) for _ in read)
    qlen = len(read)
    qstart, qend = 0, qlen
    if rng.random() < 0.03:
        qstart = rng.randint(0, 3)
    if rng.random() < 0.03:
        qend = max(0, qlen - rng.randint(0, 3))
    if rng.random() < 0.01:
        qend = qlen + rng.randint(1, 4)

    mapq = rng.choice([0, 0, 1, 5, 9, 10, 11, 20, 30, 59, 60, 60, 60, 60])
    matches = rng.choice([qlen, qlen, qlen, max(0, qlen - 3), rng.randint(0, 40)])
    tags = [f"AS:i:{rng.randint(-5, 160)}", f"bq:Z:{qual}", f"cs:Z:{cs}", "dv:f:0.01"]
    if rng.random() < 0.9:
        tags.append("pd:b:1")
    tags += [f"ri:i:{rng.randint(1, 2)}", f"os:Z:{read}", f"rc:Z:{'CT' if rtype == 'C' else 'GA'}"]
    r = rng.random()
    if r < 0.04:
        tags.append("mp:i:1")
    elif r < 0.05:
        tags.append("mp:i:0")
    r = rng.random()
    if r < 0.004:
        tags = [t for t in tags if not t.startswith("cs:Z:")]  # silently skipped by the original code
    elif r < 0.008:
        tags = [t for t in tags if not t.startswith("os:Z:")]
    elif r < 0.012:
        tags = [t for t in tags if not t.startswith("rc:Z:")]
    elif r < 0.016:
        tags.append(f"cs:Z::{len(read)}")  # duplicated tag: the last one wins
    if rng.random() < 0.02:
        rng.shuffle(tags)
    path_end = ps + alen + rng.randint(0, 99)
    if rng.random() < 0.05:
        path_end = -rng.randint(1, 60)  # vg reports such values; the column is never used
    if rng.random() < 0.01:
        mapq = rng.choice([-1, "+7", "007"])
    if rng.random() < 0.01:
        matches = rng.choice([-3, "+30"])
    if rng.random() < 0.01:
        qend = -rng.randint(0, 3)  # counted from the end of the read, like a Python slice
    fields = [name, rng.choice([qlen, qlen, -qlen]), qstart, qend, "+", path, rng.choice([pl, pl, f"+{pl}"]), ps, path_end, matches,
              rng.choice([alen + rng.randint(0, 9), -5]), mapq] + tags
    return "\t".join(map(str, fields)) + "\n", ids.index(nodes[0])


def make_case(rng, wd, style):
    opts = {
        "cg_only": rng.choice("YN"),
        "genotyping_cytosine": rng.choice("YYN"),
        "discard_multimapped": rng.choice("YN"),
        "minimum_mapq": rng.choice([0, 10, 30]),
        "minimum_identity": rng.choice([0, 20, 20, 100]),
    }
    use_repl = opts["genotyping_cytosine"] == "Y"
    # PrepareGenome's CpG table (needed with cg_only + genotyping) cannot be built for a
    # graph that has a segment without bases, so such graphs only appear in the other modes.
    graph = make_graph(rng, style, allow_empty=not (opts["cg_only"] == "Y" and use_repl))
    ids = sorted(graph)
    repl = make_replacements(rng, graph)
    merged = {}
    for v in repl.values():
        merged.update(v)

    name_of = (lambda i: str(i)) if style != "named" else (lambda i: f"s{i + 100}")
    with open(f"{wd}/g.wl.gfa", "w") as fh:
        fh.write("H\tVN:Z:1.0\n")
        order = ids[:]
        if rng.random() < 0.2:
            rng.shuffle(order)
        for i in order:
            extra = "" if rng.random() < 0.5 else "\tSN:Z:chr1\tSO:i:5\tSR:i:0"
            fh.write(f"S\t{name_of(i)}\t{graph[i]}{extra}\n")
            if rng.random() < 0.05:
                # the same name again: the later record replaces the earlier one
                graph[i] = rand_seq(rng, max(1, len(graph[i])))
                fh.write(f"S\t{name_of(i)}\t{graph[i]}\n")
        for a, b in zip(ids, ids[1:]):
            if graph[a] and graph[b]:  # the CpG table of PrepareGenome cannot handle links of empty segments
                fh.write(f"L\t{name_of(a)}\t+\t{name_of(b)}\t+\t0M\n")
        fh.write(f"W\tsample\t0\tchr1\t0\t10\t>{name_of(ids[0])}\n")
    if rng.random() < 0.15 and not (opts["cg_only"] == "Y" and use_repl):
        # Text that is not ASCII but decodes (the Python engine reads the graph in text mode):
        # a comment line somewhere, a tag on a segment line, a byte order mark. Left out where
        # the CpG table of PrepareGenome is needed, whose parser is not part of this test.
        with open(f"{wd}/g.wl.gfa", "rb") as fh:
            gfa_lines = fh.read().split(b"\n")
        kind = rng.choice(["comment", "tag", "mark", "all"])
        note = rng.choice(["caf\u00e9", "\u20ac 12", "\U0001F600", "\u4e2d\u6587 \u00df", "\u00e9" * rng.randint(1, 40)]).encode()
        if kind in ("comment", "all"):
            gfa_lines.insert(rng.randrange(len(gfa_lines)), b"# " + note + b" x" * rng.randint(0, 20))
        if kind in ("tag", "all"):
            s_lines = [i for i, l in enumerate(gfa_lines) if l.startswith(b"S\t")]
            i = rng.choice(s_lines)
            gfa_lines[i] += b"\tco:Z:" + note
        if kind in ("mark", "all"):
            gfa_lines[0] = b"\xef\xbb\xbf" + gfa_lines[0]
        with open(f"{wd}/g.wl.gfa", "wb") as fh:
            fh.write(b"\n".join(gfa_lines))
    with open(f"{wd}/g.wl.node.replacement.json", "w") as fh:
        if style == "named":
            repl = {k: {name_of(int(a)): name_of(int(b)) for a, b in v.items()} for k, v in repl.items()}
        layout = rng.random()
        if layout < 0.6:
            json.dump(repl, fh, indent=4)  # as written by PrepareGenome
        elif layout < 0.8:
            json.dump(repl, fh)
        else:
            # same content, but not the plain layout: an extra empty group whose name needs an escape
            extra = dict(repl)
            extra["note\n"] = {}
            json.dump(extra, fh, indent=rng.choice([None, 1]))

    groups = rng.choice([1, 40, 400, 1500, 4000])
    lines = []
    genotype = {}
    for gi in range(groups):
        name = f"A00118:{rng.randint(1, 9)}:{gi}" if rng.random() < 0.97 else f"dup{gi // 2}"
        shape = rng.random()
        types = ["C", "G"] if shape < 0.75 else rng.choice([["C"], ["G"], ["C", "C"], ["G", "G"], ["C", "G", "C"]])
        anchor = None
        for rtype in types:
            line, anchor = make_alignment(rng, graph, ids, merged, use_repl, name, rtype, anchor, style, genotype)
            lines.append(line)
    if style == "named":
        import re
        fixed = []
        for l in lines:
            f = l.split("\t")
            f[5] = re.sub(r"\d+", lambda m: name_of(int(m.group(0))), f[5])
            fixed.append("\t".join(f))
        lines = fixed
    content = "".join(lines)
    if content and rng.random() < 0.1:
        content = content[:-1]  # no newline at the end of the file
    with open(f"{wd}/alignment.gaf", "w") as fh:
        fh.write(content)
    return opts


def run(program, wd, opts, extra, env=None):
    out = os.path.join(wd, "out")
    shutil.rmtree(out, ignore_errors=True)
    os.makedirs(out)
    os.symlink(f"{wd}/alignment.gaf", f"{out}/alignment.gaf")
    cmd = program + ["methylcall", "-index_prefix", f"{wd}/g", "-work_dir", out]
    for k, v in opts.items():
        cmd += [f"-{k}", str(v)]
    cmd += extra
    e = dict(os.environ)
    e.update(env or {})
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=e, cwd=out)
    res = {"rc": p.returncode, "stderr": p.stderr.decode(errors="replace")}
    for f in ("graph.methyl", "genotype.info.txt"):
        fp = f"{out}/{f}"
        res[f] = sorted(open(fp).readlines()) if os.path.exists(fp) else None
    rp = f"{out}/report.txt"
    res["report"] = open(rp).read() if os.path.exists(rp) else None
    res["leftover"] = sorted(x for x in os.listdir(out) if x.endswith(".tmp"))
    return res


def main():
    rng = random.Random(SEED)
    base = tempfile.mkdtemp(prefix="methylGrapherC_compare_")
    failures = 0
    stats = {"methyl": 0, "geno": 0, "declined": 0, "compared": 0, "declined although the names are numbers": 0}
    for rnd in range(ROUNDS):
        wd = os.path.join(base, f"r{rnd}")
        os.makedirs(wd)
        style = rng.choice(["plain"] * 6 + ["lowercase", "iupac", "named"])
        opts = make_case(rng, wd, style)
        cpg_needed = opts["cg_only"] == "Y" and opts["genotyping_cytosine"] == "Y"
        if cpg_needed:
            # cytosine_CG_validation() needs the CpG table of PrepareGenome
            subprocess.run([PY, "-c", "import sys; sys.path.insert(0, sys.argv[1]); import utility; "
                            "utility.get_all_cpg_from_graph(sys.argv[2], sys.argv[3])",
                            ORIGINAL, f"{wd}/g.wl.gfa", f"{wd}/g.cpg.tsv"], check=True)
        expect = run([PY, f"{ORIGINAL}/main.py"], wd, opts, REFERENCE_ARGS)
        tune = {
            "MGCALL_CHUNK_BYTES": str(rng.choice([1, 300, 5000, 100000, 0])),
            "MGCALL_BUCKET_BITS": str(rng.choice([4, 6, 9, 14, 0])),
            "MGCALL_PASS_BYTES": str(rng.choice([1, 150, 4000, 0])),
            "MGCALL_RATIO_TABLE": str(rng.choice([1, 3, 40, 0])),
        }
        threads = rng.choice([1, 2, 3, 7])
        got = run([MGCALL], wd, opts, ["-t", str(threads)] + MATCH_PYTHON, tune)
        declined = got["rc"] == UNSUPPORTED
        if declined:
            stats["declined"] += 1
            # nothing may have been written
            ok = got["graph.methyl"] is None and got["genotype.info.txt"] is None and got["report"] is None and not got["leftover"]
            if style != "named":
                stats["declined although the names are numbers"] += 1
                reason = [l for l in got["stderr"].splitlines() if "not supported:" in l]
                print(f"  note: round {rnd} declined: {reason[0][:160] if reason else '?'}")
        else:
            stats["compared"] += 1
            ok = (got["rc"] == 0 and expect["rc"] == 0
                  and got["graph.methyl"] == expect["graph.methyl"]
                  and got["genotype.info.txt"] == expect["genotype.info.txt"]
                  and got["report"] == expect["report"]
                  and not got["leftover"]
                  and style != "named")
        if expect["graph.methyl"]:
            stats["methyl"] += len(expect["graph.methyl"])
        if expect["genotype.info.txt"]:
            stats["geno"] += len(expect["genotype.info.txt"])
        if ok:
            shutil.rmtree(wd)
        else:
            failures += 1
            print(f"MISMATCH round {rnd} style={style} opts={opts} threads={threads} tune={tune} dir={wd}")
            for f in ("graph.methyl", "genotype.info.txt"):
                a, b = expect[f], got[f]
                if a != b:
                    sa, sb = set(a or []), set(b or [])
                    print(f"  {f}: python {None if a is None else len(a)} lines, methylGrapherC {None if b is None else len(b)} lines")
                    for l in sorted(sa - sb)[:4]:
                        print("    only python:", l.rstrip())
                    for l in sorted(sb - sa)[:4]:
                        print("    only methylGrapherC:", l.rstrip())
            if expect["report"] != got["report"]:
                print("  report differs:", repr(expect["report"]), repr(got["report"]))
            if got["rc"] or expect["rc"]:
                print("  rc", expect["rc"], got["rc"], got["stderr"][-600:])
            if got["leftover"]:
                print("  leftover temporary files:", got["leftover"][:5])
        if (rnd + 1) % 25 == 0:
            print(f"round {rnd + 1}: {failures} mismatches so far; {stats}", flush=True)
    print(f"DONE rounds={ROUNDS} seed={SEED} mismatches={failures} "
          f"compared: {stats['methyl']} methylation lines, {stats['geno']} genotype lines "
          f"in {stats['compared']} rounds; methylGrapherC declined {stats['declined']} rounds (python {PYTHON_VERSION})")
    if stats["declined although the names are numbers"] * 20 > ROUNDS:
        failures += 1
        print("FAILED: methylGrapherC declined more than 5% of the rounds whose input it is expected to take")
    if not failures:
        shutil.rmtree(base, ignore_errors=True)
    sys.exit(1 if failures else 0)


main()
