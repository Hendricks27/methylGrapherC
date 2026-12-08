"""Cases that cross what the usual cases and the toy example do not reach: a buffer that has to grow,
a line of megabytes, a file read in several pieces, more entries than a table has room for at first,
counts that do not fit in 32 bits.

They take minutes and gigabytes, so they are not part of the usual set: make_cases.py --scale writes them.
A factor below 1 writes the same kinds of cases smaller, to try them; only at 1 is it checked that the
sizes are what they are meant to be.

MethylCall runs with one thread here, as in the usual cases (with more, the Python program does not give
the same lines in every run); scale_threads.sh then runs the C program with several threads on the same
inputs."""
import json
import random

import cases_cpg as C
import cases_fastq as F
import cases_mergegaf as M
import cases_prepare as P
from cases_lib import gzipped

TIMEOUT = 3600
EMPTY_TABLE = '{\n    "CT": {},\n    "GA": {}\n}'
CONTEXTS = ("CG", "CHG", "CHH")
QUALITIES = "IIIIIIIIF:#,"
SPACES = ("", " ", "\t", "\n", "\r\n", "  ", "\n    ")
# values of a table of replaced segments that are not the name of a segment
VALUES = ('5', '-3', '2.5e-3', '0', '-0.0', '1E+2', 'null', 'true', 'false', '[]', '{}', '[1, [2, [3, {"a": [null]}]]]',
          '{"a": {"b": {"c": ["d", 1.5]}}}', r'"a\n\t\"\\\/b"', r'"\ud83d\ude00"', '""', '"x5"', '"007"', '"12345678901"', r'"\u0031\u0032"')


class Scale:
    """how much of the full size is written"""

    def __init__(self, factor):
        self.factor = factor
        self.full = factor == 1

    def count(self, n, least):
        """n things at full size, and never fewer than least"""
        return max(int(n * self.factor), least)

    def size(self, n):
        """n bytes at full size"""
        return n if self.full else max(int(n * self.factor), 200)


# ---- text at random (always the same) ----
def letters(rng, n, alphabet="ACGT"):
    """n letters of the alphabet at random (quickly: megabytes are wanted)"""
    if n <= 0:
        return ""
    table = bytes(ord(alphabet[i % len(alphabet)]) for i in range(256))
    return rng.getrandbits(8 * n).to_bytes(n, "little").translate(table).decode("ascii")


def line_of(make, total, rng):
    """the line make(filler) with as much filler as makes it total bytes long"""
    return make(letters(rng, total - len(make(""))))


def distinct(rng, k, below):
    """k different numbers from 1 to below - 1"""
    out = []
    while len(out) < k:
        v = rng.randrange(1, below)
        if v not in out:
            out.append(v)
    return out


def spread(fillers, hits):
    """the entries of fillers with those of hits between them, evenly"""
    out, step, h = [], max(len(fillers) // (len(hits) + 1), 1), 0
    for i, entry in enumerate(fillers):
        out.append(entry)
        if (i + 1) % step == 0 and h < len(hits):
            out.append(hits[h])
            h += 1
    out.extend(hits[h:])
    return out


def methyl_line(seg, pos, strand, context, unmet, met):
    """a line of graph.methyl"""
    cov = unmet + met
    return "%s\t%d\t%s\t%s\t%d\t%d\t%d\t%s\n" % (seg, pos, strand, context, unmet, met, cov, met / cov if cov else 0)


# =====================================================================================
# PrepareGenome
# =====================================================================================
def lambda_genome(rng, n, width=70):
    seq = letters(rng, n)
    return ">J02459.1 Escherichia phage Lambda, complete genome\n" + "".join(seq[i:i + width] + "\n" for i in range(0, n, width))


def long_lines_graph(rng, sc):
    """A few segments, and every kind of line once with megabytes in it: sequences (of the reference and not, in capitals
    and not), a comment, a tag of a link, a walk. Two sites are such that the trimmed graphs lose a segment each."""
    size, repeat = sc.size, sc.count(200000, 3)
    offset = [0]

    def ref(name, seq):
        text = P.S(name, seq, *P.hg("chr1", offset[0]))
        offset[0] += len(seq)
        return text

    return "".join([
        P.HEAD,
        ref(1, letters(rng, size(3000000)) + "C"),
        ref(2, "C"), P.S(3, "T"),
        ref(4, "G" + letters(rng, size(1200000)) + "C"),
        ref(5, "G"), P.S(6, "A"),
        ref(7, letters(rng, size(600000)).lower()),
        "# " + letters(rng, size(2500000), "ACGT acgt,;") + "\n",
        P.S(8, letters(rng, size(700000), "ACGTN")),
        P.L(1, "+", 2, "+"), P.L(1, "+", 3, "+"), P.L(2, "+", 4, "+"), P.L(3, "+", 4, "+"),
        P.L(4, "+", 5, "+"), P.L(4, "+", 6, "+"), P.L(5, "+", 7, "+"), P.L(6, "+", 7, "+"),
        P.L(7, "+", 8, "+", "*"), P.L(8, "-", 1, "+"), P.L(7, "+", 1, "+"),
        P.L(1, "+", 4, "+", "0M", "xx:Z:" + letters(rng, size(1500000))),
        P.W(">1>2>4>5>7", hap="1", end="5"), P.W(">1>3>4>6>7>8", hap="2", end="6"),
        P.W(">1>3>4>6>7" * repeat, sample="loop", hap="0", end=str(5 * repeat))])


def prepare(sc):
    rng = random.Random(4101)
    # half a million short segments of one chromosome, links between any two of them, walks of megabytes
    graph = P.random_graph(41, sc.count(200000, 50), "numbers", "grouped", 1, cross_links=True)
    if sc.full:
        assert graph.count("\nS\t") > 1 << 18 and len(graph) > 32 << 20, (graph.count("\nS\t"), len(graph))
    P.four("scale_one_chromosome", graph, lp=lambda_genome(rng, 48502), timeout=TIMEOUT)
    # names that are numbers far from each other, the lines of the segments and of the links in no order
    P.four("scale_scattered", P.random_graph(42, sc.count(80000, 50), "scattered", "shuffled", 4), timeout=TIMEOUT)
    P.four("scale_long_lines", long_lines_graph(rng, sc), lp=lambda_genome(rng, sc.size(1500000), width=sc.size(1500000)),
           timeout=TIMEOUT)


# =====================================================================================
# Align: the reads, and the stand-in for vg makes up their alignments
# =====================================================================================
def reads(rng, lengths):
    """(bases, qualities) of reads of these lengths"""
    total = sum(lengths)
    seq = letters(rng, total, "ACGT" * 15 + "N")
    qual = letters(rng, total, QUALITIES)
    out, at = [], 0
    for n in lengths:
        out.append((seq[at:at + n], qual[at:at + n]))
        at += n
    return out


def fastq(records, mate):
    return "".join("@scale.%d %d:N:0:GATTACA\n%s\n+\n%s\n" % (k, mate, seq, qual) for k, (seq, qual) in enumerate(records))


def unaligned_by_fakevg(k, n, conv, seq):
    """whether fakevg prints no alignment for read k of n (it does that for one name in thirteen)"""
    name = "scale.%d_%s_%d_%s" % (k, conv, (k + 1) % 1000 if k < n - 1 else 1, seq)
    h = 7
    for ch in name.encode("ascii"):
        h = (h * 31 + ch) % 1000003
    return h % 13 == 0


def long_reads(seed, lengths, conv):
    """reads of these lengths that fakevg aligns, all of them: those of the first seed that gives such"""
    while True:
        records = reads(random.Random(seed), lengths)
        if not any(unaligned_by_fakevg(k, len(records), conv, seq) for k, (seq, _) in enumerate(records)):
            return records
        seed += 1


def align(sc):
    rng = random.Random(4102)
    size = sc.size

    def many(n):
        return reads(rng, [rng.randrange(60, 141) for _ in range(n)])

    pairs = sc.count(120000, 300)
    F.align_case("scale_pe", r1=fastq(many(pairs), 1), r2=fastq(many(pairs), 2), timeout=TIMEOUT)
    F.align_case("scale_se_gz_nondirectional_compress_t4", r1=gzipped(fastq(many(sc.count(100000, 300)), 1)), fq1="r1.fq.gz",
                 opts=["-compress", "Y", "-directional", "N", "-t", "4"], unordered=["wd/alignment.gaf"], timeout=TIMEOUT)
    # reads of megabytes: the name of a converted read holds its bases, and a line of vg holds that name (twice for a pair);
    # the lengths lie around the sizes at which a line no longer fits into a buffer that is doubled from a megabyte
    r1 = long_reads(4120, [size(524287), size(1048576), size(2097153), 150, size(2600000)], "C2T")
    r2 = long_reads(4130, [size(524289), size(1048575), size(2097152), 100, size(300000)], "G2A")
    F.align_case("scale_long_reads_pe", r1=fastq(r1, 1), r2=fastq(r2, 2), timeout=TIMEOUT)
    single = long_reads(4140, [size(524288), size(1048577), size(2097151), 80, size(1500000)], "C2T")
    F.align_case("scale_long_reads_se_gz", r1=gzipped(fastq(single, 1)), fq1="r1.fq.gz", timeout=TIMEOUT)


# =====================================================================================
# The lines of vg giraffe for read pairs, as they are in its output and in the temporary files
# =====================================================================================
def giraffe_record(name, n, path, start, mapq, score, qual, mate):
    return "%s\t%d\t0\t%d\t+\t%s\t%d\t%d\t%d\t%d\t%d\t%d\tAS:i:%d\tbq:Z:%s\tcs:Z::%d\tdv:f:0\t%s\tpd:b:1\n" % (
        name, n, n, path, start + n + 200, start, start + n, n, n, mapq, score, qual, n, mate)


def some_path(rng):
    return "".join(rng.choice("><") + str(rng.randrange(1, 5000)) for _ in range(rng.randrange(1, 4)))


def alignments_of(rng, name, n, qual, mate, unaligned):
    """the lines for one end of a read: one alignment, or several in the ways between which the program has to choose"""
    kind = rng.randrange(12)
    if kind == 0 and unaligned:
        return ["%s\t%d\t*\t*\t*\t*\t*\t*\t*\t*\t*\t255\n" % (name, n)]

    def record(path, mapq, score):
        return giraffe_record(name, n, path, rng.randrange(400), mapq, score, qual, mate)

    if kind < 6:  # one alignment
        return [record(some_path(rng), rng.choice((60, 60, 60, 30, 9, 0)), n)]
    if kind == 6:  # a better and a worse one
        lines = [record(some_path(rng), 60, n), record(some_path(rng), 30, n)]
        rng.shuffle(lines)
        return lines
    if kind == 7:  # the same line more than once
        return [record(some_path(rng), 60, n)] * rng.randrange(2, 4)
    if kind == 8:  # the same quality of the mapping, different scores
        lines = [record(some_path(rng), 60, score) for score in (n - 5, n, n - 9)]
        rng.shuffle(lines)
        return lines
    a, b, c = distinct(rng, 3, 5000)
    if kind == 9:  # as good as each other, and they share a segment
        return [record(">%d>%d" % (a, b), 60, n), record("<%d>%d" % (b, c), 60, n)]
    if kind == 10:  # as good as each other, and they share nothing: a read with more than one place
        return [record(">%d" % a, 60, n), record(">%d<%d" % (b, c), 60, n)]
    return [record(rng.choice((">7", ">7>8", "<8", ">9", ">7")), rng.choice((60, 60, 30)), rng.choice((n, n, n - 4)))
            for _ in range(rng.randrange(3, 6))]


def giraffe_lines(rng, pairs, number=None, unaligned=False, prefix="r"):
    """what vg giraffe prints for read pairs: the lines, those of a pair with the number of one temporary file in their names"""
    bases = letters(rng, 1 << 16)
    quals = letters(rng, 1 << 16, QUALITIES)
    out = []
    for k in range(pairs):
        num = rng.randrange(1000) if number is None else number
        ends = []
        for conv in ("C2T", "G2A"):
            n = rng.randrange(50, 151)
            at = rng.randrange((1 << 16) - n)
            ends.append(("%s%d_%s_%d_%s" % (prefix, k, conv, num, bases[at:at + n]), n, quals[at:at + n]))
        for (name, n, qual), tag, other in ((ends[0], "fn:Z:", ends[1][0]), (ends[1], "fp:Z:", ends[0][0])):
            out.extend(alignments_of(rng, name, n, qual, tag + other, unaligned))
    return out


def two_runs(rng, lines):
    """the lines as the two runs of vg giraffe would print them: each in one of the two, in their order"""
    runs = ([], [])
    for line in lines:
        runs[rng.getrandbits(1)].append(line)
    return "".join(runs[0]), "".join(runs[1])


def prepared_alignments(sc):
    """Align, where the stand-in for vg prints what is written here (a run with one file of reads has two runs of vg)"""
    rng = random.Random(4103)
    size = sc.size
    # megabytes for one of the thousand temporary files, and some lines for the others
    one = giraffe_lines(rng, sc.count(10000, 200), number=7)
    if sc.full:
        assert sum(map(len, one)) > 8 << 20, sum(map(len, one))
    lines = one + giraffe_lines(rng, sc.count(2000, 50), unaligned=True, prefix="q")
    rng.shuffle(lines)
    F.gaf_case("scale_one_file", *two_runs(rng, lines), timeout=TIMEOUT)

    def tagged(n, name, fields=None):
        """a line with a tag of n bytes"""
        return F.line(name, fields, extra=["xx:Z:" + letters(rng, size(n))])

    def exact(total, name, fields=None):
        """a line of total bytes, the end of the line counted"""
        return line_of(lambda x: F.line(name, fields, extra=["xx:Z:" + x]), size(total), rng)

    twice = tagged(1200000, "d_C2T_8_ACGT")
    c2t = [F.line("k_C2T_5_TTGA"),
           tagged(1100000, "a_C2T_5_ACGT"),
           F.line("l_C2T_5_TTGACC", {5: "<3"}),
           F.line("c_C2T_7_" + letters(rng, size(1500000))),   # the bases of the read are in its name
           F.line("m_C2T_7_AC"),
           twice,                                                # the same line from both runs
           exact((1 << 20) - 1, "e_C2T_9_ACGT", {5: ">1>2"}),    # as good as the one of the other run, and a segment is shared
           F.line("n_C2T_9_GGA"),
           exact(1 << 20, "f_C2T_10_ACGT", {5: ">4"}),           # as good as the one of the other run, nothing shared
           F.line("g_C2T_11_ACGT", {11: "30"}),                  # the long line of the other run is the better one
           tagged(3000000, "h_C2T_12_ACGT", {2: "*"}),           # a long line that is not an alignment
           F.line("o_C2T_12_T"),
           exact(1 << 19, "i_C2T_13_ACGT", {5: ">6>7"}),
           exact(1 << 22, "j_C2T_14_ACGT"),
           F.line("p_C2T_14_GG")]
    g2a = [tagged(2200000, "b_C2T_6_CCGG"),
           F.line("k_C2T_5_TTGA", {5: ">2"}),
           twice,
           F.line("m_C2T_7_AC", {11: "9"}),
           exact((1 << 20) + 1, "e_C2T_9_ACGT", {5: ">2>3"}),
           exact(1 << 21, "f_C2T_10_ACGT", {5: ">5"}),
           F.line("n_C2T_9_GGA"),
           tagged(4500000, "g_C2T_11_ACGT"),
           exact((1 << 19) + 1, "i_C2T_13_ACGT", {5: ">7>8"}),
           F.line("p_C2T_14_GG", {5: "<9"}, AS=7)]
    F.gaf_case("scale_long_lines", "".join(c2t), "".join(g2a), timeout=TIMEOUT)


# =====================================================================================
# mergegaf
# =====================================================================================
def merge(sc):
    rng = random.Random(4105)
    size = sc.size
    # four of the thousand files with megabytes, some with a few lines, the others empty
    files = {}
    for i in (0, 7, 500, 999):
        lines = giraffe_lines(rng, sc.count(7000, 100), number=i, prefix="r%d." % i)
        rng.shuffle(lines)
        files[i] = "".join(lines)
        if sc.full:
            assert len(files[i]) > 8 << 20, len(files[i])
    for i in [i for i in distinct(rng, 60, 999) if i not in files][:50]:
        files[i] = "".join(giraffe_lines(rng, 20, number=i, prefix="s%d." % i))
    M.gaf_case("scale_big_files", files, timeout=TIMEOUT)
    M.gaf_case("scale_big_files_t6", files, args=["mergegaf", "-work_dir", "wd", "-t", "6"], unordered=["wd/alignment.gaf"],
               timeout=TIMEOUT)

    def exact(total, name, **kw):
        """a line of total bytes, the end of the line counted"""
        return line_of(lambda x: M.aln(name, extra=["xx:Z:" + x], **kw), size(total), rng)

    twice = M.aln("c", extra=["xx:Z:" + letters(rng, size(1300000))])
    M.gaf_case("scale_long_lines", {
        5: (M.aln("k", seq="TTGA") + M.aln("a", seq=letters(rng, size(1100000)))   # the bases of the read are in its name
            + M.aln("b", extra=["xx:Z:" + letters(rng, size(2200000))]) + M.aln("k", seq="TTGA", conv="G2A", end=2)
            + twice + M.aln("l", seq="GG", mapq=30) + twice),
        # as good as each other: with a segment that both have, and without
        6: (exact((1 << 20) - 1, "e", idx=6, path=">1>2") + M.aln("m", idx=6) + exact((1 << 20) + 1, "e", idx=6, path=">2>3")
            + exact(1 << 20, "f", idx=6, path=">4") + exact(1 << 21, "f", idx=6, path=">5") + M.aln("m", idx=6, path="<7")),
        # the long line is the worse one
        7: M.aln("g", idx=7, mapq=30, extra=["xx:Z:" + letters(rng, size(4500000))]) + M.aln("g", idx=7, mapq=60),
        123: (M.aln("n", idx=123) + exact(1 << 19, "i", idx=123, path=">6>7") + exact((1 << 19) + 1, "i", idx=123, path=">7>8")
              + exact(1 << 22, "j", idx=123, end=2) + M.aln("n", idx=123, conv="G2A", end=2)),
        # megabytes in the tag that names the other read of the pair, which is not kept
        998: M.aln("h", idx=998, mate=letters(rng, size(4300000))) + M.aln("h", conv="G2A", idx=998, end=2, mate="h_C2T_998_ACGT"),
    }, timeout=TIMEOUT)


# =====================================================================================
# ConversionRate
# =====================================================================================
def conversion_rate(sc):
    rng = random.Random(4107)
    size = sc.size
    # the lines of the lambda phage genome among a million and a half of others, with counts that add up to more than 32 bits hold
    nseg = sc.count(30000, 30)
    lam = str(nseg + 1)
    lam_lines, sums, pos = [], {context: [0, 0] for context in CONTEXTS}, 0
    for j in range(sc.count(40000, 60)):
        pos += rng.randrange(1, 9)
        context = CONTEXTS[rng.randrange(3)]
        if j % 97 == 96:  # no read on it: the line is passed over, whatever else it says
            lam_lines.append("%s\t%d\t+\t%s\t%d\t0\t0\t0\n" % (lam, pos, context, rng.randrange(1, 50)))
            continue
        cov = rng.randrange(1, 1 << 21)
        unmet = rng.randrange(cov + 1)
        sums[context][0] += unmet
        sums[context][1] += cov
        lam_lines.append(methyl_line(lam, pos, "+-"[j & 1], context, unmet, cov - unmet))
    if sc.full:
        assert all(1 << 32 < unmet < cov < 1 << 53 for unmet, cov in sums.values()), sums
    out, third = [], len(lam_lines) // 3
    for seg in range(1, nseg + 1):
        pos = 0
        for _ in range(50):
            pos += rng.randrange(1, 9)
            cov = rng.randrange(1, 60)
            unmet = rng.randrange(cov + 1)
            out.append(methyl_line(seg, pos, "+", CONTEXTS[rng.randrange(3)], unmet, cov - unmet))
        if seg == nseg // 2:
            out.extend(lam_lines[:third])
            # segments with names that begin or end like that of the lambda phage genome
            out.append(methyl_line(lam + "0", 3, "+", "CG", 1000, 5))
            out.append(methyl_line("0" + lam, 3, "+", "CG", 1000, 5))
    out.extend(lam_lines[third:])
    C.conv_case("scale_many_lines", rep=C.report(seg=lam), methyl="".join(out), timeout=TIMEOUT)

    # megabytes in a line: the name of the segment itself, lines of the report before and after the one that names it
    # (the first of them ends with what that line begins with), fields of graph.methyl that are not read
    lam = "1" + letters(rng, size(1100000), "0123456789")
    nearly = lam[:-1] + ("0" if lam[-1] != "0" else "1")
    C.conv_case("scale_long_lines",
                rep=C.report(seg=lam, head=C.HEAD + "x" * size(3000000) + " " + C.MARK + "7\n", tail=C.TAIL + "y" * size(1200000) + "\n"),
                methyl=C.cat(C.ml(lam, 5, "+", "CG", 3, 7, 10, level=letters(rng, size(1300000), "0123456789")),
                             C.ml(lam, 7, "-", "CHG", 2, 2, 4, level="0.5\t" + letters(rng, size(1000000))),
                             C.ml(nearly, 9, "+", "CG", 50, 50, 100),
                             C.ml("77", 1, "+", "CG", 1, 1, 2, level=letters(rng, size(2200000))),
                             C.ml(lam, 11, "+", "CHH", 0, 4, 4, level="1.0")),
                timeout=TIMEOUT)


# =====================================================================================
# MergeCpG
# =====================================================================================
def merge_cpg(sc):
    rng = random.Random(4108)
    size = sc.size
    # a million CpGs: twenty in every segment, and one on the link to the next segment
    nseg = sc.count(50000, 100)
    table, methyl, geno, again = [], [], [], []

    def cytosine(seg, pos, strand, big=False):
        """a cytosine of a CpG: its line of graph.methyl (not always), and now and then a line of genotype.info.txt"""
        if rng.random() < 0.095:
            geno.append("%d\t%d\t%s\n" % (seg, pos, "C\tT\t9\tTrue\t*\t*\t*" if strand == "+" else "G\tA|G\t14\tTrue\t0.0001\t0.99\t0.0099"))
        if rng.getrandbits(4) == 0:  # no read on it
            return
        if big:  # counts that do not fit in 32 bits
            cov = rng.randrange(3 * 10 ** 9, 6 * 10 ** 9)
        elif rng.randrange(100) == 0:
            cov = 0
        else:
            cov = rng.randrange(1, 80)
        met = rng.randrange(cov + 1)
        methyl.append(methyl_line(seg, pos, strand, "CG", cov - met, met))
        if rng.randrange(1000) == 0:  # once more at the end of the file, with other counts: the later line is the one that counts
            cov = rng.randrange(1, 80)
            met = rng.randrange(cov + 1)
            again.append(methyl_line(seg, pos, strand, "CG", cov - met, met))

    c = 0
    for seg in range(1000, 1000 + nseg):
        if seg > 1000:
            cytosine(seg, 0, "-")  # of the CpG on the link from the segment before
        for j in range(20):
            p = 3 + 7 * j + rng.randrange(5)
            table.append("C%d\t%d\t%d\t%d\t%d\tOther\n" % (c, seg, p, seg, p + 1))
            cytosine(seg, p, "+", c % 9973 == 5)
            cytosine(seg, p + 1, "-", c % 9973 == 5)
            if rng.random() < 0.4:  # a cytosine that is not in a CpG
                cov = rng.randrange(1, 80)
                met = rng.randrange(cov + 1)
                methyl.append(methyl_line(seg, p + 2, "+-"[j & 1], CONTEXTS[1 + rng.getrandbits(1)], cov - met, met))
            c += 1
        table.append("E%d\t%d\t200\t%d\t0\tSNV\n" % (seg - 1000, seg, seg + 1))
        cytosine(seg, 200, "+")
    cytosine(1000 + nseg, 0, "-")
    for _ in range(sc.count(20000, 20)):  # cytosines that are in no CpG
        geno.append("%d\t%d\tC\tT\t9\tTrue\t*\t*\t*\n" % (1000 + rng.randrange(nseg), 150 + rng.randrange(40)))
    methyl = "".join(methyl) + "".join(again)
    if sc.full:
        assert len(methyl) > 48 << 20 and len(geno) > 1 << 17 and again, (len(methyl), len(geno), len(again))
    C.mcpg_case("scale_many", table="".join(table), methyl=methyl, geno="".join(geno), timeout=TIMEOUT)

    # megabytes in a line: the name of a CpG, the name of a segment, fields that are not read
    long_seg = "9" + letters(rng, size(1100000), "0123456789")
    long_name = "C" + letters(rng, size(1100000), "0123456789abcdef")
    C.mcpg_case("scale_long_lines",
                table=C.cat(C.cpg("C0", 1, 5, 1, 6, "Other"),
                            C.cpg("C1", 1, 9, 2, 0, "SV", "xx:Z:" + letters(rng, size(1200000))),
                            C.cpg(long_name, 2, 7, 2, 8, "Other"),
                            C.cpg("C3", long_seg, 4, long_seg, 5, "Other"),
                            C.cpg("C4", long_seg, 8, long_seg, 9, "Other"),
                            C.cpg("C5", 3, 1, 3, 2, "Other"),
                            C.cpg("C6", 4, 0, 4, 1, "Other")),
                methyl=C.cat(C.cy(1, 5, 3, 4), C.cy(1, 6, 1, 2, strand="-"), C.cy(1, 9, 2, 5), C.cy(2, 0, 0, 3, strand="-"),
                             C.cy(1, 20, 6, 7, context="CHG", level=letters(rng, size(2100000), "0123456789")),
                             C.cy(2, 7, 5, 5, level=letters(rng, size(1300000), "0123456789")),
                             C.cy(long_seg, 4, 1, 1), C.cy(long_seg, 5, 2, 3, strand="-"),
                             C.cy(long_seg, 8, 4, 4), C.cy(long_seg, 9, 1, 6, strand="-"),
                             C.cy(3, 1, 2, 2), C.cy(3, 2, 1, 9, strand="-")),
                geno=C.cat("%s\t9\tG\tA\t10\tTrue\t*\t*\t*\n" % long_seg,
                           "3\t1\tC\tT\t7\tTrue\t*\t*\t" + letters(rng, size(1500000)) + "\n",
                           "88\t1\tC\tT\t7\tTrue\t*\t*\t*\n"),
                timeout=TIMEOUT)


# =====================================================================================
# Main: reads from a graph, with the alignments that vg giraffe would give them
# =====================================================================================
def main_scale(name, data, opts=(), table=EMPTY_TABLE, extra=None):
    gfa, r1, r2, runs = data
    # a read with two alignments that are as good as each other and have a score below 0: the Python program never ends
    assert "\tAS:i:-" not in runs["C2T"] and "\tAS:i:-" not in runs["G2A"]
    files = {"idx.wl.node.replacement.json": table, "gaf/C2T.C2T.R1.fastq.gaf": runs["C2T"],
             "gaf/G2A.C2T.R1.fastq.gaf": runs["G2A"], "idx.wl.gfa": gfa}
    files.update(extra or {})
    # with one thread; the Python program still writes its lines in the order of the batches of its workers
    F.align_case("main_scale_" + name, r1=r1, r2=r2, command="Main", opts=list(opts), extra=files,
                 env={"FAKEVG_GAF_DIR": "gaf"}, unordered=["wd/graph.methyl", "wd/genotype.info.txt"], timeout=TIMEOUT)


def segments_of(gfa):
    """{name: sequence} of the graph, in the order of its lines, and its links"""
    seqs, links = {}, []
    for line in gfa.splitlines():
        fields = line.split("\t")
        if fields[0] == "S":
            seqs[fields[1]] = fields[2]
        elif fields[0] == "L":
            links.append((fields[1], fields[3]))
    return seqs, links


def padded(rng, gfa, n):
    """the graph with n more segments, which no read is on, between its own"""
    lines = gfa.splitlines(True)
    own = sum(line.startswith("S\t") for line in lines)
    per = n // own + 1
    pool = letters(rng, 1 << 20)
    # their numbers begin far above those of the others, but not so far that MethylCall declines the graph
    # (it does where the largest number is more than 16 times the number of segments and a million)
    out, name = [], 5 * own * (per + 1)
    for line in lines:
        out.append(line)
        if line.startswith("S\t"):
            for _ in range(per):
                at = rng.randrange(len(pool) - 90)
                out.append("S\t%d\t%s\n" % (name, pool[at:at + 90]))
                name += 1
    return "".join(out)


def cpg_table(rng, gfa, sc):
    """The table of the CpGs of the graph as PrepareGenome writes it for a graph without the reference, and more lines
    between its own. With cytosines that are told from the reads to be no cytosines in the sample, the lines of the table
    are gone through once, and a line with one such cytosine makes the other one such a cytosine as well. So the lines
    X, Y, B and b tie cytosines of different CpGs together, backwards (which reaches only what a later line names again)
    and forwards, at once or through a name that is in no other file; the lines F are about names that are nowhere else."""
    seqs, links = segments_of(gfa)
    cpgs = []  # (segment, where its C is)
    for name, seq in seqs.items():
        at = seq.find("CG")
        while at >= 0:
            cpgs.append((name, at))
            at = seq.find("CG", at + 1)
    n, out, later, fillers = len(cpgs), [], {}, [0]

    def filler(tag="Other"):
        j = fillers[0]
        fillers[0] += 1
        r = rng.random()
        name = str(6000000 + j) if r < 0.6 else "s%d" % (6000000 + j) if r < 0.85 else str(10 ** 18 + 6000000 + j)
        pos = rng.randrange(300) if rng.randrange(50) else 10 ** 19 + j
        return "F%d\t%s\t%d\t%s\t%d\t%s\n" % (j, name, pos, name, pos + 1, tag)

    for k, (seg, pos) in enumerate(cpgs):
        out.append("C%d\t%s\t%d\t%s\t%d\tOther\n" % (k, seg, pos, seg, pos + 1))
        out.extend(later.pop(k, ()))
        if k % 5 == 0 and k > 0:  # its G with the C of the CpG before
            out.append("X%d\t%s\t%d\t%s\t%d\tOther\n" % ((k, seg, pos + 1) + cpgs[k - 1]))
        if k % 7 < 2 and k + 1 < n:  # its C with the C of the next CpG
            out.append("Y%d\t%s\t%d\t%s\t%d\tOther\n" % ((k, seg, pos) + cpgs[k + 1]))
        kind = k % 23
        if kind in (3, 9, 19) and k + 3 < n:  # its C with that of the third CpG from here, through a name and a place that are no segment's
            if kind == 3:
                bridge = ("s%d" % k, str(k % 90), str(k % 90))
            elif kind == 9:
                bridge = (str(10 ** 18 + k), str(k % 90), str(k % 90))
            else:  # the same number written in two ways
                bridge = (str(7000000 + k), str(10 ** 19 + k), "+0%d" % (10 ** 19 + k))
            out.append("B%d\t%s\t%d\t%s\t%s\tOther\n" % (k, seg, pos, bridge[0], bridge[1]))
            later.setdefault(k + 1, []).append("b%d\t%s\t%s\t%s\t%d\tOther\n" % ((k, bridge[0], bridge[2]) + cpgs[k + 3]))
        elif kind == 14 and k + 20 < n:  # its C with what is not the C of a later CpG: the name of that segment after a zero
            out.append("B%d\t%s\t%d\t0%s\t%d\tOther\n" % ((k, seg, pos) + cpgs[k + 20]))
        out.extend(filler() for _ in range(7))
    e = 0
    for a, b in links:
        if seqs[a][-1:] == "C" and seqs[b][:1] == "G":
            out.append("E%d\t%s\t%d\t%s\t0\tSV\n" % (e, a, len(seqs[a]) - 1, b))
            out.extend(filler() for _ in range(7))
            e += 1
    out.insert(len(out) // 2, filler("Other\txx:Z:" + letters(rng, sc.size(4500000))))  # a line that no usual buffer holds
    return "".join(out)


def replacement_hits(rng, gfa):
    """(triples, pairs) of segments with sequences of the same length: (a, x, y) for the replacements that need two
    targets, (a, b) for the plain ones; no segment is the first of more than one of them"""
    seqs, _ = segments_of(gfa)
    by_length = {}
    for name, seq in seqs.items():
        by_length.setdefault(len(seq), []).append(name)
    triples, pairs, used = [], [], set()
    for length in sorted(by_length):
        group = by_length[length]
        rng.shuffle(group)
        if len(group) >= 3:
            triples.append(tuple(group[:3]))
            used.add(group[0])
            rest = group[3:]
        else:
            rest = group
        for a, b in zip(rest[:4], rest[1:5]):  # also b to the next one: a replacement is looked up once
            pairs.append((a, b))
            used.add(a)
    # neighbours on the walk: a read on both is then on the same segment twice
    extra = 0
    for a in sorted(seqs, key=int):
        b = str(int(a) + 1)
        if extra == 6:
            break
        if b not in seqs or len(seqs[b]) != len(seqs[a]) or a in used or b in used:
            continue
        pair = (a, b) if extra % 2 == 0 else (b, a)
        pairs.append(pair)
        used.update(pair)
        extra += 1
    return triples, pairs


def replaced(table, gfa):
    """{segment of the graph: what the table has for it}, as the Python program reads the table"""
    seqs, _ = segments_of(gfa)
    found = {}
    for group in json.loads(table).values():
        found.update(group)
    found = {key: value for key, value in found.items() if key in seqs}
    assert all(isinstance(value, str) and value in seqs and len(seqs[value]) == len(seqs[key]) for key, value in found.items())
    return found


def usual_table(sc, gfa, triples, pairs):
    """The table as PrepareGenome writes it, with more entries than there is room for at first; most are about
    segments that the graph does not have."""
    ct = [(a, x) for a, x, _ in triples] + pairs[0::2]
    ga = [(a, y) for a, _, y in triples] + pairs[1::2]  # the later group is the one that counts
    ct_other = [(str(k), str(k + 1)) for k in range(1000000, 1000000 + sc.count(1100000, 3000))]
    ga_other = [(str(k), str(k + 1)) for k in range(3000000, 3000000 + sc.count(150000, 500))]
    table = json.dumps({"CT": dict(spread(ct_other, ct)), "GA": dict(spread(ga_other, ga))}, indent=4)
    if sc.full:
        assert len(ct_other) + len(ga_other) > 1 << 20 and len(table) > 32 << 20, len(table)
    assert replaced(table, gfa) == dict(ct + ga)
    return table


def entry(rng, key, value):
    """ "key": value as it may be written, the key and the value given as they are in the file"""
    s = rng.choice
    return s(SPACES) + key + s(SPACES) + ":" + s(SPACES) + value + s(SPACES)


def general_table(rng, sc, gfa, triples, pairs):
    """A table that says what PrepareGenome would not write, in ways in which PrepareGenome would not write it: more
    than two groups, a group twice (the later one counts, in the place of the first), a segment in several groups (the
    last group counts) and twice in one, groups that are empty lists or strings, names and segments written with
    escapes, values of every kind for segments that the graph does not have, blanks and line ends wherever they may be."""
    number = [1000000]  # the entries that no read meets are about segments from here on

    def text(name):
        return '"%s"' % name

    def escaped(name):
        """the name with its first digit written as an escape"""
        return '"\\u003%s%s"' % (str(name)[0], str(name)[1:])

    def other(value=None):
        key = number[0]
        number[0] += 1
        r = rng.random()
        key = text(key) if r < 0.85 else '"k%d"' % key if r < 0.9 else '"0%d"' % key if r < 0.95 else escaped(key)
        if value is None:
            value = text(number[0]) if rng.random() < 0.5 else rng.choice(VALUES)
        return entry(rng, key, value)

    def others(n, least):
        return [other() for _ in range(sc.count(n, least))]

    def hit(a, b, key=text):
        return entry(rng, key(a), text(b))

    def group(name, entries):
        s = rng.choice
        return s(SPACES) + name + s(SPACES) + ":" + s(SPACES) + "{" + (",".join(entries) or s(SPACES)) + "}" + s(SPACES)

    gone, order, later, with_escape, twice = ([t for i, t in enumerate(triples) if i % 5 == role] for role in range(5))
    names = ["g%d" % i for i in range(5, 67)]
    groups = [
        # replaced as a whole by the group of the same name that comes late
        group('"CT"', spread(others(300, 5), [hit(a, x) for a, x, _ in gone])),
        group('"GA"', spread(others(1500, 30), [hit(a, y) for a, _, y in order] + [hit(a, x) for a, x, _ in later])),
        group('"gr\\u00fcn"', others(5, 5)),
        ' "e1" : []', '"e2":[\n\t]', '"e3"\t:\t""', '\n"e4": {}', '"e5":{ \r\n}\n']
    for i, name in enumerate(names):
        mine = [hit(a, b) for a, b in pairs[i::len(names)]]
        if name == "g40":
            mine += [hit(a, y) for a, _, y in later]
        rest = others(1500, 20)
        if name == "g20":  # megabytes in one value
            rest.append(other('"' + letters(rng, sc.size(1500000)) + '"'))
        groups.append(group(text(name), spread(rest, mine)))
    long_key = entry(rng, '"k' + letters(rng, sc.size(300000), "0123456789") + '"', '"12"')
    groups.append(group('"big"', others(200000, 1500) + [long_key]))
    groups.append(group('"C\\u0054"', spread(others(300, 5), [hit(a, x) for a, x, _ in order] + [hit(a, x, escaped) for a, x, _ in with_escape]
                                             + [hit(a, x) for a, x, _ in twice] + [hit(a, y) for a, _, y in twice])))
    # names of segments that are none
    groups.append(group('"last"', [entry(rng, key, value) for key, value in (
        ('"x5"', '"7"'), ('""', '"3"'), ('"k12"', 'null'), ('"012"', '"13"'), ('"1e3"', '"2"'), ('"12345678901"', '"5"'),
        ('"4294967295"', '"5"'), ('"4294967294"', '"6"'), ('" 7"', '"8"'), ('"+9"', '"10"'), ('"\\u0030"', '"11"'))]))
    table = "{" + ",".join(groups) + "}\n \t\r\n"
    table.encode("ascii")
    if sc.full:
        assert len(table) > 4 << 20, len(table)
    assert len(groups) == 73 and len(json.loads(table)) == 72  # one of the names is there twice
    wanted = dict([(a, y) for a, _, y in order + later + twice] + [(a, x) for a, x, _ in with_escape] + pairs)
    assert replaced(table, gfa) == wanted and not set(wanted) & {a for a, _, _ in gone}
    return table


def main(sc):
    rng = random.Random(4109)
    # 1.3 million cytosines and guanines, a quarter of them not what the sample has: the reads tell that of some
    # 80000 of them, and graph.methyl has some 380000 lines for the cytosines of CpGs (about 10 MB)
    big = F.whole_run(seed=41, n=sc.count(280000, 400), segments=sc.count(30000, 9), variants=sc.count(330000, 60), penalty=0)
    main_scale("pe", big)
    graph = padded(rng, big[0], sc.count(800000, 2000))
    if sc.full:
        assert len(graph) > 64 << 20, len(graph)
    main_scale("all_cytosines_genotyping_padded_graph", (graph,) + big[1:], opts=["-cg_only", "N", "-genotyping_cytosine", "Y"])
    table = cpg_table(rng, big[0], sc)
    if sc.full:
        assert len(table) > 16 << 20, len(table)
    main_scale("genotyping_cg_table", big, opts=["-genotyping_cytosine", "Y"], extra={"idx.cpg.tsv": table})
    # segments that the table replaces by others
    small = F.whole_run(seed=42, n=sc.count(40000, 300), segments=sc.count(4000, 9), variants=sc.count(2600, 12), penalty=0)
    triples, pairs = replacement_hits(rng, small[0])
    opts = ["-cg_only", "N", "-genotyping_cytosine", "Y"]
    main_scale("replacements", small, opts=opts, table=usual_table(sc, small[0], triples, pairs))
    main_scale("replacements_general", small, opts=opts, table=general_table(rng, sc, small[0], triples, pairs))


def add(factor=1.0):
    """put the cases into the list, at this part of their full size"""
    sc = Scale(factor)
    prepare(sc)
    align(sc)
    prepared_alignments(sc)
    merge(sc)
    conversion_rate(sc)
    merge_cpg(sc)
    main(sc)
