"""Align: the conversion of the reads, the vg giraffe runs (fakevg), and the temporary files."""
import gzip
import struct
import zlib
import random

from cases_lib import FAKEVG, Link, b, case, gzipped

HANG = 30


def index(prefix="idx", kinds=("dist", "giraffe.gbz", "min"), refs=("C2T", "G2A")):
    return {"%s.wl.%s.%s" % (prefix, ref, kind): "x\n" for ref in refs for kind in kinds}


def reads(n, seed, length=30, prefix="read", comment=""):
    rng = random.Random(seed)
    return [("%s%d%s" % (prefix, k, comment), "".join(rng.choice("ACGT") for _ in range(length)), "I" * length) for k in range(n)]


def fq(records, eol="\n"):
    return "".join("@" + n + eol + s + eol + "+" + eol + q + eol for n, s, q in records)


def gz(text):
    return gzipped(text)


R1 = fq(reads(40, 1))
R2 = fq(reads(40, 2))


def align_case(name, r1=R1, r2=None, opts=(), extra=None, env=None, idx=True, fq1="r1.fq", fq2="r2.fq", command="Align",
               work_dir="wd", **kw):
    files = {"wd/": None}
    if idx is True:
        files.update(index())
    elif idx:
        files.update(idx)
    args = [command]
    if r1 is not None:
        files[fq1] = r1
    if fq1 is not None:
        args += ["-fq1", fq1]
    if r2 is not None:
        files[fq2] = r2
        args += ["-fq2", fq2]
    args += ["-work_dir", work_dir, "-index_prefix", "idx", "-vg_path", FAKEVG, "-t", "1"] + list(opts)
    if extra:
        files.update(extra)
    case("align_" + name, args, files=files, env=dict({"FAKEVG_KEEP": "keep"}, **(env or {})), **kw)


# ---- the usual runs ----
align_case("pe", r2=R2)
align_case("se")
align_case("pe_nondirectional", r2=R2, opts=["-directional", "N"])
align_case("se_nondirectional", opts=["-directional", "N"])
align_case("pe_compress", r2=R2, opts=["-compress", "Y"])
align_case("se_compress", opts=["-compress", "Y"])
align_case("pe_nondirectional_compress", r2=R2, opts=["-directional", "N", "-compress", "Y"])
align_case("pe_same_file_twice", opts=["-fq2", "r1.fq"])
align_case("pe_2500", r1=fq(reads(2500, 3)), r2=fq(reads(2500, 4)))
align_case("se_2500_nondirectional_compress", r1=fq(reads(2500, 5)), opts=["-directional", "N", "-compress", "Y"])
align_case("pe_long_reads", r1=fq(reads(30, 6, length=20000)), r2=fq(reads(30, 7, length=20000)))
align_case("t8", r2=R2, opts=["-t", "8"], unordered=["wd/alignment.gaf"])  # the results come in an order of its own
align_case("t8_2500", r1=fq(reads(2500, 3)), r2=fq(reads(2500, 4)), opts=["-t", "8", "-directional", "N"],
           unordered=["wd/alignment.gaf"])
align_case("t0", r2=R2, opts=["-t", "0"], timeout=HANG)
align_case("thread_option", r2=R2, opts=["-thread", "1"])
for i, (n1, n2) in enumerate([("r1.fq.gz", "r2.fq.gz"), ("r1.GZ", "r2.gzip"), ("r1.fastq.GZIP", "r2.fq.gz")]):
    align_case("gz_input_%d" % i, r1=gz(R1), r2=gz(R2), fq1=n1, fq2=n2)
align_case("gz_input_se_compress", r1=gz(R1), fq1="r1.fq.gz", opts=["-compress", "Y"])
align_case("gz_input_members", r1=gz(fq(reads(20, 1))) + gz(fq(reads(20, 8))), fq1="r1.fq.gz")
align_case("gz_input_empty_member_inside", r1=gz(fq(reads(20, 1))) + gz("") + gz(fq(reads(20, 8))), fq1="r1.fq.gz")
align_case("gz_name_not_known", r1=gz(R1), fq1="r1.fq.Gz")
align_case("gz_name_but_text", r1=R1, fq1="r1.fq.gz")
align_case("gz_name_but_text_pe", r1=R1, fq1="r1.fq.gz", r2=R2)
align_case("gz_empty_file", r1="", fq1="r1.fq.gz")
align_case("gz_empty_member", r1=gz(""), fq1="r1.fq.gz")
align_case("gz_cut", r1=gz(fq(reads(3000, 9)))[:-200], fq1="r1.fq.gz")
align_case("gz_cut_pe", r1=gz(fq(reads(3000, 9)))[:-200], fq1="r1.fq.gz", r2=fq(reads(3000, 10)))
align_case("gz_cut_early", r1=gz(R1)[:15], fq1="r1.fq.gz")
align_case("gz_zeros_after", r1=gz(R1) + b"\0" * 300, fq1="r1.fq.gz")
align_case("gz_text_after", r1=gz(R1) + b"not gzip data\n", fq1="r1.fq.gz")
align_case("gz_bad_crc", r1=gz(R1)[:-8] + b"\1\2\3\4" + gz(R1)[-4:], fq1="r1.fq.gz")
align_case("gz_bad_length", r1=gz(R1)[:-4] + b"\1\2\3\4", fq1="r1.fq.gz")

# ---- a gzip file that ends in an error: Python has had all lines of the text before the error ----


def gz0(text, block=65535):
    """gzip without compression: the text is in the file as it is, in blocks with five bytes before each
    (the first block begins after 15 bytes)"""
    data = b(text)
    out = bytearray(b"\x1f\x8b\x08\0\0\0\0\0\0\xff")
    blocks = [data[i:i + block] for i in range(0, len(data), block)] or [b""]
    for i, piece in enumerate(blocks):
        out += bytes([1 if i == len(blocks) - 1 else 0]) + struct.pack("<HH", len(piece), len(piece) ^ 0xFFFF) + piece
    out += struct.pack("<II", zlib.crc32(data), len(data) & 0xFFFFFFFF)
    assert gzip.decompress(bytes(out)) == data
    return bytes(out)


BIG = fq(reads(3000, 9))
BIGZ = gz(BIG)
CUTS = [1, 2, 3, 9, 10, 11, 12, 20, 100, 1000, len(BIGZ) // 3, len(BIGZ) // 2, len(BIGZ) - 9, len(BIGZ) - 8, len(BIGZ) - 5,
        len(BIGZ) - 1]
for i, cut in enumerate(CUTS):
    align_case("gz_cut_%02d" % i, r1=BIGZ[:cut], fq1="r1.fq.gz")
for i in (1, 6, 10, 11, 13, 15):
    align_case("gz_cut_%02d_pe" % i, r1=BIGZ[:CUTS[i]], fq1="r1.fq.gz", r2=fq(reads(3000, 10)))
align_case("gz_bad_crc_pe", r1=gz(R1)[:-8] + b"\1\2\3\4" + gz(R1)[-4:], fq1="r1.fq.gz", r2=R2)
align_case("gz_bad_length_pe", r1=gz(R1)[:-4] + b"\1\2\3\4", fq1="r1.fq.gz", r2=R2)
align_case("gz_text_after_pe", r1=gz(R1) + b"not gzip data\n", fq1="r1.fq.gz", r2=R2)
align_case("gz_r2_cut_pe", r1=fq(reads(3000, 10)), r2=BIGZ[:len(BIGZ) // 2], fq2="r2.fq.gz")
align_case("gz_both_cut_pe", r1=BIGZ[:len(BIGZ) // 2], fq1="r1.fq.gz", r2=gz(fq(reads(3000, 10)))[:-300], fq2="r2.fq.gz")
align_case("gz_cut_nondirectional", r1=BIGZ[:len(BIGZ) // 2], fq1="r1.fq.gz", opts=["-directional", "N"])
align_case("gz_cut_compress_pe", r1=BIGZ[:len(BIGZ) // 2], fq1="r1.fq.gz", r2=fq(reads(3000, 10)), opts=["-compress", "Y"])

# what follows a member
SECOND = {
    "one_byte": b"\x1f",
    "magic_only": b"\x1f\x8b",
    "header_cut": gz(R2)[:7],
    "header_only": gz(R2)[:10],
    "data_cut": gz(R2)[:-30],
    "bad_crc": gz(R2)[:-8] + b"\1\2\3\4" + gz(R2)[-4:],
    "bad_method": gz(R2)[:2] + b"\x07" + gz(R2)[3:],
    "zeros_then_text": b"\0" * 20 + b"text\n",
    "zeros_then_member": b"\0" * 20 + gz(R2),
    "zeros_then_cut_member": b"\0" * 20 + gz(R2)[:-30],
    "one_zero": b"\0",
    "newline": b"\n",
}
for key, tail in SECOND.items():
    align_case("gz_then_" + key, r1=gz(R1) + tail, fq1="r1.fq.gz")
for key in ("one_byte", "data_cut", "bad_crc", "zeros_then_text"):
    align_case("gz_then_%s_pe" % key, r1=gz(R1) + SECOND[key], fq1="r1.fq.gz", r2=fq(reads(60, 5)))

# the header of a member
GZH = gz(R1)
HEADERS = {
    "name": GZH[:3] + b"\x08" + GZH[4:10] + b"reads.fq\0" + GZH[10:],
    "comment": GZH[:3] + b"\x10" + GZH[4:10] + b"a comment\0" + GZH[10:],
    "extra": GZH[:3] + b"\x04" + GZH[4:10] + b"\x05\0abcde" + GZH[10:],
    "all_three": GZH[:3] + b"\x1c" + GZH[4:10] + b"\x02\0ab" + b"n\0" + b"c\0" + GZH[10:],
    "name_not_ended": GZH[:3] + b"\x08" + GZH[4:10] + b"reads.fq",
    "extra_cut": GZH[:3] + b"\x04" + GZH[4:10] + b"\x50\0abcde",
    "text_flag": GZH[:3] + b"\x01" + GZH[4:],
    "other_os_and_time": GZH[:4] + b"\x11\x22\x33\x44\x02\xff" + GZH[10:],
    "bad_magic": b"\x1f\x8c" + GZH[2:],
    "bad_method": GZH[:2] + b"\x00" + GZH[3:],
}
for key, data in HEADERS.items():
    align_case("gz_header_" + key, r1=data, fq1="r1.fq.gz")

# without compression, the place of the cut in the text is known
for eol_name, eol in (("lf", "\n"), ("crlf", "\r\n"), ("cr", "\r")):
    text = fq(reads(12, 3), eol=eol)
    lines = text.split(eol)
    cuts = set()
    at = sum(len(l) + len(eol) for l in lines[:20])  # the sixth read begins here
    for l in lines[20:24]:
        end = at + len(l)
        cuts.update([end - 1, end, end + 1, end + len(eol), end + len(eol) + 1])
        at = end + len(eol)
    for k in sorted(cuts):
        align_case("gz_stored_%s_cut_%d" % (eol_name, k), r1=gz0(text)[:15 + k], fq1="r1.fq.gz")
    for k in sorted(cuts)[3:8]:
        align_case("gz_stored_%s_cut_%d_pe" % (eol_name, k), r1=gz0(text)[:15 + k], fq1="r1.fq.gz", r2=fq(reads(12, 4)))
UNI = fq([("r%d_é中\U0001F600" % i, "ACGTCGAC", "IIIIIIII") for i in range(6)])
UNIB = b(UNI)
at = UNIB.index(b"@r4_") + 4
for k in range(at, at + 10):
    align_case("gz_stored_cut_in_character_%d" % (k - at), r1=gz0(UNI)[:15 + k], fq1="r1.fq.gz")
TWO = b"@a\nACGTCG\n+\nIIIIII\n@b\nCCGGTT\n+\nIIIIII\n"
align_case("gz_stored_cut_bad_byte_in_last_line", r1=gz0(TWO + b"@c\xff\nAC")[:15 + len(TWO) + 4], fq1="r1.fq.gz")
align_case("gz_stored_all_but_trailer", r1=gz0(R1)[:-8], fq1="r1.fq.gz")
align_case("gz_stored_all_but_trailer_pe", r1=gz0(R1)[:-8], fq1="r1.fq.gz", r2=R2)

# An error inside the compressed data, or text that is not UTF-8: Python has had the text in pieces
# that depend on its version, and the reads converted before the error are not followed (the
# run stops as with Python if no other file tells the number of reads; else it is declined).
LONG = fq(reads(1500, 11, length=60))
STORED = bytearray(gz0(LONG))
assert len(b(LONG)) > 70000
STORED[10 + 5 + 65535 + 1] ^= 0xFF  # the length of the second block
align_case("gz_data_error", r1=bytes(STORED), fq1="r1.fq.gz", ignore=["wd/C2T.R1.fastq"])
align_case("gz_data_error_pe", r1=bytes(STORED), fq1="r1.fq.gz", r2=fq(reads(1500, 12, length=60)))
LATE = b(LONG)[:100000] + b"\xff" + b(LONG)[100000:]
align_case("gz_not_utf8_late", r1=gz(LATE), fq1="r1.fq.gz", ignore=["wd/C2T.R1.fastq"])
align_case("gz_not_utf8_late_pe", r1=gz(LATE), fq1="r1.fq.gz", r2=fq(reads(1500, 12, length=60)))

# ---- names ----
NAMES = {
    "comment": ["r1 a comment", "r2  two blanks", "r3 a b c"],
    "blank_first": [" r1", "  r2 x"],
    "blank_last": ["r1 ", "r2   "],
    "tab": ["r1\tcomment", "r2"],
    "underscores": ["a_b_c_d", "_", "__x__", "a_C2T_5_ACGT"],
    "unicode": ["r\u00e9\u4e2d", "\U0001f600 smile", "r\u00a0nbsp"],
    "empty": ["", ""],
    "at": ["@", "@@ x"],
    "same": ["dup", "dup", "dup"],
    "other_blanks": ["r1\x0bvt", "r2\x0cff", "r3\x1cfs", "r4\u2028ls", "r5\x85nel"],
    "long": ["n" * 70000, "m"],
    "nul": ["r\0x", "r2"],
    "shell": ["r1;echo x", "$(id)", "`id`", "*", "a|b", "'q'", '"q"', "a\\b"],
    "numbers": ["1", "2", "0", "-1", "1e3"],
    "tags": ["fn:Z:x", "fp:Z:y", "AS:i:5", "*"],
}
for key, names in NAMES.items():
    recs = [(n, s, q) for n, (_, s, q) in zip(names, reads(len(names), 11))]
    align_case("name_" + key, r1=fq(recs), r2=fq(recs))
    align_case("name_" + key + "_se", r1=fq(recs))

# ---- the four lines of a record ----
A = "@a\nACGTCG\n+\nIIIIII\n"
B = "@b\nCCGGTT\n+\nIIIIII\n"
LINES = {
    "first_not_at": "a\nACGTCG\n+\nIIIIII\n" + B,
    "first_blank_before_at": " @a\nACGTCG\n+\nIIIIII\n" + B,
    "fifth_not_at": A + "b\nCCGGTT\n+\nIIIIII\n" + A,
    "ninth_not_at": A + B + "c\nCCGGTT\n+\nIIIIII\n",
    "plus_with_name": "@a\nACGTCG\n+a\nIIIIII\n" + B,
    "plus_with_name_second": A + "@b\nCCGGTT\n+b\nIIIIII\n" + A,
    "plus_blanks": "@a\nACGTCG\n + \t\nIIIIII\n" + B,
    "plus_missing": "@a\nACGTCG\n\nIIIIII\n" + B,
    "plus_minus": "@a\nACGTCG\n-\nIIIIII\n" + B,
    "empty_line_at_end": A + B + "\n",
    "two_empty_lines_at_end": A + B + "\n\n",
    "empty_line_first": "\n" + A + B,
    "empty_line_inside": A + "\n" + B,
    "only_newline": "\n",
    "only_name": "@a\n",
    "only_name_no_newline": "@a",
    "only_at": "@",
    "one_record": A,
    "one_record_no_newline": A[:-1],
    "cut_after_name": A + "@b\n",
    "cut_after_sequence": A + "@b\nCCGGTT\n",
    "cut_after_plus": A + "@b\nCCGGTT\n+\n",
    "cut_in_quality": A + "@b\nCCGGTT\n+\nIII",
    "cut_no_newline": A + B[:-1],
    "crlf": (A + B).replace("\n", "\r\n"),
    "cr": (A + B).replace("\n", "\r"),
    "mixed_ends": "@a\r\nACGTCG\r+\nIIIIII\r\n@b\nCCGGTT\r\n+\rIIIIII",
    "cr_in_sequence": "@a\nACG\rTCG\n+\nIIIIII\n",
    "sequence_lower": "@a\nacgtCGcg\n+\nIIIIIIII\n@b\nNNCGNcgn\n+\nIIIIIIII\n",
    "sequence_iupac": "@a\nRYKMSWCGBDHVN.-*\n+\nIIIIIIIIIIIIIIII\n",
    "sequence_blanks": "@a\n AC GT\tCG \n+\n III III \n@b\n\tCG\n+\nII\n",
    "sequence_empty": "@a\n\n+\n\n@b\nCG\n+\nII\n",
    "sequence_underscore": "@a\nAC_GT_CG\n+\nIIIIIIII\n@b\nC_2_T\n+\nIIIII\n",
    "sequence_unicode": "@a\nAC\u00e9GT\u4e2dCG\n+\nIIIIIIII\n",
    "sequence_star": "@a\n*\n+\n*\n@b\nC*G\n+\n***\n",
    "sequence_other_blanks": "@a\n\x0cACGT\x0b\n+\n\x1cIIII\x1f\n@b\n\u2003CG\u00a0\n+\n\u3000II\u2028\n",
    "quality_odd": "@a\nACGTCG\n+\n!\"#$%&\n@b\nCCGGTT\n+\n@@@+++\n",
    "quality_at_first": "@a\nACGTCG\n+\n@IIIII\n@b\nCCGGTT\n+\n@IIIII\n",
    "quality_longer": "@a\nACG\n+\nIIIIIIIII\n@b\nCCGGTT\n+\nI\n",
    "nul_bytes": "@a\nAC\0GT\n+\nII\0II\n",
    "bom": "\ufeff" + A + B,
    "form_feed_lines": "@a\x0cACGT\x0c+\x0cIIII\n" + B[:-1],
    "many_blanks_lines": "@a   x\n   ACGTCG   \n   +   \n   IIIIII   \n" + B,
}
for key, text in LINES.items():
    align_case("lines_" + key, r1=text)
    align_case("lines_" + key + "_pe", r1=text, r2=A + B)

# ---- bytes that are not UTF-8 text ----
BIG = fq(reads(600, 12))
BYTES = {
    "first_line": b"@a\xff\nACGT\n+\nIIII\n",
    "late": b(BIG) + b"@x\nAC\xffGT\n+\nIIIII\n" + b(BIG),
    "last": b(BIG) + b"@x\nACGT\n+\nIII\xe2\x82",
    "surrogate": b(A) + b"@b\xed\xa0\x80\nACGT\n+\nIIII\n",
    "overlong": b(A) + b"@b\xc0\xaf\nACGT\n+\nIIII\n",
    "at_8192": b"@a\n" + b"A" * 8185 + b"\n+\n" + b"I" * 8185 + b"\n@b\xff\nACGT\n+\nIIII\n",
    "split_char_at_8192": b"@a\n" + b"A" * 8188 + b"\xc3\xa9\n+\n" + b"I" * 8189 + b"\n@b\nACGT\n+\nIIII\n",
    "second_chunk": b(fq(reads(140, 13))) + b"@x\xff\nACGT\n+\nIIII\n" + b(fq(reads(140, 14))),
}
for key, data in BYTES.items():
    align_case("bytes_" + key, r1=data)
    align_case("bytes_" + key + "_pe", r1=data, r2=fq(reads(1201, 15)))
align_case("bytes_gz_late", r1=gz(BYTES["late"]), fq1="r1.fq.gz")
align_case("bytes_gz_first_line", r1=gz(BYTES["first_line"]), fq1="r1.fq.gz")

# ---- the two files of a pair ----
align_case("pair_counts_differ", r1=A + B, r2=A)
align_case("pair_counts_differ_nondirectional", r1=A, r2=A + B, opts=["-directional", "N"])
align_case("pair_r1_empty", r1="", r2=A + B)
align_case("pair_r2_empty", r1=A + B, r2="")
align_case("pair_both_empty", r1="", r2="")
align_case("pair_r2_missing", r1=A + B, opts=["-fq2", "nowhere.fq"])
align_case("pair_r1_missing", r1=None, fq1="nowhere.fq", r2=A + B)
align_case("pair_r1_missing_nondirectional", r1=None, fq1="nowhere.fq", r2=A + B, opts=["-directional", "N"])
align_case("se_missing", r1=None, fq1="nowhere.fq")
align_case("se_empty", r1="")
align_case("se_is_a_directory", r1=None, fq1="dir.fq", extra={"dir.fq/": None})
align_case("pair_r2_is_a_directory", r1=A + B, opts=["-fq2", "dir.fq"], extra={"dir.fq/": None})
align_case("se_not_readable", r1=(A + B, 0))
align_case("pair_names_differ", r1=A + B, r2=B + A)

# ---- the directory of the run ----
align_case("workdir_missing", r2=R2, work_dir="nowhere")
align_case("workdir_slash", r2=R2, work_dir="wd/")
align_case("workdir_blank_in_name", r2=R2, work_dir="w d", extra={"w d/": None})
align_case("workdir_is_a_file", r2=R2, work_dir="file", extra={"file": "x\n"})
case("align_workdir_default", ["Align", "-fq1", "r1.fq", "-fq2", "r2.fq", "-index_prefix", "idx", "-vg_path", FAKEVG, "-t", "1"],
     files=dict(index(), **{"r1.fq": R1, "r2.fq": R2}), env={"FAKEVG_KEEP": "keep"})
align_case("report_there", r2=R2, extra={"wd/report.txt": "earlier lines\n"})
align_case("report_is_a_directory", r2=R2, extra={"wd/report.txt/": None})
align_case("old_files_there", r2=R2, extra={
    "wd/C2T.R1.fastq": "old\n" * 5000, "wd/G2A.R2.fastq": "old\n", "wd/G2A.R1.fastq": "stays until the end\n",
    "wd/C2T.R2.fastq.gz": "stays until the end\n", "wd/alignment.5.gaf": "old\n" * 5000, "wd/alignment.gaf": "old\n" * 5000,
    "wd/alignment.Ref_C2T.R1_C2T.R2_G2A.log": "old log\n" * 500, "wd/alignment.1000.gaf": "kept\n"})
align_case("old_file_is_a_directory", r2=R2, extra={"wd/alignment.7.gaf/": None})
align_case("old_log_is_a_directory", r2=R2, extra={"wd/alignment.Ref_G2A.R1_C2T.R2_G2A.log/": None})
align_case("old_fastq_is_a_directory", r2=R2, extra={"wd/G2A.R2.fastq/": None})

# ---- the index ----
align_case("index_missing", r2=R2, idx=None)
align_case("index_no_dist", r2=R2, idx=index(kinds=("giraffe.gbz", "min")))
align_case("index_no_gbz", r2=R2, idx=index(kinds=("dist", "min")))
align_case("index_no_min", r2=R2, idx=index(kinds=("dist", "giraffe.gbz")))
align_case("index_new", r2=R2, idx=index(kinds=("dist", "giraffe.gbz", "shortread.withzip.min", "shortread.zipcodes")))
align_case("index_new_no_zipcodes", r2=R2, idx=index(kinds=("dist", "giraffe.gbz", "shortread.withzip.min")))
align_case("index_both", r2=R2, idx=index(kinds=("dist", "giraffe.gbz", "min", "shortread.withzip.min", "shortread.zipcodes")))
align_case("index_both_no_zipcodes", r2=R2, idx=index(kinds=("dist", "giraffe.gbz", "min", "shortread.withzip.min")))
align_case("index_only_zipcodes_extra", r2=R2, idx=index(kinds=("dist", "giraffe.gbz", "min", "shortread.zipcodes")))
align_case("index_g2a_missing", r2=R2, idx=index(refs=("C2T",)))
align_case("index_c2t_missing", r2=R2, idx=index(refs=("G2A",)))
align_case("index_g2a_missing_nondirectional", r2=R2, idx=index(refs=("C2T",)), opts=["-directional", "N"])
align_case("index_is_directories", r2=R2, idx={"idx.wl.%s.%s/" % (r, k): None for r in ("C2T", "G2A")
                                              for k in ("dist", "giraffe.gbz", "min")})
case("align_index_prefix_blank", ["Align", "-fq1", "r1.fq", "-work_dir", "wd", "-index_prefix", "i dx", "-vg_path", FAKEVG],
     files=dict(index(prefix="i dx"), **{"r1.fq": R1, "wd/": None}), env={"FAKEVG_KEEP": "keep"})
case("align_index_prefix_dir", ["Align", "-fq1", "r1.fq", "-work_dir", "wd", "-index_prefix", "sub/dir/idx", "-vg_path", FAKEVG],
     files=dict(index(prefix="sub/dir/idx"), **{"r1.fq": R1, "wd/": None}), env={"FAKEVG_KEEP": "keep"})

# ---- vg ----
align_case("vg_exit_status", r2=R2, env={"FAKEVG_GIRAFFE_RC": "3"})
align_case("vg_stderr_text", r2=R2, env={"FAKEVG_GIRAFFE_ERR": "warning: something, more of it \u00e9"})
align_case("vg_missing", r2=R2, opts=["-vg_path", "/nonexistent/vg"])
align_case("vg_from_path", r2=R2, opts=["-vg_path", "vg"])
align_case("vg_shell_text", r2=R2, opts=["-vg_path", "true ||"])
align_case("vg_from_config", r2=R2, extra={"config.ini": "[default]\nvg_path = /nonexistent/vg\nthread = 3\n"},
           opts=["-nothing", "x"])
case("align_vg_config_only", ["Align", "-fq1", "r1.fq", "-fq2", "r2.fq", "-work_dir", "wd", "-index_prefix", "idx"],
     files=dict(index(), **{"r1.fq": R1, "r2.fq": R2, "wd/": None,
                            "config.ini": "[default]\nvg_path = %s -x\nthread = 3\n" % FAKEVG}), env={"FAKEVG_KEEP": "keep"},
     unordered=["wd/alignment.gaf"])
align_case("main_uses_vg_of_path", r2=R2, command="Main", idx=index(refs=("C2T",)))
align_case("main_no_index", r2=R2, command="main", idx=None)


# ---- what vg giraffe prints ----
def gaf_case(name, c2t, g2a="", r1=A + B, **kw):
    """the text that the two giraffe runs of a single-end, directional run print (None: nothing to print)"""
    extra = {"gaf/": None}
    if c2t is not None:
        extra["gaf/C2T.C2T.R1.fastq.gaf"] = c2t
    if g2a is not None:
        extra["gaf/G2A.C2T.R1.fastq.gaf"] = g2a
    align_case("gaf_" + name, r1=r1, env={"FAKEVG_GAF_DIR": "gaf"}, extra=extra, **kw)


def line(name="a_C2T_5_ACGT", fields=None, extra=(), AS=6):
    f = [name, "6", "0", "6", "+", ">1", "50", "3", "9", "6", "6", "60"]
    for i, v in (fields or {}).items():
        f[i] = v
    if AS is not None:
        f.append("AS:i:%s" % AS)
    return "\t".join(f + list(extra)) + "\n"


gaf_case("plain", line() + line("b_C2T_6_CCGG"), line("a_C2T_5_ACGT", {5: "<2"}))
gaf_case("nothing", "", "")
gaf_case("no_files", None, None)
for i in range(12):
    gaf_case("star_in_field_%d" % i, line(fields={i: "*"}) + line("b_C2T_6_CCGG"))
gaf_case("star_and_more", line(fields={2: "**"}) + line("b_C2T_6_C", {3: " *"}) + line("c_C2T_7_C", {6: "*x"}))
for n in (1, 2, 3, 7, 11):
    gaf_case("fields_%d" % n, line("b_C2T_6_CCGG") + "\t".join(line().rstrip("\n").split("\t")[:n]) + "\n")
gaf_case("fields_11_with_star", "\t".join(line(fields={2: "*"}).rstrip("\n").split("\t")[:11]) + "\n" + line())
gaf_case("fields_3_with_star", "a_C2T_5_ACGT\t6\t*\n" + line())
gaf_case("fields_12_blank_end", line(AS=None).rstrip("\n") + " \n")
gaf_case("fields_12th_blank", "\t".join(line().rstrip("\n").split("\t")[:11]) + "\t \n")
gaf_case("fields_13th_empty", line(AS=None).rstrip("\n") + "\t\n")
gaf_case("empty_line", line() + "\n" + line())
gaf_case("blank_line", line() + "  \n")
for key, name in {"none": "abc", "one": "a_5", "two": "a_C2T_5", "three": "a_C2T_5_ACGT", "five": "a_b_C2T_5_ACGT",
                  "empty_number": "a_C2T__ACGT", "text_number": "a_C2T_x_ACGT", "float_number": "a_C2T_5.0_ACGT",
                  "number_1000": "a_C2T_1000_ACGT", "number_999": "a_C2T_999_ACGT", "number_0": "a_C2T_0_ACGT",
                  "number_minus": "a_C2T_-1_ACGT", "number_minus_0": "a_C2T_-0_ACGT", "number_plus": "a_C2T_+7_ACGT",
                  "number_zeros": "a_C2T_007_ACGT", "number_blanks": "a_C2T_ 7 _ACGT", "number_wide": "a_C2T_%s_ACGT" % ("9" * 30),
                  "number_other_digits": "a_C2T_\u0663_ACGT", "empty": "", "only_underscores": "___", "number_hex": "a_C2T_0x1f_ACGT",
                  "number_sign_only": "a_C2T_-_ACGT", "number_nul": "a_C2T_7\0_ACGT"}.items():
    gaf_case("name_" + key, line("b_C2T_6_CCGG") + line(name) + line("c_C2T_7_CC"))
gaf_case("blank_before_name", " " + line() + "\t" + line("b_C2T_6_CCGG"))
gaf_case("crlf", (line() + line("b_C2T_6_CCGG")).replace("\n", "\r\n"), line().replace("\n", "\r\n"))
gaf_case("cr_inside", line(extra=["xx:Z:a\rb"]) + line("b_C2T_6_CCGG"))
gaf_case("cr_makes_a_line", line()[:-1] + "\r" + line("b_C2T_5_CCGG"))
gaf_case("no_final_newline", line() + line("b_C2T_6_CCGG")[:-1], line("c_C2T_6_CC"))
gaf_case("no_final_newline_same_file", line()[:-1], line("c_C2T_5_CC")[:-1])
gaf_case("not_utf8", b(line()) + b(line("b_C2T_6_CCGG"))[:-1] + b"\txx:Z:\xff\n" + b(line("c_C2T_7_CC")))
gaf_case("not_utf8_in_skipped_line", b(line()) + b(line("b_C2T_6_CCGG", {2: "*"}))[:-1] + b"\txx:Z:\xff\n")
gaf_case("not_utf8_cut", b(line()) + b"b_C2T_6_CCGG\t\xe2\x82")
gaf_case("unicode", line("r\u00e9\u4e2d_C2T_6_CCGG", extra=["xx:Z:\U0001f600"]) + line("a\u2028b_C2T_5_ACGT"))
gaf_case("nul", line("r\0_C2T_6_CCGG", extra=["xx:Z:\0"]))
gaf_case("other_blanks_at_ends", "\x0c" + line()[:-1] + "\x1f\n" + "\u00a0" + line("b_C2T_6_CC")[:-1] + "\u2003\n")
gaf_case("long_line", line(extra=["xx:Z:" + "ACGT" * 50000]) + line("b_C2T_6_CCGG"))
gaf_case("many_lines", "".join(line("r%d_C2T_%d_ACGT" % (i, i % 1000), {11: str(i % 61)}) for i in range(30000)),
         "".join(line("r%d_C2T_%d_ACGT" % (i, i % 1000), {5: "<%d" % (i % 7), 11: str(i % 59)}) for i in range(0, 30000, 3)))
gaf_case("both_references_tie", line(), line(fields={5: ">9"}))
gaf_case("both_references_no_score", line(AS=None), line(fields={5: ">9"}, AS=None), timeout=HANG)
gaf_case("merge_error_after", line("a_C2T_5_ACGT", {11: "x"}) + line("a_C2T_5_ACGT", {5: ">2"}), timeout=HANG)


# ---- names that are not UTF-8 text: they work as file names, but the command for vg cannot be written into the log ----
BYTES_WD = b"w\xffd"
align_case("bytes_fq_names", r2=R2, fq1=b"r1\xff.fq", fq2=b"r\xe92.fq")
align_case("bytes_fq_names_gz_compress", r1=gz(R1), r2=gz(R2), fq1=b"r1\xff.fq.gz", fq2=b"\xa0r2.gz", opts=["-compress", "Y"])
align_case("bytes_fq_names_nondirectional_t3", r2=R2, fq1=b"r1\xff.fq", fq2=b"r\xe92.fq", opts=["-directional", "N", "-t", "3"],
           unordered=["wd/alignment.gaf"])
align_case("bytes_fq_missing", r1=None, fq1=b"r1\xff.fq")
align_case("bytes_work_dir", r2=R2, work_dir=BYTES_WD, extra={BYTES_WD + b"/": None})
align_case("bytes_work_dir_se_compress_nondirectional", work_dir=BYTES_WD, extra={BYTES_WD + b"/": None},
           opts=["-compress", "Y", "-directional", "N"])
align_case("bytes_work_dir_old_files", r2=R2, work_dir=BYTES_WD,
           extra={BYTES_WD + b"/report.txt": "old report\n", BYTES_WD + b"/alignment.7.gaf": "old\n",
                  BYTES_WD + b"/alignment.gaf": "old result\n",
                  BYTES_WD + b"/alignment.Ref_C2T.R1_C2T.R2_G2A.log": "old log\n" * 50})
align_case("bytes_work_dir_missing", r2=R2, work_dir=BYTES_WD)
align_case("bytes_work_dir_no_index", r2=R2, work_dir=BYTES_WD, extra={BYTES_WD + b"/": None}, idx=None)
align_case("bytes_vg_path", r2=R2, opts=["-vg_path", b"./vg\xff"], extra={b"vg\xff": Link(FAKEVG)})
align_case("bytes_vg_path_not_there", r2=R2, opts=["-vg_path", b"./vg\xff"])
align_case("bytes_vg_path_no_index", r2=R2, idx=None, opts=["-vg_path", b"./vg\xff"])
align_case("bytes_vg_path_bad_reads", r1="no reads\n", opts=["-vg_path", b"./vg\xff"])
BYTES_INDEX = {b"id\xffx.wl." + (ref + "." + kind).encode(): "x\n" for ref in ("C2T", "G2A") for kind in ("dist", "giraffe.gbz", "min")}
for name, more in (("", []), ("_compress", ["-compress", "Y"]), ("_t4", ["-t", "4"])):
    case("align_bytes_index_prefix" + name, ["Align", "-fq1", "r1.fq", "-fq2", "r2.fq", "-work_dir", "wd", "-index_prefix", b"id\xffx",
                                             "-vg_path", FAKEVG, "-t", "1"] + more,
         files=dict(BYTES_INDEX, **{"r1.fq": R1, "r2.fq": R2, "wd/": None}), env={"FAKEVG_KEEP": "keep"})
case("align_bytes_index_prefix_incomplete", ["Align", "-fq1", "r1.fq", "-work_dir", "wd", "-index_prefix", b"id\xffx",
                                              "-vg_path", FAKEVG, "-t", "1"],
     files={"r1.fq": R1, "wd/": None, b"id\xffx.wl.C2T.dist": "x\n"})
align_case("main_bytes_work_dir", r2=R2, command="Main", work_dir=BYTES_WD, extra={BYTES_WD + b"/": None})
case("align_main_bytes_index_prefix", ["Main", "-fq1", "r1.fq", "-fq2", "r2.fq", "-work_dir", "wd", "-index_prefix", b"id\xffx", "-t", "1"],
     files=dict(BYTES_INDEX, **{"r1.fq": R1, "r2.fq": R2, "wd/": None}), env={"FAKEVG_KEEP": "keep"})


# ---- Main, the whole run: a graph, reads from it, and the alignments that the stand-in for vg prints for them ----
def revcomp(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def treated(seq, rng):
    """the strand after the bisulfite: a C is still there where it is methylated, which is mostly in CG"""
    return "".join("T" if c == "C" and rng.random() >= (0.8 if seq[i + 1:i + 2] == "G" else 0.03) else c for i, c in enumerate(seq))


def converted(seq, kind):
    return seq.replace("C", "T") if kind == "C2T" else seq.replace("G", "A")


def difference(read, stretch, kind):
    """the cs tag of a read on its stretch of the walk, as the aligner has them: both converted"""
    out, run = [], 0
    for x, y in zip(converted(stretch, kind), converted(read, kind)):
        if x == y:
            run += 1
            continue
        if run:
            out.append(":%d" % run)
        run = 0
        out.append("*" + x.lower() + y.lower())
    if run:
        out.append(":%d" % run)
    return "".join(out)


def gaf_record(name, read, quality, walk, walk_length, start, mapq, mate_tag, cs=None, score=None, penalty=4):
    n = len(read)
    cs = cs or ":%d" % n
    same = n - cs.count("*")
    fields = [name, n, 0, n, "+", walk, walk_length, start, start + n, same, n, mapq,
              "AS:i:%d" % (same - penalty * (n - same) if score is None else score),
              "bq:Z:" + quality, "cs:Z:" + cs, "dv:f:0"] + ([mate_tag] if mate_tag else []) + ["pd:b:1"]
    return "\t".join(map(str, fields)) + "\n"


def whole_run(seed=21, n=90, length=30, paired=True, first=1, variants=12, segments=9, penalty=4):
    """(the graph, the reads of file 1, of file 2, {reference: what vg giraffe prints in its run on it})

    The score of an alignment is the number of bases that agree less the penalty for each one that does not. With
    the penalty 4 a read with many differences has a score below 0; where such a read has two alignments that are
    as good as each other, the Python program never ends (it takes the best score from -1 up, finds none, and its
    worker stops). The penalty 0 keeps every score at 0 or above."""
    rng = random.Random(seed)
    last = first + segments - 1
    graph = {i: "".join(rng.choice("ACGCGT") for _ in range(rng.randint(40, 90))) for i in range(first, last + 1)}
    gfa = "H\tVN:Z:1.0\n" + "".join("S\t%d\t%s\n" % (i, s) for i, s in graph.items())
    gfa += "".join("L\t%d\t+\t%d\t+\t0M\n" % (i, i + 1) for i in range(first, last))
    gfa += "W\tsample\t0\tchr1\t0\t%d\t%s\n" % (sum(map(len, graph.values())), "".join(">%d" % i for i in graph))
    # where the sample is not the reference: C>T and G>A, in all of its copies or in some
    sites = [(i, at) for i, seq in graph.items() for at, base in enumerate(seq) if base in "CG"]
    share = {site: rng.choice([1.0, 1.0, 0.5, 0.5, 0.2]) for site in rng.sample(sites, min(variants, len(sites)))}

    def copy_of_sample(i):
        return "".join({"C": "T", "G": "A"}[base] if rng.random() < share.get((i, at), 0) else base for at, base in enumerate(graph[i]))

    r1, r2, runs = [], [], {"C2T": [], "G2A": []}
    for k in range(n):
        a = rng.randint(first, last - 2)
        forward, back = ">%d>%d" % (a, a + 1), "<%d<%d" % (a + 1, a)
        top = rng.random() < 0.5
        upper, sample = graph[a] + graph[a + 1], copy_of_sample(a) + copy_of_sample(a + 1)
        lower = revcomp(upper)
        total = len(upper)
        size = rng.randint(length, 2 * length + 10)
        at = rng.randint(0, total - size)
        fragment = treated((sample if top else revcomp(sample))[at:at + size], rng)
        read1, read2 = fragment[:length], revcomp(fragment[-length:])
        at2 = total - at - size  # where the second read begins on the walk of the other strand
        cs1 = difference(read1, (upper if top else lower)[at:at + length], "C2T")
        cs2 = difference(read2, (lower if top else upper)[at2:at2 + length], "G2A")
        quality1 = "".join(rng.choice("IIIIIIIIF:#") for _ in range(length))
        quality2 = "".join(rng.choice("IIIIIIIIF:#") for _ in range(length))
        r1.append(("read%d" % k, read1, quality1))
        r2.append(("read%d" % k, read2, quality2))
        number = (k + 1) % 1000 if k < n - 1 else 1  # as the conversion of the reads numbers them
        name1, name2 = "read%d_C2T_%d_%s" % (k, number, read1), "read%d_G2A_%d_%s" % (k, number, read2)
        mapq = rng.choice([60, 60, 60, 60, 30, 9, 0])
        # a fragment of the upper strand is found on the reference with C>T, one of the lower strand on that with G>A
        out = runs["C2T" if top else "G2A"]
        other = runs["G2A" if top else "C2T"]
        first_record = gaf_record(name1, read1, quality1, forward if top else back, total, at, mapq, "fn:Z:" + name2 if paired else None, cs1,
                                  penalty=penalty)
        out.append(first_record)
        if paired:
            out.append(gaf_record(name2, read2, quality2, back if top else forward, total, at2, mapq, "fp:Z:" + name1, cs2, penalty=penalty))
        kind = k % 11
        if kind in (3, 4, 5):
            # the first read once more, elsewhere: a worse hit, an equal one far away, an equal one on a walk that shares a segment
            elsewhere = {3: ">%d" % last, 4: ">%d" % last, 5: ">%d>%d" % (a, last)}[kind]
            where = other if k % 2 else out
            where.append(gaf_record(name1, read1, quality1, elsewhere, len(graph[last]) + (len(graph[a]) if kind == 5 else 0), k % 7,
                                    mapq - 1 if kind == 3 else mapq, "fn:Z:" + name2 if paired else None,
                                    score=int(first_record.split("AS:i:")[1].split("\t")[0])))
        if kind == 6:
            other.append("%s\t%d\t*\t*\t*\t*\t*\t*\t*\t*\t*\t255\n" % (name1, length))  # not aligned there
    return gfa, fq(r1), fq(r2), {ref: "".join(lines) for ref, lines in runs.items()}


def main_case(name, opts=(), paired=True, extra=None, seed=21, graph=True, first=1, n=90, variants=12, unordered=(), **kw):
    gfa, r1, r2, runs = whole_run(seed, n=n, paired=paired, first=first, variants=variants)
    files = {"idx.wl.node.replacement.json": '{\n    "CT": {},\n    "GA": {}\n}',
             "gaf/C2T.C2T.R1.fastq.gaf": runs["C2T"], "gaf/G2A.C2T.R1.fastq.gaf": runs["G2A"]}
    if graph:
        files["idx.wl.gfa"] = gfa
    files.update(extra or {})
    # MethylCall writes its lines sorted by segment and position; the order of the Python program follows from the
    # batches in which its workers get the reads (and is the same only where one batch has them all)
    align_case("main_" + name, r1=r1, r2=r2 if paired else None, command="Main", opts=opts, extra=files,
               env={"FAKEVG_GAF_DIR": "gaf"}, unordered=["wd/graph.methyl", "wd/genotype.info.txt"] + list(unordered), **kw)


main_case("whole_pe")
main_case("whole_se", paired=False)
main_case("whole_pe_compress", opts=["-compress", "Y"])
main_case("whole_all_cytosines", opts=["-cg_only", "N"])
main_case("whole_keep_multimapped", opts=["-discard_multimapped", "N", "-cg_only", "N"])
main_case("whole_mapq_30", opts=["-minimum_mapq", "30"])
main_case("whole_identity_100", opts=["-minimum_identity", "100", "-cg_only", "N"])
main_case("whole_genotyping", opts=["-genotyping_cytosine", "Y", "-cg_only", "N"])
main_case("whole_se_genotyping", paired=False, opts=["-genotyping_cytosine", "Y", "-cg_only", "N"])
main_case("whole_nondirectional", opts=["-directional", "N"])
main_case("whole_batch_size", opts=["-batch_size", "7"])
main_case("whole_batch_size_genotyping", opts=["-batch_size", "5", "-genotyping_cytosine", "Y", "-cg_only", "N"])
main_case("whole_batch_size_1", opts=["-batch_size", "1", "-cg_only", "N"])
main_case("whole_seed_22", seed=22, opts=["-cg_only", "N"])
main_case("whole_segments_96_to_104", first=96, opts=["-cg_only", "N"])
main_case("whole_segments_96_to_104_genotyping", first=96, opts=["-cg_only", "N", "-genotyping_cytosine", "Y"])
main_case("whole_segments_9995", first=9995, seed=23)
main_case("whole_600_pairs", n=600, seed=24, opts=["-cg_only", "N", "-batch_size", "64"])
main_case("whole_no_variants", variants=0, opts=["-cg_only", "N", "-genotyping_cytosine", "Y"])
main_case("whole_many_variants", variants=80, n=300, seed=25, opts=["-cg_only", "N", "-genotyping_cytosine", "Y"])
main_case("whole_many_variants_no_genotyping", variants=80, n=300, seed=25, opts=["-cg_only", "N"])
main_case("whole_many_variants_se_batch_size", variants=80, n=300, seed=26, paired=False,
          opts=["-cg_only", "N", "-genotyping_cytosine", "Y", "-batch_size", "16"])
main_case("whole_t3", opts=["-t", "3"], unordered=["wd/alignment.gaf"])
main_case("whole_t3_all_cytosines_batch_size", opts=["-t", "3", "-cg_only", "N", "-batch_size", "9"], unordered=["wd/alignment.gaf"])
main_case("whole_thread_option", opts=["-thread", "2"], unordered=["wd/alignment.gaf"])
# the documented difference of MethylCall: without the graph the Python program ends well, with an empty table
main_case("whole_no_graph", graph=False, accept="c-stops")
# Main does not pass the path of vg on: the vg of the PATH is used, and nothing has to write the option
main_case("bytes_fq_names", fq1=b"r1\xff.fq", fq2=b"r\xe92.fq")
main_case("bytes_vg_path", opts=["-vg_path", b"./vg\xff"])
