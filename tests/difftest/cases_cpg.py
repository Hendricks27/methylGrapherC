"""ConversionRate and MergeCpG on written files.

ConversionRate: utility.estimate_conversion_rate_print (the report of PrepareGenome names the
segment of the lambda phage genome; the counts of that segment in graph.methyl give the rates).
MergeCpG: utility.merge_graph_cytosines (the two cytosines of every CpG of <index_prefix>.cpg.tsv
are put together into graph.cpg.tsv).
"""
import random

from cases_lib import Link, b, case

MARK = "Insert lambda phage genome into genome graph as segment: "
PIECE = 8192  # Python decodes the text of a file in pieces of this many bytes

HEAD = ('Checking vg binary @ vg\nvg version v1.59.0 "Casatico"\nCompiled with g++ (Ubuntu 11.4.0-1ubuntu1~22.04) 11.4.0 on Linux\n'
        "Linked against libstd++ 20230528\nBuilt by anovak@courtyard.gi.ucsc.edu\nSuccess: vg binary seems to be fine\n\n\n")
TAIL = (".\n[IndexRegistry]: Constructing minimizer index.\n"
        "[vg autoindex] Executing command: vg autoindex -g p.wl.G2A.gfa -p p.wl.G2A -w giraffe -t 1\n")


def report(seg="L", head=HEAD, tail=TAIL, end="\n", mark=MARK):
    """The report of PrepareGenome, with the line that names the segment of the lambda phage genome."""
    return b(head) + b(mark) + b(seg) + b(end) + b(tail)


def ml(seg="L", pos=1, strand="+", context="CG", unmet=0, met=0, cov=None, level="0.5", sep="\t", end="\n"):
    """One line of graph.methyl: segment, position, strand, context, unmethylated, methylated, coverage, level."""
    if cov is None:
        cov = unmet + met
    return b(sep).join(b(x) if isinstance(x, (str, bytes)) else b(str(x)) for x in (seg, pos, strand, context, unmet, met, cov, level)) + b(end)


def cat(*parts):
    return b"".join(b(p) for p in parts)


def filler(n, ch=b"x"):
    """n bytes of lines of at most 80 bytes"""
    out = b""
    while n > 80:
        out += ch * 79 + b"\n"
        n -= 80
    return out + (ch * (n - 1) + b"\n" if n else b"")


REPORT = report()
METHYL = cat(ml(seg="10001", pos=12, unmet=5, met=2000),
             ml(pos=3, context="CG", unmet=30, met=10),
             ml(pos=7, context="CHG", unmet=45, met=5),
             ml(pos=9, strand="-", context="CHH", unmet=99, met=1),
             ml(pos=11, strand="-", context="CG", unmet=7, met=0),
             ml(seg="10002", pos=1, context="CHH", unmet=1, met=1))
CONV = ["conversionrate", "-index_prefix", "p", "-work_dir", "wd"]


def conv_case(name, rep=REPORT, methyl=METHYL, args=None, extra=None, **kw):
    """ConversionRate with the report p.prepare.genome.report.txt and wd/graph.methyl (None: not there)."""
    files = {"wd/": None}
    if rep is not None:
        files["p.prepare.genome.report.txt"] = rep
    if methyl is not None:
        files["wd/graph.methyl"] = methyl
    if extra:
        files.update(extra)
    case("conv_" + name, args or CONV, files=files, **kw)


# ---- the usual run, and what is counted ----
conv_case("plain")
conv_case("toy_like", rep=report("10009"),
          methyl=cat(ml(seg="10001", pos=12, unmet=2000, met=0), ml(seg="10009", pos=0, context="CHH", unmet=1998, met=2),
                     ml(seg="10009", pos=5, context="CG", unmet=1990, met=10), ml(seg="10009", pos=8, context="CHG", unmet=2000, met=0)))
conv_case("no_lambda_lines", methyl=cat(ml(seg="1"), ml(seg="2", unmet=5)))
conv_case("methyl_empty", methyl="")
conv_case("only_cg", methyl=ml(unmet=3, met=1))
conv_case("only_chg", methyl=ml(context="CHG", unmet=3, met=1))
conv_case("only_chh", methyl=ml(context="CHH", unmet=1, met=2))
conv_case("other_contexts", methyl=cat(ml(context="CHN", unmet=1, met=2), ml(context="cg", unmet=5, met=5), ml(context="C", unmet=2, met=0)))
conv_case("context_overall", methyl=cat(ml(context="overall", unmet=1, met=3), ml(context="CG", unmet=1, met=0)))
conv_case("context_overall_only", methyl=ml(context="overall", unmet=1, met=3))
conv_case("context_order", methyl=cat(ml(context="CHH", unmet=1, met=2), ml(context="CG", unmet=5, met=5), ml(context="CHH", unmet=7, met=0)))
conv_case("coverage_not_the_sum", methyl=cat(ml(unmet=3, met=1, cov=10), ml(context="CHG", unmet=30, met=0, cov=7)))
conv_case("more_unconverted_than_coverage", methyl=ml(unmet=30, met=0, cov=7))
conv_case("cov_zero_lines", methyl=cat(ml(unmet=3, met=1, cov=0), ml(context="CHG", unmet=0, met=0)))
conv_case("cov_zero_some", methyl=cat(ml(unmet=3, met=1, cov=0), ml(context="CHG", unmet=1, met=1), ml(context="CHH", unmet=9, cov=0)))
conv_case("cov_zero_bad_unmet", methyl=ml(unmet="x", met=1, cov=0))
conv_case("cov_zero_forms", methyl=cat(ml(unmet=3, cov="-0"), ml(unmet=3, cov="+0"), ml(unmet=3, cov="00"), ml(unmet=3, cov="0_0"), ml(context="CHG", unmet=1, cov=4)))
conv_case("context_sum_zero", methyl=cat(ml(unmet=3, cov=5), ml(unmet=3, cov=-5)))
conv_case("context_sum_zero_other_fine", methyl=cat(ml(context="CHH", unmet=1, cov=2), ml(unmet=3, cov=5), ml(unmet=3, cov=-5)))
conv_case("total_zero", methyl=cat(ml(unmet=3, cov=5), ml(context="CHG", unmet=3, cov=-5)))
conv_case("total_zero_three", methyl=cat(ml(unmet=3, cov=5), ml(context="CHG", unmet=3, cov=-7), ml(context="CHH", unmet=1, cov=2)))
conv_case("negative_unmet", methyl=cat(ml(unmet=-3, cov=5), ml(context="CHG", unmet=3, cov=4)))
conv_case("negative_cov", methyl=cat(ml(unmet=3, cov=-5), ml(context="CHG", unmet=3, cov=4)))
conv_case("negative_both", methyl=ml(unmet=-3, cov=-4))
conv_case("negative_zero", methyl=ml(unmet=0, cov=-5))
conv_case("negative_zero_total", methyl=cat(ml(unmet=0, cov=-5), ml(context="CHG", unmet=0, cov=-1)))
conv_case("zero_rate", methyl=cat(ml(unmet=0, cov=5), ml(context="CHG", unmet=0, cov=1)))
conv_case("full_rate", methyl=cat(ml(unmet=5, cov=5), ml(context="CHG", unmet=1, cov=1), ml(context="CHH", unmet=10 ** 9, cov=10 ** 9)))

# ---- the report ----
conv_case("report_missing", rep=None)
conv_case("report_dir", rep=None, extra={"p.prepare.genome.report.txt/": None})
conv_case("report_unreadable", rep=(REPORT, 0))
conv_case("report_empty", rep="")
conv_case("report_link", rep=None, extra={"p.prepare.genome.report.txt": Link("real.txt"), "real.txt": REPORT})
conv_case("report_dangling_link", rep=None, extra={"p.prepare.genome.report.txt": Link("nothing.txt")})
conv_case("report_no_marker", rep=HEAD + TAIL)
conv_case("report_no_marker_methyl_missing", rep=HEAD + TAIL, methyl=None)
conv_case("report_only_marker", rep=MARK + "L\n")
conv_case("marker_nothing_after", rep=report(""), methyl=cat(ml(seg="segment:", unmet=3, met=1), ml(unmet=100, met=0)))
conv_case("marker_only_blanks_after", rep=report(" \t  "), methyl=cat(ml(seg="segment:", unmet=3, met=1), ml(unmet=100, met=0)))
conv_case("marker_several_words", rep=report("a L2 L"))
conv_case("marker_several_words_first_is_not_it", rep=report("L a"), methyl=cat(ml(unmet=3, met=1), ml(seg="a", context="CHH", unmet=1, met=1)))
conv_case("marker_blanks_around", rep=report("  \t L \t "))
conv_case("marker_unicode_blanks", rep=report("\x0b\x0c\x1c\x1d\x1e\x1f\x85\xa0      　L　\x85\x1f"))
conv_case("marker_unicode_blank_inside", rep=report("K L"))
conv_case("marker_not_blanks", rep=report("​L﻿"), methyl=cat(ml(seg="​L﻿", unmet=3, met=1), ml(unmet=100)))
conv_case("marker_twice", rep=report("L", tail=MARK + "M\n" + TAIL), methyl=cat(ml(unmet=3, met=1), ml(seg="M", unmet=9, met=1)))
conv_case("marker_twice_first_empty", rep=report("", tail=MARK + "L\n" + TAIL))
conv_case("marker_not_at_start", rep=report("M", mark=" " + MARK))
conv_case("marker_not_at_start_then_one", rep=report("M", mark=" " + MARK, tail=MARK + "L\n" + TAIL))
conv_case("marker_after_cr", rep=report(head="some text\r"))
conv_case("marker_after_crlf", rep=report(head="some text\r\n", end="\r\n"))
conv_case("marker_ends_with_cr", rep=report(end="\r"))
conv_case("marker_ends_with_cr_at_end", rep=report(end="\r", tail=""))
conv_case("marker_ends_with_crlf_at_end", rep=report(end="\r\n", tail=""))
conv_case("marker_no_newline", rep=report(end="", tail=""))
conv_case("marker_nothing_after_no_newline", rep=report("", end="", tail=""), methyl=ml(seg="segment:", unmet=3, met=1))
conv_case("marker_after_form_feed", rep=report(head="text\x0c"))
conv_case("marker_after_next_line", rep=report(head="text\x85"))
conv_case("marker_after_line_separator", rep=report(head="text "))
conv_case("marker_after_vertical_tab", rep=report(head="text\x0b"))
conv_case("marker_after_nul", rep=report(head="text\x00"))
conv_case("marker_after_bom", rep=report(head="﻿"))
conv_case("marker_without_last_blank", rep=report("L", mark=MARK[:-1]))
conv_case("marker_tab_for_last_blank", rep=report("L", mark=MARK[:-1] + "\t"))
conv_case("marker_other_case", rep=report("L", mark=MARK.lower()))
conv_case("marker_short", rep=report("", mark=MARK[:-3], end="", tail=""))
conv_case("marker_two_blanks", rep=report(" L"))
conv_case("marker_id_with_nul", rep=report("L\x00"), methyl=cat(ml(seg="L\x00", unmet=3, met=1), ml(unmet=100)))
conv_case("marker_id_with_nul_inside", rep=report("L\x00M"), methyl=cat(ml(seg="L\x00M", unmet=3, met=1), ml(unmet=100), ml(seg="L\x00N", unmet=50)))
conv_case("marker_id_nul_only", rep=report("\x00"), methyl=cat(ml(seg="\x00", unmet=3, met=1), ml(seg="", unmet=100), ml(seg="\x00\x00", unmet=100)))
conv_case("marker_id_not_ascii", rep=report("λ-phage"), methyl=cat(ml(seg="λ-phage", unmet=3, met=1), ml(seg="l-phage", unmet=100)))
conv_case("marker_id_long", rep=report("L" * 20000), methyl=cat(ml(seg="L" * 20000, unmet=3, met=1), ml(seg="L" * 19999, unmet=100)))
conv_case("marker_after_long_lines", rep=report(head="a" * 20000 + "\n" + "b" * 8191 + "\n" + "c" * 8192 + "\n" + "d" * 100000 + "\n"))
conv_case("marker_in_long_line", rep=report(head="a" * 20000))
conv_case("marker_like_number", rep=report("0005"), methyl=cat(ml(seg="5", unmet=100), ml(seg="0005", unmet=3, met=1), ml(seg="+0005", unmet=100), ml(seg="0005.0", unmet=100)))


# ---- the report is decoded in pieces: what is behind the line with the segment counts only as far as Python decodes it ----
def report_at(at, end="\r", tail=b"", seg="L"):
    """a report in which the last byte of the line with the segment is the byte at the offset `at`"""
    line = b(MARK) + b(seg) + b(end)
    return filler(at + 1 - len(line)) + line + b(tail)


BAD = b"\xff"  # not UTF-8
for at_name, at in (("", PIECE - 1), ("_second", 2 * PIECE - 1)):
    conv_case("piece%s_lf_last_then_bad" % at_name, rep=report_at(at, "\n", BAD + b"rest\n"))
    conv_case("piece%s_lf_last_then_bad_far" % at_name, rep=report_at(at, "\n", filler(3 * PIECE) + BAD))
    conv_case("piece%s_lf_before_last_then_bad" % at_name, rep=report_at(at - 1, "\n", BAD))
    conv_case("piece%s_lf_early_bad_in_piece" % at_name, rep=report_at(at - 500, "\n", filler(400) + BAD))
    conv_case("piece%s_lf_early_bad_last_of_piece" % at_name, rep=report_at(at - 500, "\n", filler(499) + BAD))
    conv_case("piece%s_lf_early_bad_first_of_next" % at_name, rep=report_at(at - 500, "\n", filler(500) + BAD))
    conv_case("piece%s_lf_early_incomplete_at_piece_end" % at_name, rep=report_at(at - 500, "\n", filler(499) + b"\xe2" + BAD))
    conv_case("piece%s_lf_early_incomplete_at_text_end" % at_name, rep=report_at(at - 500, "\n", filler(400) + b"\xe2\x82"))
    conv_case("piece%s_lf_first_of_next_then_bad" % at_name, rep=report_at(at + 1, "\n", filler(100) + BAD))
    conv_case("piece%s_lf_first_of_next_bad_far" % at_name, rep=report_at(at + 1, "\n", filler(PIECE) + BAD))
    conv_case("piece%s_line_over_the_end" % at_name, rep=report_at(at + 3, "\n", "more\n", seg="K L"))
    conv_case("piece%s_character_over_the_end" % at_name, rep=report_at(at + 2, "\n", "more\n", seg="é L"))
    conv_case("piece%s_id_character_over_the_end" % at_name, rep=report_at(at + 2, "\n", "more\n", seg="Lé"),
              methyl=cat(ml(seg="Lé", unmet=3, met=1), ml(unmet=100)))
    # a "\r" that is the last character that Python has decoded is kept back until more is decoded
    for tail_name, tail in (("end", b""), ("lf", b"\nmore\n"), ("lf_end", b"\n"), ("text", b"more\n"), ("cr", b"\r"), ("cr_text", b"\rmore"),
                            ("bad", BAD), ("bad_later", b"more\n" + BAD), ("bad_last_of_next", filler(PIECE - 1) + BAD),
                            ("bad_first_of_third", filler(PIECE) + BAD), ("incomplete_1", b"\xc3"), ("incomplete_2", b"\xe2\x82"),
                            ("incomplete_3", b"\xf0\x9f\x98"), ("character_2", "é"), ("character_3", "€"), ("character_4", "😀"),
                            ("character_then_bad", b"\xc3\xa9" + BAD), ("character_then_incomplete", b"\xc3\xa9\xe2\x82"),
                            ("lead_then_text", b"\xc3more\n"), ("continuation", b"\xa9"), ("text_then_incomplete", b"more\n\xe2\x82"),
                            ("lf_then_incomplete", b"\n\xe2\x82"), ("piece_then_incomplete", filler(PIECE) + b"\xe2\x82"),
                            ("piece_less_then_incomplete", filler(PIECE - 2) + b"\xe2\x82"),
                            ("piece_less_then_character_over", filler(PIECE - 2) + b"\xe2\x82\xac"),
                            ("piece_less_then_broken_over", filler(PIECE - 2) + b"\xe2\x82" + BAD)):
        conv_case("piece%s_cr_last_%s" % (at_name, tail_name), rep=report_at(at, "\r", tail))
    # the same with the beginning of a character between the "\r" and the end of the piece
    for lead_name, lead, rest in (("1", b"\xc3", b"\xa9"), ("1of3", b"\xe2", b"\x82\xac"), ("2of3", b"\xe2\x82", b"\xac"),
                                  ("1of4", b"\xf0", b"\x9f\x98\x80"), ("2of4", b"\xf0\x9f", b"\x98\x80"), ("3of4", b"\xf0\x9f\x98", b"\x80")):
        at2 = at - len(lead)
        conv_case("piece%s_cr_lead_%s_end" % (at_name, lead_name), rep=report_at(at2, "\r", lead))
        conv_case("piece%s_cr_lead_%s_completed_end" % (at_name, lead_name), rep=report_at(at2, "\r", lead + rest))
        conv_case("piece%s_cr_lead_%s_completed_text" % (at_name, lead_name), rep=report_at(at2, "\r", lead + rest + b"more\n"))
        conv_case("piece%s_cr_lead_%s_completed_then_bad" % (at_name, lead_name), rep=report_at(at2, "\r", lead + rest + b"more\n" + BAD))
        conv_case("piece%s_cr_lead_%s_completed_bad_in_third" % (at_name, lead_name), rep=report_at(at2, "\r", lead + rest + filler(PIECE) + BAD))
        conv_case("piece%s_cr_lead_%s_broken" % (at_name, lead_name), rep=report_at(at2, "\r", lead + b"more\n"))
        conv_case("piece%s_cr_lead_%s_part_end" % (at_name, lead_name), rep=report_at(at2, "\r", lead + rest[:-1]))
        conv_case("piece%s_cr_lead_%s_before_the_last" % (at_name, lead_name), rep=report_at(at2 - 1, "\r", lead + b"x" + BAD))
    conv_case("piece%s_cr_before_last_then_bad" % at_name, rep=report_at(at - 1, "\r", b"x" + BAD))
    conv_case("piece%s_cr_before_last_lf_last_then_bad" % at_name, rep=report_at(at - 1, "\r", b"\n" + BAD))
    conv_case("piece%s_cr_before_last_cr_last_then_bad" % at_name, rep=report_at(at - 1, "\r", b"\r" + BAD))
    conv_case("piece%s_cr_before_last_bad" % at_name, rep=report_at(at - 1, "\r", BAD))
    conv_case("piece%s_cr_first_of_next_then_bad_far" % at_name, rep=report_at(at + 1, "\r", filler(PIECE) + BAD))
    conv_case("piece%s_crlf_last_then_bad" % at_name, rep=report_at(at, "\r\n", BAD))
    conv_case("piece%s_crlf_over_then_bad" % at_name, rep=report_at(at + 1, "\r\n", filler(10) + BAD))
    conv_case("piece%s_crlf_over_bad_in_third" % at_name, rep=report_at(at + 1, "\r\n", filler(PIECE) + BAD))
conv_case("piece_cr_alone_in_last_piece", rep=report_at(3 * PIECE, "\r"))
conv_case("piece_cr_then_only_incomplete_short_text", rep=b(MARK) + b"L\r\xe2\x82")
conv_case("piece_cr_then_incomplete_short_text_more_lines", rep=b(HEAD) + b(MARK) + b"L\r\xf0\x9f")
conv_case("bytes_before_marker", rep=report(head=b"caf\xe9\n"))
conv_case("bytes_latin1_in_marker_line", rep=report(b"L \xe9"))
conv_case("bytes_after_marker_near", rep=report(tail=b"caf\xe9\n"))
conv_case("bytes_surrogate_after_marker", rep=report(tail=b"\xed\xa0\x80\n"))
conv_case("bytes_overlong_after_marker", rep=report(tail=b"\xc0\xaf\n"))
conv_case("bytes_incomplete_at_end_after_marker", rep=report(tail=b"text\xe2\x82"))
conv_case("bytes_incomplete_at_end_of_marker_line", rep=report("L", end=b"\xe2\x82", tail=""))

# ---- graph.methyl as ConversionRate reads it: fields between blanks of any kind ----
conv_case("methyl_missing", methyl=None)
conv_case("methyl_dir", methyl=None, extra={"wd/graph.methyl/": None})
conv_case("methyl_unreadable", methyl=(METHYL, 0))
conv_case("methyl_link", methyl=None, extra={"wd/graph.methyl": Link("../elsewhere"), "elsewhere": METHYL})
conv_case("methyl_blanks_between", methyl=cat(ml(unmet=3, met=1, sep=" "), ml(context="CHG", unmet=1, met=1, sep=" \t "), ml(context="CHH", unmet=1, met=3, sep="　")))
conv_case("methyl_blanks_around", methyl=cat("  \t", ml(unmet=3, met=1, end="  \t \n"), "\x0c", ml(context="CHG", unmet=1, met=1, end="\x1f\n")))
conv_case("methyl_unicode_blanks", methyl=cat(ml(unmet=3, met=1, sep="\x85"), ml(context="CHG", unmet=1, met=1, sep=" "), ml(context="CHH", unmet=1, met=3, sep="\x1c")))
conv_case("methyl_not_blanks", methyl=cat(ml(unmet=3, met=1, sep="​"), ml(context="CHG", unmet=1, met=1)))
conv_case("methyl_empty_field_shifts", methyl=cat("L\t\t+\tCG\t3\t1\t4\t0.25\n", ml(context="CHG", unmet=1, met=1)))
conv_case("methyl_empty_field_shifts_numbers", methyl=cat("L\t\t+\t7\t3\t1\t4\t8\n", ml(context="CHG", unmet=1, met=1)))
conv_case("methyl_empty_first_field", methyl=cat("\tL\t+\tCG\t3\t1\t4\t0.25\n", "\t5\t+\tCG\t3\t1\t4\t0.25\n"), rep=report("5"))
for n in range(1, 8):
    conv_case("methyl_fields_%d" % n, methyl=cat(ml(unmet=3, met=1), "\t".join(["L", "5", "+", "CG", "3", "1", "4", "0.25"][:n]) + "\n"))
conv_case("methyl_fields_5_bad_unmet", methyl="L\t5\t+\tCG\tx\n")
conv_case("methyl_fields_7_cov_zero", methyl="L\t5\t+\tCG\t3\t1\t0\n")
conv_case("methyl_fields_9", methyl=cat(ml(unmet=3, met=1, end="\textra\n")))
conv_case("methyl_fields_many", methyl=cat(ml(unmet=3, met=1, end="\t" + "\t".join("f%d" % i for i in range(3000)) + "\n")))
conv_case("methyl_blank_lines", methyl=cat("\n", "   \n", "\t\t\n", "\x0c\n", ml(unmet=3, met=1), "\n\n", "　\n"))
conv_case("methyl_other_segments_not_looked_at", methyl=cat("K\n", "K\t1\t+\tCG\tx\ty\tz\n", ml(unmet=3, met=1), "LL\tfew\n", "l\tfew\n", " K L\n"))
conv_case("methyl_segment_prefix", methyl=cat(ml(seg="LL", unmet=100), ml(seg="L ", unmet=3, met=1), ml(seg="l", unmet=100), ml(seg="", unmet=100)))
conv_case("methyl_crlf", methyl=METHYL.replace(b"\n", b"\r\n"))
conv_case("methyl_cr", methyl=METHYL.replace(b"\n", b"\r"))
conv_case("methyl_no_final_newline", methyl=METHYL[:-1])
conv_case("methyl_last_line_lambda_no_newline", methyl=cat(ml(seg="K"), ml(unmet=3, met=1, end="")))
conv_case("methyl_one_long_line", methyl=cat(ml(unmet=3, met=1, level="9" * 300000), ml(context="CHG", unmet=1, met=1)))
conv_case("methyl_nul_in_fields", methyl=cat(ml(context="C\x00G", unmet=3, met=1), ml(context="C\x00H", unmet=1, met=1), ml(context="C", unmet=1, met=0)))
conv_case("methyl_nul_in_number", methyl=ml(unmet="3\x00", met=1, cov=4))
conv_case("methyl_nul_in_segment", methyl=cat(ml(seg="L\x00", unmet=100), ml(unmet=3, met=1)))
conv_case("methyl_bytes_first_line", methyl=cat(b"caf\xe9\n", ml(unmet=3, met=1)))
conv_case("methyl_bytes_last_line", methyl=cat(ml(unmet=3, met=1), b"caf\xe9\n"))
conv_case("methyl_bytes_far", methyl=cat(ml(unmet=3, met=1), filler(5 * PIECE), b"\xff\n"))
conv_case("methyl_bytes_in_lambda_line", methyl=cat(ml(unmet=3, met=1, level=b"\xff")))
conv_case("methyl_incomplete_at_end", methyl=cat(ml(unmet=3, met=1), b"K\xe2\x82"))
conv_case("methyl_bom", methyl=cat("﻿", ml(unmet=100), ml(unmet=3, met=1)))
conv_case("methyl_many_lines", methyl=cat(*[ml(seg="L" if i % 3 else "K", pos=i, context=("CG", "CHG", "CHH")[i % 5 % 3], unmet=i % 7, met=i % 11) for i in range(30000)]))
conv_case("methyl_cr_at_piece_end", methyl=cat(filler(PIECE - 16), ml(unmet=3, met=1, level="0", end="\r"), ml(context="CHG", unmet=1, met=1)))
conv_case("methyl_cr_at_piece_end_then_incomplete", methyl=cat(filler(PIECE - 16), ml(unmet=3, met=1, level="0", end="\r"), b"\xe2\x82"))

# ---- the numbers: int() of Python ----
for name, text in (("plus", "+3"), ("minus", "-3"), ("underscore", "1_0"), ("underscores", "1_0_0"), ("zeros", "0003"), ("plus_zeros", "+003"),
                   ("minus_zero", "-0"), ("hex", "0x3"), ("octal", "0o3"), ("float", "3.0"), ("exponent", "1e2"), ("letter", "x"), ("sign_only", "-"),
                   ("two_signs", "--3"), ("plus_minus", "+-3"), ("underscore_first", "_3"), ("underscore_last", "3_"), ("two_underscores", "1__0"),
                   ("underscore_after_sign", "-_3"), ("comma", "1,000"), ("inf", "inf"), ("nan", "nan"), ("true", "True"), ("digits_18", "9" * 18),
                   ("digits_19", "1" + "0" * 18), ("digits_19_zeros", "0" * 18 + "7"), ("digits_30", "1" + "0" * 29), ("digits_5000", "7" * 5000),
                   ("arabic", "٣"), ("fullwidth", "３"), ("devanagari", "३०"), ("superscript", "³"), ("roman", "Ⅲ"),
                   ("mixed_scripts", "3٣"), ("minus_sign", "−3"), ("fullwidth_plus", "＋3")):
    conv_case("int_unmet_" + name, methyl=cat(ml(unmet=text, met=1, cov=40), ml(context="CHG", unmet=1, met=1)))
    conv_case("int_cov_" + name, methyl=cat(ml(unmet=7, met=1, cov=text), ml(context="CHG", unmet=1, met=1)))
conv_case("int_met_is_not_read", methyl=cat(ml(unmet=3, met="x", cov=4), ml(context="CHG", unmet=1, met="", cov=2, sep=" ")))
conv_case("int_level_is_not_read", methyl=ml(unmet=3, met=1, level="x"))
conv_case("int_position_is_not_read", methyl=ml(pos="x", unmet=3, met=1))

# ---- sums and quotients ----
B53 = 2 ** 53
conv_case("sum_to_2_53", methyl=cat(ml(unmet=B53 - 1, cov=B53 - 1), ml(unmet=1, cov=1)))
conv_case("sum_over_2_53", methyl=cat(ml(unmet=B53 - 1, cov=B53 - 1), ml(unmet=2, cov=2)))
conv_case("sum_total_over_2_53", methyl=cat(ml(unmet=B53 - 1, cov=B53 - 1), ml(context="CHG", unmet=2, cov=2)))
conv_case("sum_cov_over_2_53", methyl=cat(ml(unmet=1, cov=B53), ml(unmet=1, cov=1)))
conv_case("sum_minus_2_53", methyl=cat(ml(unmet=-B53, cov=-B53)))
conv_case("sum_under_minus_2_53", methyl=cat(ml(unmet=-B53, cov=-B53), ml(unmet=-1, cov=5)))
conv_case("sum_over_2_53_back_under", methyl=cat(ml(unmet=B53, cov=B53), ml(unmet=5, cov=5), ml(unmet=-10, cov=-10)))
conv_case("sum_18_digits", methyl=cat(ml(unmet=10 ** 17, cov=9 * 10 ** 17), ml(unmet=10 ** 17, cov=9 * 10 ** 17)))
conv_case("sum_18_digits_many", methyl=cat(*[ml(unmet=999999999999999999, cov=999999999999999999) for i in range(40)]))
conv_case("quotient_huge", methyl=ml(unmet=B53, cov=1))
conv_case("quotient_tiny", methyl=ml(unmet=1, cov=B53))
conv_case("quotient_third", methyl=cat(ml(unmet=1, cov=3), ml(context="CHG", unmet=2, cov=3), ml(context="CHH", unmet=1, cov=7)))
conv_case("quotient_exponent_16", methyl=ml(unmet=10 ** 14, cov=1))
conv_case("quotient_exponent_17", methyl=ml(unmet=10 ** 15, cov=1))
conv_case("quotient_exponent_minus_4", methyl=cat(ml(unmet=1, cov=10 ** 6), ml(context="CHG", unmet=1, cov=10 ** 5)))
conv_case("quotient_exponent_minus_5", methyl=cat(ml(unmet=1, cov=10 ** 7), ml(context="CHG", unmet=3, cov=10 ** 8)))
conv_case("quotient_round_half", methyl=cat(ml(unmet=1, cov=800), ml(context="CHG", unmet=1, cov=32), ml(context="CHH", unmet=5, cov=800)))
conv_case("quotient_round_half_more", methyl=cat(ml(unmet=1, cov=1600), ml(context="CHG", unmet=3, cov=1600), ml(context="CHH", unmet=9995, cov=1000000)))
conv_case("quotient_round_up_to_100", methyl=cat(ml(unmet=99995, cov=100000), ml(context="CHG", unmet=999949, cov=1000000), ml(context="CHH", unmet=199999, cov=200000)))
conv_case("quotient_negative_small", methyl=cat(ml(unmet=-1, cov=100000), ml(context="CHG", unmet=1, cov=-30000)))
_r = random.Random(20261205)
for i in range(40):
    lines = []
    for j in range(_r.randrange(1, 12)):
        size = _r.choice((10, 1000, 10 ** 6, 10 ** 9, 10 ** 12, 10 ** 15))
        cov = _r.randrange(1, size)
        unmet = _r.randrange(0, cov + 1) if _r.randrange(5) else _r.randrange(0, size)
        lines.append(ml(seg=_r.choice(("L", "L", "L", "K")), pos=j, context=_r.choice(("CG", "CHG", "CHH", "CHH", "CN")), unmet=unmet, cov=cov))
    conv_case("random_%02d" % i, methyl=cat(*lines))

# ---- the options ----
conv_case("work_dir_default", args=["conversionrate", "-index_prefix", "p"], extra={"graph.methyl": ml(unmet=3, met=1)})
conv_case("work_dir_empty", args=["conversionrate", "-index_prefix", "p", "-work_dir", ""], extra={"graph.methyl": ml(unmet=3, met=1)})
conv_case("work_dir_slash", args=["conversionrate", "-index_prefix", "p", "-work_dir", "wd/"])
conv_case("work_dir_dot", args=["conversionrate", "-index_prefix", "p", "-work_dir", "."], extra={"graph.methyl": ml(unmet=3, met=1)})
conv_case("work_dir_missing", args=["conversionrate", "-index_prefix", "p", "-work_dir", "nowhere"])
conv_case("work_dir_is_file", args=["conversionrate", "-index_prefix", "p", "-work_dir", "p.prepare.genome.report.txt"])
conv_case("work_dir_given_twice", args=["conversionrate", "-work_dir", "nowhere", "-index_prefix", "p", "-work_dir", "wd"])
conv_case("index_prefix_in_dir", args=["conversionrate", "-index_prefix", "idx/p", "-work_dir", "wd"], rep=None, extra={"idx/p.prepare.genome.report.txt": REPORT})
conv_case("index_prefix_empty", args=["conversionrate", "-index_prefix", "", "-work_dir", "wd"], rep=None, extra={".prepare.genome.report.txt": REPORT})
conv_case("index_prefix_not_ascii", args=["conversionrate", "-index_prefix", "gén", "-work_dir", "wd"], rep=None, extra={"gén.prepare.genome.report.txt": REPORT})
conv_case("index_prefix_with_blank", args=["conversionrate", "-index_prefix", "a b", "-work_dir", "wd"], rep=None, extra={"a b.prepare.genome.report.txt": REPORT})
conv_case("command_upper", args=["CONVERSIONRATE", "-index_prefix", "p", "-work_dir", "wd"])
conv_case("command_mixed", args=["ConversionRate", "-work_dir", "wd", "-index_prefix", "p"])
conv_case("other_options", args=["conversionrate", "-index_prefix", "p", "-work_dir", "wd", "-t", "4", "-fq1", "none", "-nothing", "x", "-cg_only", "n"])
conv_case("bad_thread", args=["conversionrate", "-index_prefix", "p", "-work_dir", "wd", "-t", "x"])
conv_case("bad_boolean", args=["conversionrate", "-index_prefix", "p", "-work_dir", "wd", "-compress", "maybe"])
conv_case("option_without_value", args=["conversionrate", "-index_prefix", "p", "-work_dir"])
conv_case("stray_argument", args=["conversionrate", "p", "-work_dir", "wd"])


# =====================================================================================
# MergeCpG
# =====================================================================================
MERGE = ["mergecpg", "-index_prefix", "p", "-work_dir", "wd"]


def cy(seg, pos, met, cov, context="CG", strand="+", unmet=None, **kw):
    """a cytosine of graph.methyl"""
    if unmet is None:
        unmet = cov - met if isinstance(cov, int) and isinstance(met, int) else 0
    return ml(seg=seg, pos=pos, strand=strand, context=context, unmet=unmet, met=met, cov=cov, **kw)


def cpg(ind, seg1, pos1, seg2, pos2, *tags, end="\n"):
    """a line of <index_prefix>.cpg.tsv: the two cytosines of a CpG"""
    return b"\t".join(b(x) if isinstance(x, (str, bytes)) else b(str(x)) for x in (ind, seg1, pos1, seg2, pos2) + tags) + b(end)


CPG = cat(cpg("C0", 1, 5, 1, 6, "Other"), cpg("C1", 1, 9, 2, 0, "Edge"), cpg("C2", 2, 7, 2, 8, "Other"), cpg("C3", 3, 1, 3, 2, "Other"),
          cpg("C4", 4, 0, 4, 1, "Other"), cpg("C5", 5, 3, 6, 0, "Edge", "more"), cpg("C6", 7, 7, 7, 8))
CYT = cat(cy(1, 5, 3, 10), cy(1, 6, 1, 4, strand="-"), cy(1, 9, 0, 5), cy(2, 0, 2, 2, strand="-"), cy(2, 7, 4, 4, context="CHG"), cy(2, 8, 1, 3, strand="-"),
          cy(3, 1, 0, 0), cy(3, 2, 0, 0, strand="-"), cy(4, 0, 7, 9), cy(5, 3, 1, 1), cy(6, 0, 5, 8, strand="-"), cy(9, 9, 1, 1), cy(7, 8, 2, 6, context="CHH"))
GENO = cat("2\t8\tG\tA\t10\tTrue\t*\t*\t*\n", "5\t3\tC\tT\t7\tFalse\n")


def mcpg_case(name, table=CPG, methyl=CYT, geno=None, args=None, extra=None, **kw):
    """MergeCpG with p.cpg.tsv, wd/graph.methyl and wd/genotype.info.txt (None: not there)."""
    files = {"wd/": None}
    if table is not None:
        files["p.cpg.tsv"] = table
    if methyl is not None:
        files["wd/graph.methyl"] = methyl
    if geno is not None:
        files["wd/genotype.info.txt"] = geno
    if extra:
        files.update(extra)
    case("mcpg_" + name, args or MERGE, files=files, **kw)


# ---- the usual run, and what is counted ----
mcpg_case("plain")
mcpg_case("with_genotype", geno=GENO)
mcpg_case("genotype_empty", geno="")
mcpg_case("genotype_of_other_cytosines", geno="8\t1\tG\tA\n1\t50\tG\tA\n")
mcpg_case("genotype_first_cytosine", geno="1\t5\n")
mcpg_case("genotype_second_cytosine", geno="1\t6\n")
mcpg_case("genotype_both_cytosines", geno="1\t6\n1\t5\n1\t5\n")
mcpg_case("genotype_cytosine_without_counts", geno="7\t7\tx\n4\t1\tx\n")
mcpg_case("genotype_all", geno=cat(*["%d\t%d\n" % (s, p) for s in range(10) for p in range(10)]))
mcpg_case("no_cytosines", methyl="")
mcpg_case("table_empty", table="")
mcpg_case("only_non_cg", methyl=cat(cy(1, 5, 3, 10, context="CHG"), cy(1, 6, 1, 4, context="CHH"), cy(1, 9, 1, 4, context="C")))
mcpg_case("context_forms", methyl=cat(cy(1, 5, 3, 10, context="cg"), cy(1, 6, 1, 4, context="CG "), cy(1, 9, 1, 4, context=" CG"), cy(2, 0, 2, 2, context="CGN"),
                                       cy(2, 8, 1, 3, context=""), cy(4, 0, 7, 9, context="CG\x00"), cy(6, 0, 5, 8)))
mcpg_case("one_cytosine_of_two", methyl=cat(cy(1, 5, 3, 10), cy(2, 0, 2, 2), cy(7, 8, 1, 1)))
mcpg_case("same_cytosine_twice_in_a_line", table=cat(cpg("C0", 1, 5, 1, 5), cpg("C1", 1, 6, 1, 6, "x")))
mcpg_case("same_cpg_twice", table=cat(cpg("C0", 1, 5, 1, 6), cpg("C0", 1, 5, 1, 6), cpg("C1", 1, 6, 1, 5)))
mcpg_case("cytosine_given_twice_last_counts", methyl=cat(cy(1, 5, 3, 10), cy(1, 6, 1, 4), cy(1, 5, 100, 200), cy(1, 6, 0, 0)))
mcpg_case("cytosine_cg_then_other_context", methyl=cat(cy(1, 5, 3, 10), cy(1, 5, 100, 200, context="CHG"), cy(1, 6, 1, 4, context="CHH"), cy(1, 6, 1, 4)))
mcpg_case("cov_zero_both", methyl=cat(cy(1, 5, 3, 0), cy(1, 6, 7, 0)))
mcpg_case("cov_zero_one", methyl=cat(cy(1, 5, 3, 0), cy(1, 6, 7, 9)))
mcpg_case("cov_cancels", methyl=cat(cy(1, 5, 3, 5), cy(1, 6, 7, -5), cy(1, 9, 1, -3), cy(2, 0, 1, 2)))
mcpg_case("cov_negative", methyl=cat(cy(1, 5, -3, -5), cy(1, 6, 7, -5), cy(1, 9, -1, 3)))
mcpg_case("met_more_than_cov", methyl=cat(cy(1, 5, 30, 5), cy(1, 6, 7, 1)))
mcpg_case("positions_are_text", methyl=cat(cy(1, "05", 3, 10), cy(1, " 6", 1, 4), cy("01", 9, 1, 4), cy(2, "+0", 2, 2), cy(2, "8.0", 1, 3), cy(4, "0 ", 7, 9), cy("6 ", 0, 5, 8)))
mcpg_case("positions_are_text_in_table", table=cat(cpg("C0", 1, "05", 1, 6), cpg("C1", " 1", 9, 2, 0), cpg("C2", 2, 7, "2 ", 8), cpg("C3", 4, "0", 4, "1.0"), cpg("C4", "5", "3", "6", "+0")))
mcpg_case("names_any_text", table=cat(cpg("a b", "s 1", "x", "é", "€"), cpg("", "s 1", "x", "s 1", "x"), cpg("　i", "é", "€", "nothing", 0)),
          methyl=cat(cy("s 1", "x", 3, 10), cy("é", "€", 1, 4)), geno="é\tx\n")
mcpg_case("toy_like", table=cat(*[cpg("C%d" % i, 10001 + i // 5, 12 + i, 10001 + i // 5, 13 + i, "Other") for i in range(40)]),
          methyl=cat(*[cy(10001 + i // 5, 12 + i + k, (i * 7 + k) % 13, 2000 + i, strand="+-"[k]) for i in range(40) for k in range(2)]),
          geno="10008\t47\tG\tA\t1000\tTrue\t*\t*\t*\n")

# ---- graph.methyl as MergeCpG reads it: exactly eight fields between tabs ----
mcpg_case("methyl_missing", methyl=None)
mcpg_case("methyl_missing_output_there", methyl=None, extra={"wd/graph.cpg.tsv": "old\n"})
mcpg_case("methyl_dir", methyl=None, extra={"wd/graph.methyl/": None})
mcpg_case("methyl_unreadable", methyl=(CYT, 0))
mcpg_case("methyl_fields_7", methyl=cat(cy(1, 5, 3, 10), "1\t6\t-\tCG\t3\t1\t4\n"))
mcpg_case("methyl_fields_9", methyl=cat(cy(1, 5, 3, 10), cy(1, 6, 1, 4, end="\textra\n")))
mcpg_case("methyl_fields_9_not_cg", methyl=cat(cy(1, 5, 3, 10), cy(1, 6, 1, 4, context="CHH", end="\textra\n")))
mcpg_case("methyl_fields_1", methyl="1\n")
mcpg_case("methyl_empty_line", methyl=cat(cy(1, 5, 3, 10), "\n", cy(1, 6, 1, 4)))
mcpg_case("methyl_empty_line_last", methyl=cat(CYT, "\n"))
mcpg_case("methyl_blank_line", methyl=cat(cy(1, 5, 3, 10), " \t \n"))
mcpg_case("methyl_last_field_empty", methyl=cy(1, 5, 3, 10, level=""))
mcpg_case("methyl_last_field_blank", methyl=cy(1, 5, 3, 10, level=" "))
mcpg_case("methyl_last_field_unicode_blank", methyl=cy(1, 5, 3, 10, level="　"))
mcpg_case("methyl_last_field_not_blank", methyl=cat(cy(1, 5, 3, 10, level="​"), cy(1, 6, 1, 4, level="\x00")))
mcpg_case("methyl_first_field_empty", methyl=cy("", 5, 3, 10))
mcpg_case("methyl_first_field_blank_before", methyl=cat(cy(" 1", 5, 3, 10), cy("\x1c1", 6, 1, 4), cy("　1\x85", 9, 2, 3, level="0\x1f")))
mcpg_case("methyl_inner_fields_empty", methyl=cat(cy(1, "", 3, 10, strand=""), cy(1, 6, 1, 4, strand="", unmet="")), table=cat(cpg("C0", 1, "", 1, 6)))
mcpg_case("methyl_blanks_for_tabs", methyl=cy(1, 5, 3, 10, sep=" "))
mcpg_case("methyl_two_tabs", methyl=cy(1, 5, 3, 10, sep="\t\t"))
mcpg_case("methyl_crlf", methyl=CYT.replace(b"\n", b"\r\n"))
mcpg_case("methyl_cr", methyl=CYT.replace(b"\n", b"\r"))
mcpg_case("methyl_no_final_newline", methyl=CYT[:-1])
mcpg_case("methyl_bytes", methyl=cat(CYT, b"caf\xe9\n"))
mcpg_case("methyl_bytes_in_non_cg_line", methyl=cat(CYT, cy(8, 8, 1, 1, context="CHH", level=b"\xff")))
mcpg_case("methyl_incomplete_at_end", methyl=cat(CYT, b"\xe2\x82"))
mcpg_case("methyl_bom", methyl=cat("﻿", CYT), table=cat(cpg("C0", 1, 5, 1, 6), cpg("C1", "﻿1", 5, 1, 6)))
mcpg_case("methyl_nul", methyl=cat(cy("1\x00", 5, 3, 10), cy(1, "6\x00", 1, 4), cy(1, 9, 2, 5)), table=cat(cpg("C0", "1\x00", 5, 1, "6\x00"), cpg("C1", 1, 9, 1, 6), cpg("C2\x00", 1, 9, 1, 9)))
mcpg_case("methyl_unmet_is_not_read", methyl=cat(cy(1, 5, 3, 10, unmet="x"), cy(1, 6, 1, 4, unmet="")))
mcpg_case("methyl_level_is_not_read", methyl=cat(cy(1, 5, 3, 10, level="x"), cy(1, 6, 1, 4, level="1e999")))
for name, text in (("plus", "+3"), ("minus", "-3"), ("underscore", "1_0"), ("zeros", "0003"), ("minus_zero", "-0"), ("blank_before", " 3"), ("blank_after", "3 "),
                   ("blanks_around", " \x0b\x0c 3 \r "), ("blank_inside", "1 0"), ("blank_after_sign", "- 3"), ("only_blanks", "  "), ("file_separator", "\x1c3"),
                   ("unit_separator", "3\x1f"), ("next_line", "\x853"), ("no_break_space", "\xa03"), ("ideographic_space", "3　"), ("nul", "3\x00"), ("nul_before", "\x003"),
                   ("hex", "0x3"), ("float", "3.0"), ("exponent", "1e2"), ("letter", "x"), ("sign_only", "+"), ("underscore_last", "3_"), ("two_underscores", "1__0"),
                   ("digits_18", "9" * 18), ("digits_19", "1" + "0" * 18), ("digits_19_zeros", "0" * 18 + "7"), ("digits_5000", "7" * 5000),
                   ("arabic", "٣"), ("fullwidth", "３"), ("superscript", "³"), ("minus_sign", "−3")):
    mcpg_case("int_met_" + name, methyl=cat(cy(1, 5, text, 10), cy(1, 6, 1, 4)))
    mcpg_case("int_cov_" + name, methyl=cat(cy(1, 5, 3, text), cy(1, 6, 1, 4)))
mcpg_case("int_bad_in_non_cg_line", methyl=cat(cy(1, 5, 3, 10), cy(8, 8, "x", 4, context="CHH")))
mcpg_case("int_bad_cov_in_non_cg_line", methyl=cat(cy(1, 5, 3, 10), cy(8, 8, 1, "", context="CHG")))
mcpg_case("int_sum_of_18_digits", methyl=cat(cy(1, 5, 999999999999999999, 999999999999999999), cy(1, 6, 999999999999999999, 999999999999999999)),
          table=cat(cpg("C0", 1, 5, 1, 6), cpg("C1", 1, 5, 1, 5), cpg("C2", 1, 6, 1, 9)))
mcpg_case("int_sum_of_18_digits_negative", methyl=cat(cy(1, 5, -999999999999999999, -999999999999999999), cy(1, 6, -999999999999999999, -999999999999999999)),
          table=cat(cpg("C0", 1, 5, 1, 6), cpg("C1", 1, 5, 1, 5)))

# ---- genotype.info.txt: read only when it is there; the first two fields of a line name a cytosine ----
mcpg_case("genotype_dir", extra={"wd/genotype.info.txt/": None})
mcpg_case("genotype_unreadable", geno=(GENO, 0))
mcpg_case("genotype_dangling_link", extra={"wd/genotype.info.txt": Link("nothing")})
mcpg_case("genotype_link", extra={"wd/genotype.info.txt": Link("../g.txt"), "g.txt": GENO})
mcpg_case("genotype_link_loop", extra={"wd/genotype.info.txt": Link("genotype.info.txt")})
mcpg_case("genotype_link_to_dir", extra={"wd/genotype.info.txt": Link(".")})
mcpg_case("genotype_dev_null", extra={"wd/genotype.info.txt": Link("/dev/null")})
mcpg_case("genotype_one_field", geno="2\t8\n5\n")
mcpg_case("genotype_one_field_output_there", geno="2\t8\n5\n", extra={"wd/graph.cpg.tsv": "old\n"})
mcpg_case("genotype_empty_line", geno="2\t8\n\n5\t3\n")
mcpg_case("genotype_blank_line_last", geno="2\t8\n \n")
mcpg_case("genotype_two_fields_only", geno="2\t8\n5\t3\n")
mcpg_case("genotype_second_field_empty", geno="2\t\n")
mcpg_case("genotype_second_field_blank", geno="2\t \n")
mcpg_case("genotype_first_field_empty", geno="\t8\n")
mcpg_case("genotype_first_field_empty_three", geno="\t2\t8\n")
mcpg_case("genotype_position_empty_inside", geno="1\t\tG\n", methyl=cat(cy(1, "", 3, 10, strand=""), cy(1, 6, 1, 4)), table=cat(cpg("C0", 1, "", 1, 6), cpg("C1", 1, 6, 1, 6)))
mcpg_case("genotype_blanks_for_tabs", geno="2 8 G A\n")
mcpg_case("genotype_position_forms", geno="2\t08\n5\t 3\n6\t0 \tx\n1\t+5\n 4\t0\n")
mcpg_case("genotype_stripped_at_ends", geno=" 2\t8 \n　5\t3\x1f\n\x1c1\t5\x85\n")
mcpg_case("genotype_crlf", geno=GENO.replace(b"\n", b"\r\n"))
mcpg_case("genotype_cr", geno=GENO.replace(b"\n", b"\r"))
mcpg_case("genotype_crlf_two_fields", geno="2\t8\r\n5\t3\r\n")
mcpg_case("genotype_no_final_newline", geno=GENO[:-1])
mcpg_case("genotype_bytes", geno=cat(GENO, b"\xff\n"))
mcpg_case("genotype_bytes_first", geno=cat(b"\xc3\n", GENO))
mcpg_case("genotype_bytes_in_second_piece", geno=cat(GENO, filler(PIECE), b"x\t\xff\n"))
mcpg_case("genotype_incomplete_at_end", geno=cat(GENO, b"1\t5\xe2\x82"))
mcpg_case("genotype_bom", geno=cat("﻿", "1\t5\n1\t9\n"))
mcpg_case("genotype_nul", geno="1\x00\t5\n1\t9\x00\n")
mcpg_case("genotype_many", geno=cat(*["%d\t%d\tG\tA\n" % (i % 50, i) for i in range(30000)]))
mcpg_case("genotype_duplicates", geno=GENO * 50)
mcpg_case("genotype_long_line", geno=cat("2\t8\t", "x" * 200000, "\n5\t3\n"))

# ---- the table of the CpGs: an index and two cytosines, whatever follows ----
mcpg_case("table_missing", table=None)
mcpg_case("table_missing_output_there", table=None, extra={"wd/graph.cpg.tsv": "old\n"})
mcpg_case("table_dir", table=None, extra={"p.cpg.tsv/": None})
mcpg_case("table_unreadable", table=(CPG, 0))
mcpg_case("table_link", table=None, extra={"p.cpg.tsv": Link("t/real"), "t/real": CPG})
mcpg_case("table_dangling_link", table=None, extra={"p.cpg.tsv": Link("nothing")})
mcpg_case("table_dev_null", table=None, extra={"p.cpg.tsv": Link("/dev/null")})
mcpg_case("table_is_the_output", args=["mergecpg", "-index_prefix", "wd/graph", "-work_dir", "wd"], table=None, extra={"wd/graph.cpg.tsv": CPG})
mcpg_case("table_link_to_the_output", table=None, extra={"p.cpg.tsv": Link("wd/graph.cpg.tsv"), "wd/graph.cpg.tsv": CPG})
mcpg_case("table_link_to_the_output_not_there", table=None, extra={"p.cpg.tsv": Link("wd/graph.cpg.tsv")})
mcpg_case("table_other_name_of_the_output", extra={"wd/graph.cpg.tsv": Link("p.cpg.tsv", hard=True)})
mcpg_case("table_fields_4", table=cat(cpg("C0", 1, 5, 1, 6), "C1\t1\t9\t2\n", cpg("C2", 2, 7, 2, 8)))
mcpg_case("table_fields_4_first", table=cat("C1\t1\t9\t2\n", CPG))
mcpg_case("table_fields_1_last", table=cat(CPG, "C9"))
mcpg_case("table_fields_5", table=cat(cpg("C0", 1, 5, 1, 6), cpg("C1", 1, 9, 2, 0)))
mcpg_case("table_fields_many", table=cat(cpg("C0", 1, 5, 1, 6, *["t%d" % i for i in range(3000)]), cpg("C1", 1, 9, 2, 0)))
mcpg_case("table_empty_line", table=cat(cpg("C0", 1, 5, 1, 6), "\n", cpg("C1", 1, 9, 2, 0)))
mcpg_case("table_empty_line_last", table=cat(CPG, "\n"))
mcpg_case("table_blank_line", table=cat(cpg("C0", 1, 5, 1, 6), "  \t\n"))
mcpg_case("table_last_field_empty", table=cat(cpg("C0", 1, 9, 2, 0), cpg("C1", 1, 5, 1, "")))
mcpg_case("table_last_field_blank", table=cat(cpg("C0", 1, 9, 2, 0), cpg("C1", 1, 5, 1, " ")))
mcpg_case("table_tag_empty", table=cat(cpg("C0", 1, 5, 1, 6, ""), cpg("C1", 1, 9, 2, 0, "", "")))
mcpg_case("table_first_field_empty", table="\t1\t5\t1\t6\tOther\n")
mcpg_case("table_first_field_empty_six", table="\tC\t1\t5\t1\t6\n")
mcpg_case("table_stripped_at_ends", table=cat(" C0\t1\t5\t1\t6 \n", "　C1\t1\t9\t2\t0\x1f\n", "\x0cC2\t2\t7\t2\t8\x0b\n", "\x85C4\t4\t0\t4\t1\xa0\n"))
mcpg_case("table_inner_blanks_kept", table=cat("C0 \t1\t5\t1\t6\n", "C1\t 1\t9\t2\t0\n", "C2\t2\t7 \t2\t8\n", "C4\t4\t0\t4 \t1\n", "C5\t5\t3\t6\t0 \tx\n"))
mcpg_case("table_blanks_for_tabs", table="C0 1 5 1 6\n")
mcpg_case("table_two_tabs", table=cat("C0\t\t1\t5\t1\t6\n", "C1\t1\t\t5\t1\t6\n"), methyl=cat(cy("", 1, 3, 10), cy(5, 1, 1, 4), cy(1, "", 7, 8)))
mcpg_case("table_crlf", table=CPG.replace(b"\n", b"\r\n"))
mcpg_case("table_cr", table=CPG.replace(b"\n", b"\r"))
mcpg_case("table_mixed_line_ends", table=cat(cpg("C0", 1, 5, 1, 6, end="\r"), cpg("C1", 1, 9, 2, 0, end="\r\n"), cpg("C4", 4, 0, 4, 1, end="\n\r"), cpg("C5", 5, 3, 6, 0, end="\r\r")))
mcpg_case("table_no_final_newline", table=CPG[:-1])
mcpg_case("table_index_any_text", table=cat(cpg("Cé€\U0001f600", 1, 5, 1, 6), cpg("C\x00", 1, 9, 2, 0), cpg("C\x7f\x1b[1m", 4, 0, 4, 1), cpg("a b  c", 5, 3, 6, 0), cpg("-", 1, 5, 1, 5)))
mcpg_case("table_bytes", table=cat(CPG, b"\xff\t1\t5\t1\t6\n"))
mcpg_case("table_bytes_in_tag", table=cat(cpg("C0", 1, 5, 1, 6, b"caf\xe9"), CPG))
mcpg_case("table_incomplete_at_end", table=cat(CPG, b"C9\t1\t5\t1\t6\t\xf0\x9f"))
mcpg_case("table_overlong", table=cat(CPG, b"C9\t1\t5\t1\t6\t\xc0\xaf\n"))
mcpg_case("table_surrogate", table=cat(CPG, b"C9\t1\t5\t1\t6\t\xed\xa0\x80\n"))
mcpg_case("table_bom", table=cat("﻿", CPG))
mcpg_case("table_long_line", table=cat(cpg("C0", 1, 5, 1, 6, "x" * 100000), cpg("C1", 1, 9, 2, 0)))
mcpg_case("table_long_index", table=cat(cpg("C" * 70000, 1, 5, 1, 6), cpg("D" * 9000, 1, 9, 2, 0)))

# ---- the result ----
mcpg_case("out_there", extra={"wd/graph.cpg.tsv": "old content\n" * 50})
mcpg_case("out_dir", extra={"wd/graph.cpg.tsv/": None})
mcpg_case("out_read_only", extra={"wd/graph.cpg.tsv": ("old\n", 0o444)})
mcpg_case("out_work_dir_read_only", extra={"wd/": (None, 0o555)})
mcpg_case("out_work_dir_read_only_output_there", extra={"wd/": (None, 0o555), "wd/graph.cpg.tsv": "old\n"})
mcpg_case("out_link", extra={"wd/graph.cpg.tsv": Link("../result.txt")})
mcpg_case("out_link_to_file", extra={"wd/graph.cpg.tsv": Link("../result.txt"), "result.txt": "old\n"})
mcpg_case("out_link_to_methyl", extra={"wd/graph.cpg.tsv": Link("graph.methyl")})
mcpg_case("out_link_to_genotype", geno=GENO, extra={"wd/graph.cpg.tsv": Link("genotype.info.txt")})
mcpg_case("out_link_to_missing_dir", extra={"wd/graph.cpg.tsv": Link("nowhere/result.txt")})
mcpg_case("out_link_loop", extra={"wd/graph.cpg.tsv": Link("graph.cpg.tsv")})
mcpg_case("out_link_to_dir", extra={"wd/graph.cpg.tsv": Link("..")})
mcpg_case("out_dev_null", extra={"wd/graph.cpg.tsv": Link("/dev/null")})
mcpg_case("out_dev_full", extra={"wd/graph.cpg.tsv": Link("/dev/full")})
mcpg_case("out_dev_full_nothing_to_write", methyl="", extra={"wd/graph.cpg.tsv": Link("/dev/full")})
mcpg_case("out_dev_full_table_missing", table=None, extra={"wd/graph.cpg.tsv": Link("/dev/full")})
mcpg_case("out_other_name_of_methyl", extra={"wd/graph.cpg.tsv": Link("wd/graph.methyl", hard=True)})

# ---- the options ----
MOPT = ["mergecpg", "-index_prefix", "p", "-work_dir"]
mcpg_case("work_dir_default", args=["mergecpg", "-index_prefix", "p"], extra={"graph.methyl": CYT, "genotype.info.txt": GENO})
mcpg_case("work_dir_empty", args=MOPT + [""], extra={"graph.methyl": CYT})
mcpg_case("work_dir_slash", args=MOPT + ["wd/"])
mcpg_case("work_dir_dot", args=MOPT + ["."], extra={"graph.methyl": CYT})
mcpg_case("work_dir_missing", args=MOPT + ["nowhere"])
mcpg_case("work_dir_is_file", args=MOPT + ["p.cpg.tsv"])
mcpg_case("work_dir_given_twice", args=["mergecpg", "-work_dir", "nowhere", "-index_prefix", "p", "-work_dir", "wd"])
mcpg_case("work_dir_link", args=MOPT + ["lnk"], extra={"lnk": Link("wd")})
mcpg_case("work_dir_not_ascii", args=MOPT + ["dé €"], methyl=None, extra={"dé €/graph.methyl": CYT, "dé €/genotype.info.txt": GENO})
mcpg_case("index_prefix_missing", args=["mergecpg", "-work_dir", "wd"])
mcpg_case("index_prefix_missing_output_there", args=["mergecpg", "-work_dir", "wd"], extra={"wd/graph.cpg.tsv": "old\n"})
mcpg_case("index_prefix_in_dir", args=["mergecpg", "-index_prefix", "idx/p", "-work_dir", "wd"], table=None, extra={"idx/p.cpg.tsv": CPG})
mcpg_case("index_prefix_empty", args=["mergecpg", "-index_prefix", "", "-work_dir", "wd"], table=None, extra={".cpg.tsv": CPG})
mcpg_case("index_prefix_not_ascii", args=["mergecpg", "-index_prefix", "gén", "-work_dir", "wd"], table=None, extra={"gén.cpg.tsv": CPG})
mcpg_case("index_prefix_with_blank", args=["mergecpg", "-index_prefix", "a b", "-work_dir", "wd"], table=None, extra={"a b.cpg.tsv": CPG})
mcpg_case("index_prefix_given_twice", args=["mergecpg", "-index_prefix", "q", "-work_dir", "wd", "-index_prefix", "p"])
mcpg_case("command_upper", args=["MERGECPG", "-index_prefix", "p", "-work_dir", "wd"])
mcpg_case("command_mixed", args=["MergeCpG", "-work_dir", "wd", "-index_prefix", "p"])
mcpg_case("other_options", args=MERGE + ["-t", "4", "-fq1", "none", "-nothing", "x", "-cg_only", "n", "-full_position", "y", "-genotyping_cytosine", "y"])
mcpg_case("bad_thread", args=MERGE + ["-t", "x"])
mcpg_case("bad_boolean", args=MERGE + ["-compress", "maybe"])
mcpg_case("bad_minimum_identity", args=MERGE + ["-minimum_identity", "x"])
mcpg_case("negative_minimum_mapq", args=MERGE + ["-minimum_mapq", "-1"])
mcpg_case("option_without_value", args=MOPT)
mcpg_case("stray_argument", args=["mergecpg", "p", "-work_dir", "wd"])

# ---- a table that is not UTF-8: what is written before Python notices (it decodes pieces of 8192 bytes) ----
CYT4 = cat(*[cy(1, "%04d" % i, i % 7, 10) for i in range(3000)], cy(1, 9999, 5, 50))


def rows(n, start=0, end="\n"):
    """lines of the table for the cytosines 1:0000, 1:0001, ..."""
    return b"".join(cpg("R%d" % i, 1, "%04d" % i, 1, "x", end=end) for i in range(start, start + n))


def table_at(at, end="\n", after=b"", before=20):
    """a table in which the last byte of a line (of the CpG "L") is the byte at the offset `at`: `before` lines, that line, and `after`"""
    head = rows(before, end=end if end != "\r\n" else "\n")
    start = b"L\t1\t9999\t1\tx\t"
    pad = at + 1 - len(head) - len(start) - len(b(end))
    assert pad >= 1
    return head + start + b"p" * pad + b(end) + b(after)


AFTERS = (("nothing", b""), ("good", rows(3, 100)), ("good_no_newline", rows(3, 100)[:-1]), ("bad_at_once", b"\xff"), ("bad_line", cpg("A", 1, "0100", 1, b"\xff")),
          ("bad_later", cat(rows(3, 100), cpg("A", 1, "0200", 1, b"\xff"), rows(3, 300))), ("bad_in_the_piece_after", cat(rows(3, 100), filler(PIECE), b"\xff\n")),
          ("incomplete_end", b"A\t1\t0100\t1\t\xe2\x82"), ("lead_only", b"\xe2"), ("lead_then_good", cat(b"\xc3\xa9\t1\t0100\t1\tx\n", rows(2, 200))),
          ("blank_then_bad", b" \xff"), ("newline_then_bad", b"\n\xff"), ("cr_then_bad", b"\r\xff"), ("few_fields", b"A\t1\n"), ("few_fields_then_bad", b"A\t1\n\xff"))
for at in (PIECE - 1, 2 * PIECE - 1):
    for ename, end in (("lf", "\n"), ("cr", "\r"), ("crlf", "\r\n")):
        for aname, after in AFTERS:
            mcpg_case("piece_%d_%s_%s" % (at + 1, ename, aname), table=table_at(at, end, after), methyl=CYT4)
for aname, after in AFTERS:
    mcpg_case("piece_crlf_split_%s" % aname, table=table_at(PIECE, "\r\n", after), methyl=CYT4)
    mcpg_case("piece_cr_before_last_byte_%s" % aname, table=table_at(PIECE - 2, "\r", after), methyl=CYT4)
    mcpg_case("piece_cr_first_byte_%s" % aname, table=table_at(PIECE, "\r", after), methyl=CYT4)
for k in (1, 2, 3):  # a character that begins in the last bytes of a piece
    lead = b"\xf0\x9f\x98\x80"[:k]
    mcpg_case("piece_char_split_%d_completed" % k, table=table_at(PIECE - 1 - k, "\n", cat(b"\xf0\x9f\x98\x80\t1\t0100\t1\tx\n", rows(2, 200))), methyl=CYT4)
    mcpg_case("piece_char_split_%d_broken" % k, table=table_at(PIECE - 1 - k, "\n", cat(lead, b"x\t1\t0100\t1\tx\n", rows(2, 200))), methyl=CYT4)
    mcpg_case("piece_char_split_%d_cr_completed" % k, table=table_at(PIECE - 1 - k, "\r", cat(b"\xf0\x9f\x98\x80\t1\t0100\t1\tx\r", rows(2, 200))), methyl=CYT4)
    mcpg_case("piece_char_split_%d_cr_broken" % k, table=table_at(PIECE - 1 - k, "\r", cat(lead, b"x\t1\t0100\t1\tx\r", rows(2, 200))), methyl=CYT4)
    mcpg_case("piece_char_split_%d_cr_end" % k, table=table_at(PIECE - 1 - k, "\r", lead), methyl=CYT4)
mcpg_case("piece_bad_in_first", table=cat(rows(100), b"\xff\n", rows(900, 100)), methyl=CYT4)
mcpg_case("piece_bad_in_third", table=cat(rows(1100), b"\xff\n", rows(900, 1100)), methyl=CYT4)
mcpg_case("piece_bad_last_byte", table=cat(rows(2500), b"\xff"), methyl=CYT4)
mcpg_case("piece_few_fields_late", table=cat(rows(2500), b"A\t1\t2\n", rows(100, 2500)), methyl=CYT4)
mcpg_case("piece_methyl_bad_late", methyl=cat(CYT4, b"\xff\n"), table=rows(50))
mcpg_case("piece_methyl_bad_late_not_cg", methyl=cat(CYT4, cy(8, 8, 1, 1, context=b"CH\xff")), table=rows(50))
mcpg_case("piece_methyl_fields_late", methyl=cat(CYT4, b"1\t2\t3\n"), table=rows(50))
mcpg_case("piece_genotype_bad_late", geno=cat(*["1\t%04d\n" % i for i in range(0, 3000, 3)], b"\xff\n"), methyl=CYT4, table=rows(50))

# ---- many CpGs ----
_m = random.Random(20261206)


def random_merge(n_cpg, n_seg, span, geno_part):
    segs = [str(_m.randrange(1, 10 ** _m.randrange(1, 7))) for _ in range(n_seg)]
    lines = []
    for _ in range(_m.randrange(0, 3 * n_cpg + 2)):
        cov = _m.choice((0, _m.randrange(1, 50), _m.randrange(1, 5000), _m.randrange(1, 10 ** 9)))
        lines.append(cy(_m.choice(segs), _m.randrange(span), _m.randrange(cov + 1), cov, context=_m.choice(("CG",) * 6 + ("CHG", "CHH")), strand=_m.choice("+-")))
    table = []
    for i in range(n_cpg):
        s1, p1 = _m.choice(segs), _m.randrange(span)
        s2, p2 = (s1, p1 + 1) if _m.randrange(5) else (_m.choice(segs), 0)
        table.append(cpg("C%d" % i, s1, p1, s2, p2, *_m.choice(((), ("Other",), ("Edge", "x")))))
    geno = None
    if _m.random() < geno_part:
        geno = cat(*["%s\t%d\t%s\n" % (_m.choice(segs), _m.randrange(span), _m.choice(("G\tA\t10\tTrue", "x", "*\t*"))) for _ in range(_m.randrange(0, n_cpg // 3 + 2))])
    return dict(table=cat(*table), methyl=cat(*lines), geno=geno)


for i in range(30):
    mcpg_case("random_%02d" % i, **random_merge(_m.randrange(1, 60), _m.randrange(1, 8), _m.randrange(2, 30), 0.6))
mcpg_case("random_large", **random_merge(20000, 40, 300, 1.0))
mcpg_case("random_large_sparse", **random_merge(30000, 300, 2000, 1.0))
mcpg_case("large_all_counted", table=cat(*[cpg("C%d" % i, 7, 2 * i, 7, 2 * i + 1, "Other") for i in range(40000)]),
          methyl=cat(*[cy(7, i, i % 11, 20 + i % 5, strand="+-"[i % 2]) for i in range(80000)]))
mcpg_case("large_then_few_fields", table=cat(*[cpg("C%d" % i, 7, 2 * i, 7, 2 * i + 1, "Other") for i in range(40000)], "C\t7\t1\t7\n"),
          methyl=cat(*[cy(7, i, i % 11, 20 + i % 5, strand="+-"[i % 2]) for i in range(80000)]))
mcpg_case("large_to_dev_full", table=cat(*[cpg("C%d" % i, 7, 2 * i, 7, 2 * i + 1, "Other") for i in range(40000)]),
          methyl=cat(*[cy(7, i, i % 11, 20 + i % 5, strand="+-"[i % 2]) for i in range(80000)]), extra={"wd/graph.cpg.tsv": Link("/dev/full")})


# ---- names that are not UTF-8 text: they work as file names, and nothing has to write them as text ----
BYTES_WD = b"w\xffd"
conv_case("bytes_work_dir", args=["conversionrate", "-index_prefix", "p", "-work_dir", BYTES_WD], extra={BYTES_WD + b"/graph.methyl": METHYL})
conv_case("bytes_index_prefix", rep=None, args=["conversionrate", "-index_prefix", b"p\xff", "-work_dir", "wd"],
          extra={b"p\xff.prepare.genome.report.txt": REPORT})
conv_case("bytes_both", rep=None, methyl=None, args=["conversionrate", "-index_prefix", b"\xe9/p\xff", "-work_dir", BYTES_WD],
          extra={b"\xe9/p\xff.prepare.genome.report.txt": REPORT, BYTES_WD + b"/graph.methyl": METHYL})
conv_case("bytes_report_missing", rep=None, args=["conversionrate", "-index_prefix", b"p\xff", "-work_dir", "wd"])
conv_case("bytes_methyl_missing", methyl=None, args=["conversionrate", "-index_prefix", "p", "-work_dir", BYTES_WD])
conv_case("bytes_no_lambda", rep=None, args=["conversionrate", "-index_prefix", b"p\xff", "-work_dir", "wd"],
          extra={b"p\xff.prepare.genome.report.txt": "nothing about a segment\n"})
mcpg_case("bytes_work_dir", args=["mergecpg", "-index_prefix", "p", "-work_dir", BYTES_WD],
          extra={BYTES_WD + b"/graph.methyl": CYT, BYTES_WD + b"/genotype.info.txt": GENO})
mcpg_case("bytes_index_prefix", table=None, geno=GENO, args=["mergecpg", "-index_prefix", b"p\xff", "-work_dir", "wd"],
          extra={b"p\xff.cpg.tsv": CPG})
mcpg_case("bytes_both", table=None, methyl=None, args=["mergecpg", "-index_prefix", b"\xe9/p\xff", "-work_dir", BYTES_WD],
          extra={b"\xe9/p\xff.cpg.tsv": CPG, BYTES_WD + b"/graph.methyl": CYT})
mcpg_case("bytes_table_missing", table=None, args=["mergecpg", "-index_prefix", b"p\xff", "-work_dir", "wd"])
mcpg_case("bytes_methyl_missing", methyl=None, args=["mergecpg", "-index_prefix", "p", "-work_dir", BYTES_WD],
          extra={BYTES_WD + b"/": None})
mcpg_case("bytes_work_dir_missing", methyl=None, args=["mergecpg", "-index_prefix", "p", "-work_dir", BYTES_WD])
