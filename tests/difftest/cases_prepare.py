"""PrepareGenome: the graph with the lambda genome, the two converted graphs, the table of the replaced
segments, the report, and the table of the CpGs of the graph."""
import random

from cases_lib import FAKEVG, Link, case, gzipped

MISSING = object()  # a file that is named on the command line and is not there

LAMBDA = (">J02459.1 Escherichia phage Lambda, complete genome\n"
          "GGGCGGCGACCTCGCGGGTTTTCGCTATTTATGAAAATTTTCCGGTTTAAGGCGTTTCCGTTCTTCTTCG\n"
          "TCATAACTTAATGTTTTTATTTAAAATACCCTCTGAAAAGAAAGGAAACGACAGGTGCTGAAAGCGAGGC\n"
          "TTTTTGGCCTCTGTCGTTTCCTTTCTCTGTTTTTGTCCGTGGAATGAACAATGGAAGTC\n")


def prep_case(name, gfa, lp=None, opts=(), extra=None, env=None, gfa_name="g.gfa", prefix="out/p", lp_name="lambda.fa",
              vg=FAKEVG, **kw):
    files = {"out/": None}
    if gfa is not MISSING:
        files[gfa_name] = gfa
    args = ["PrepareGenome", "-gfa", gfa_name, "-prefix", prefix, "-vg_path", vg, "-t", "1"]
    if lp is not None:
        if lp is not MISSING:
            files[lp_name] = lp
        args += ["-lp", lp_name]
    files.update(extra or {})
    case("prep_" + name, args + list(opts), files=files, env=env, **kw)


def four(name, gfa, lp=LAMBDA, **kw):
    """a graph in the four ways of PrepareGenome: with or without the lambda genome, trimmed or not"""
    prep_case(name, gfa, **kw)
    prep_case(name + "_trim", gfa, opts=["-trim", "Y"], **kw)
    prep_case(name + "_lp", gfa, lp=lp, **kw)
    prep_case(name + "_lp_trim", gfa, lp=lp, opts=["-trim", "Y"], **kw)


# ---- the lines of a graph ----
HEAD = "H\tVN:Z:1.1\n"


def S(name, seq, *tags):
    return "\t".join(["S", str(name), seq] + list(tags)) + "\n"


def L(a, s1, c, s2, cigar="0M", *tags):
    return "\t".join(["L", str(a), s1, str(c), s2, cigar] + list(tags)) + "\n"


def W(walk, sample="smp", hap="1", seq="chr1", start="0", end="50"):
    return "\t".join(["W", sample, hap, seq, start, end, walk]) + "\n"


def hg(chrom, offset, third="SR:i:0"):
    return ["SN:Z:GRCh38." + chrom, "SO:i:%s" % offset, third]


# a graph with a C/T and a G/A site, segments of the reference and others, links in every direction
RICH = (HEAD
        + S(1, "ACGTACGTC", *hg("chr1", 0))
        + S(2, "C", *hg("chr1", 9))
        + S(3, "T")
        + S(4, "GTTACG", *hg("chr1", 10))
        + S(5, "G", *hg("chr1", 16))
        + S(6, "A")
        + S(7, "CGGAAC", *hg("chr1", 17))
        + S(8, "GGCCTTAACG")
        + S(9, "acgtnNCG", *hg("chr2", 100))
        + S(10, "CCGGC", "SN:Z:CHM13.chr1", "SO:i:5", "SR:i:1")
        + S(11, "GC")
        + S(12, "NACGN")
        + L(1, "+", 2, "+") + L(1, "+", 3, "+") + L(2, "+", 4, "+") + L(3, "+", 4, "+")
        + L(4, "+", 5, "+") + L(4, "+", 6, "+") + L(5, "+", 7, "+") + L(6, "+", 7, "+")
        + L(7, "+", 8, "+", "*") + L(8, "-", 9, "+") + L(7, "+", 10, "-") + L(10, "+", 11, "+") + L(11, "-", 8, "-")
        + L(9, "-", 1, "+") + L(12, "-", 1, "+") + L(1, "+", 12, "-", "*", "XX:i:3")
        + W(">1>2>4>5>7>8", sample="A") + W(">1>3>4>6>7>10", sample="B", hap="2") + W("<8<7<6<4<3<1", sample="C", hap="0")
        + "P\tp1\t1+,2+,4+\t*\n")

four("rich", RICH)
prep_case("rich_threads", RICH, lp=LAMBDA, opts=["-thread", "3"])
prep_case("rich_t0", RICH, opts=["-t", "0", "-trim", "Y"])
prep_case("rich_compress", RICH, lp=LAMBDA, opts=["-compress", "Y"])
prep_case("rich_other_options", RICH, lp=LAMBDA, opts=["-trim", "N", "-directional", "N", "-work_dir", "wd", "-fq1", "x.fq"])
prep_case("rich_trim_values", RICH, lp=LAMBDA, opts=["-trim", "yes"])
prep_case("rich_trim_false", RICH, lp=LAMBDA, opts=["-trim", "0"])

# ---- the lambda genome ----
LAMBDAS = {
    "two_records": ">a\nACGT\nCCGG\n>b second\nTTTT\nGGCC\n",
    "lower_case": ">l\nacgtcgCG\nnnNN\n",
    "blank_lines": ">l\n\nACGT\n\n  \nCGCG\n\n",
    "blanks_around": ">l\n  ACGT \t\n\tCGCG  \n",
    "crlf": ">l\r\nACGT\r\nCGCG\r\n",
    "cr_only": ">l\rACGT\rCGCG\r",
    "no_final_newline": ">l\nACGT\nCGCG",
    "blank_before_name": " >l\nACGT\n",
    "name_only": ">l\n",
    "empty": "",
    "only_newline": "\n",
    "only_blanks": "  \n\t\n",
    "no_name": "ACGTCG\nCG\n",
    "tab_inside": ">l\nAC\tGT\nC G\n",
    "greater_inside": ">l\nAC>GT\n",
    "unicode": ">l\nACGé\nCG\n",
    "unicode_blanks": ">l\n　ACGT \nCG\x1c\n",
    "bom": "﻿>l\nACGT\n",
    "not_utf8": b">l\nACG\xff\nCG\n",
    "not_utf8_in_name": b">l \xff\nACG\nCG\n",
    "nul": b">l\nAC\0GT\n",
    "one_long_line": ">l\n" + "ACGTCCGGTA" * 2000 + "\n",
    "many_lines": ">l\n" + "ACGTTGCACG\n" * 3000,
    "star": ">l\n*\n",
    "iupac": ">l\nACGTRYKMSWBDHVN\n",
    "one_base": ">l\nC\n",
}
for key, text in LAMBDAS.items():
    prep_case("lambda_" + key, RICH, lp=text)
    prep_case("lambda_" + key + "_trim", RICH, lp=text, opts=["-trim", "Y"])
prep_case("lambda_missing", RICH, lp=MISSING)
prep_case("lambda_missing_trim", RICH, lp=MISSING, opts=["-trim", "Y"])
prep_case("lambda_directory", RICH, lp=MISSING, extra={"lambda.fa/": None})
prep_case("lambda_unreadable", RICH, lp=(LAMBDA, 0))
prep_case("lambda_gz", RICH, lp=gzipped(LAMBDA), lp_name="lambda.fa.gz")
prep_case("lambda_is_the_graph", RICH, lp=MISSING, lp_name="g.gfa")
prep_case("lambda_empty_name", RICH, lp=MISSING, lp_name="")

# ---- the names of the segments: with the lambda genome they are whole numbers for Python ----
IDS = ["1", "007", " 12 ", "+5", "1_000", "-3", "0", "٣", "１２", "0x10", "1e3", "1.0", "", "abc", "12abc",
       "9" * 19, "9" * 25, "9223372036854775806", "9223372036854775807", "-9223372036854775808", "1__0", "_1", "1_",
       " 5 ", "s1", "-0", "+", "1 2", "\x1c7\x1f"]
for n, ident in enumerate(IDS):
    graph = HEAD + S(ident, "GCGTC") + S(2, "GCAC") + L(ident, "+", 2, "+") + L(2, "-", ident, "-") + W(">%s>2" % ident)
    four("id_%d" % n, graph)
four("id_all_negative", HEAD + S(-5, "ACGT") + S(-2, "CCGG") + L(-5, "+", -2, "+"))
four("id_no_segments", HEAD)
four("id_s_word_line", HEAD + S(1, "ACGT") + "SEQ\tx\tACGT\n")
four("id_s_word_line_number", HEAD + S(1, "ACGT") + "SEQ\t40\tACGT\n")
four("id_s_two_fields", HEAD + S(1, "ACGT") + "S\t7\n" + S(2, "CCGG"))
four("id_s_no_tab", HEAD + S(1, "ACGT") + "S5\tACGT\tCG\n")
four("id_bad_after_good", HEAD + S(1, "ACGT") + S(2, "CCGG") + S("x", "GGCC") + S(3, "TTAA"))

# ---- segment lines ----
OTHERS = S(2, "GCGTC") + S(3, "GCAC") + L(2, "+", 3, "+") + W(">2>3")
S_FORMS = {
    "lower": "S\t1\tacgtcg\n",
    "mixed_iupac": "S\t1\tACGTRYKMcgNn\n",
    "star": "S\t1\t*\n",
    "empty_seq_with_tag": "S\t1\t\tLN:i:0\n",
    "empty_seq": "S\t1\t\n",
    "two_fields": "S\t1\n",
    "one_field": "S\n",
    "s_blank": "S \t1\tACGT\n",
    "blank_s": " S\t1\tACGT\n",
    "tab_s": "\tS\t1\tACGT\n",
    "sequence_word": "SEQ\t1\tACGT\n",
    "s_no_tab": "S1\tACGT\tCG\n",
    "trailing_tabs": "S\t1\tACGT\t\t\n",
    "trailing_blanks": "S\t1\tACGT  \n",
    "inner_empty_tag": "S\t1\tACGT\t\tLN:i:4\n",
    "tags": "S\t1\tACGT\tLN:i:4\tRC:i:10\n",
    "unicode_seq": "S\t1\tACG\u00e9\n",
    "unicode_seq_sharp_s": "S\t1\tAC\u00dfCG\n",
    "unicode_name": "S\ts\u00e9\tACGT\n",
    "unicode_tag": "S\t1\tACGT\tXX:Z:\u00e9\n",
    "seq_with_blank": "S\t1\tAC GT\n",
    "duplicate": "S\t1\tACGT\nS\t1\tCCGG\n",
    "duplicate_other_tags": "S\t1\tACGT\tLN:i:4\nS\t1\tCCGG\tRC:i:1\tXX:i:2\n",
    "form_feed": "S\t1\tACGT\x0c\n",
    "vertical_tab_inside": "S\t1\tAC\x0bGT\n",
    "line_separator_inside": "S\t1\tAC\x1cGT\x1dCG\x1eAA\x85CG\u2028CG\n",
    "nul_inside": "S\t1\tAC\x00GT\n",
    "name_with_blank": "S\ta b\tACGT\n",
    "name_direction_chars": "S\t>1<\tACGT\n",
}
for key, form in S_FORMS.items():
    four("s_" + key, HEAD + form + OTHERS)
four("s_duplicate_after_link", HEAD + S(1, "ACGTC") + S(2, "GG") + L(1, "+", 2, "+") + S(1, "TTCG") + L(2, "+", 1, "+"))
four("s_duplicate_child_after_link", HEAD + S(1, "ACGTC") + S(2, "GG") + L(1, "+", 2, "+") + S(2, "TTCG") + W(">1>2"))
four("s_segments_after_links", HEAD + S(1, "ACGTC") + S(2, "GG") + L(1, "+", 2, "+") + S(3, "CG") + L(2, "+", 3, "-") + S(4, "A"))

# ---- link lines ----
PAIR = S(1, "GCGTC") + S(2, "GCAC")
L_FORMS = {
    "star": "L\t1\t+\t2\t+\t*\n",
    "cigar_5m": "L\t1\t+\t2\t+\t5M\n",
    "cigar_lower": "L\t1\t+\t2\t+\t0m\n",
    "cigar_00m": "L\t1\t+\t2\t+\t00M\n",
    "cigar_empty_with_tag": "L\t1\t+\t2\t+\t\tXX:i:1\n",
    "five_fields": "L\t1\t+\t2\t+\n",
    "five_fields_tab": "L\t1\t+\t2\t+\t\n",
    "four_fields": "L\t1\t+\t2\n",
    "one_field": "L\n",
    "tags": "L\t1\t+\t2\t+\t0M\tXX:i:1\tYY:Z:a\n",
    "minus_minus": "L\t1\t-\t2\t-\t0M\n",
    "plus_minus": "L\t1\t+\t2\t-\t0M\n",
    "minus_plus": "L\t1\t-\t2\t+\t0M\n",
    "strand_empty_first": "L\t1\t\t2\t+\t0M\n",
    "strand_empty_second": "L\t1\t+\t2\t\t0M\n",
    "strands_empty": "L\t1\t\t2\t\t0M\n",
    "strand_long": "L\t1\t+-\t2\t+\t0M\n",
    "strand_long_second": "L\t1\t+\t2\t-+\t0M\n",
    "strand_first_two": "L\t1\t-+\t2\t\t0M\n",
    "strand_words": "L\t1\tplus\t2\tminus\t0M\n",
    "strand_unicode": "L\t1\t\u00e9\t2\t+\t0M\n",
    "strand_unicode_second": "L\t1\t+\t2\t\U0001f600\t0M\n",
    "strand_unicode_only": "L\t1\t\u00e9\t2\t\t0M\n",
    "strand_blank": "L\t1\t \t2\t+\t0M\n",
    "unknown_parent": "L\t9\t+\t2\t+\t0M\n",
    "unknown_child": "L\t1\t+\t9\t+\t0M\n",
    "unknown_both_bad_cigar": "L\t8\t+\t9\t+\t7M\n",
    "self": "L\t1\t+\t1\t+\t0M\n",
    "self_minus": "L\t1\t+\t1\t-\t0M\n",
    "twice": "L\t1\t+\t2\t+\t0M\nL\t1\t+\t2\t+\t0M\n",
    "twice_other_strand": "L\t1\t+\t2\t+\t0M\nL\t1\t-\t2\t-\t*\n",
    "twice_other_strand_first": "L\t1\t-\t2\t-\t*\nL\t1\t+\t2\t+\t0M\n",
    "both_ways": "L\t1\t+\t2\t+\t0M\nL\t2\t+\t1\t+\t0M\n",
    "blank_l": " L\t1\t+\t2\t+\t0M\n",
    "link_word": "LINK\t1\t+\t2\t+\t0M\n",
    "l_blank": "L \t1\t+\t2\t+\t0M\n",
    "name_blanks": "L\t1 \t+\t2\t+\t0M\n",
    "trailing_tab": "L\t1\t+\t2\t+\t0M\t\n",
    "trailing_blank_cigar": "L\t1\t+\t2\t+\t0M \n",
    "cigar_then_blank_field": "L\t1\t+\t2\t+\t0M\t \tXX:i:1\n",
    "star_blank": "L\t1\t+\t2\t+\t* \tXX:i:1\n",
}
for key, form in L_FORMS.items():
    four("l_" + key, HEAD + PAIR + form + W(">1>2"))
four("l_before_segments", HEAD + L(1, "+", 2, "+") + PAIR)
four("l_before_child", HEAD + S(1, "GCGTC") + L(1, "+", 2, "+") + S(2, "GCAC"))
four("l_before_parent", HEAD + S(2, "GCAC") + L(1, "+", 2, "+") + S(1, "GCGTC"))
four("l_many_from_one", HEAD + S(1, "GCGTC") + "".join(S(i, "GCAC"[i % 4:] + "G") for i in range(2, 40))
     + "".join(L(1, "+-"[i % 2], i, "+-"[i % 3 % 2]) for i in range(2, 40)))
four("l_empty_seq_parent", HEAD + S(1, "", "LN:i:0") + S(2, "GCAC") + L(1, "+", 2, "+"))
four("l_empty_seq_child", HEAD + S(1, "GCGTC") + S(2, "", "LN:i:0") + L(1, "+", 2, "+"))
four("l_empty_seq_both_minus", HEAD + S(1, "", "LN:i:0") + S(2, "", "LN:i:0") + L(1, "-", 2, "-"))
four("l_star_sequences", HEAD + S(1, "*") + S(2, "*") + L(1, "+", 2, "+") + L(1, "-", 2, "-") + L(2, "+", 1, "-"))
four("l_one_base_sequences", HEAD + S(1, "C") + S(2, "G") + L(1, "+", 2, "+") + L(1, "-", 2, "-") + L(2, "+", 1, "-")
     + L(2, "-", 1, "+") + L(1, "+", 1, "-") + L(2, "-", 2, "+"))
four("l_n_at_the_ends", HEAD + S(1, "NCGTC") + S(2, "GCAN") + L(1, "-", 2, "+") + L(1, "+", 2, "-") + L(2, "-", 1, "-"))
four("l_lower_case_ends", HEAD + S(1, "gcgtc") + S(2, "gcac") + L(1, "+", 2, "+") + L(1, "-", 2, "-") + L(1, "+", 2, "-"))

# ---- header lines ----
H_FORMS = {
    "none": "",
    "bare": "H\n",
    "tab_only": "H\t\n",
    "several_fields": "H\tVN:Z:1.1\tRS:Z:GRCh38 CHM13\n",
    "two": "H\tVN:Z:1.0\nH\tVN:Z:2.0\tXX:i:1\n",
    "second_bare": "H\tVN:Z:1.0\nH\n",
    "blank_h": " H\tVN:Z:1.0\n",
    "header_word": "HEADER\tVN:Z:1.0\n",
    "h_blank": "H \tVN:Z:1.0\n",
    "trailing_blanks": "H\tVN:Z:1.0  \t \n",
    "inner_empty_fields": "H\t\tVN:Z:1.0\t\tXX:i:2\n",
    "unicode": "H\tVN:Z:\u00e9\u4e2d\n",
    "crlf": "H\tVN:Z:1.0\r\n",
    "long": "H\t" + "XX:Z:" + "h" * 20000 + "\n",
}
for key, form in H_FORMS.items():
    four("h_" + key, form + PAIR + L(1, "+", 2, "+") + W(">1>2"))
four("h_after_segments", PAIR + L(1, "+", 2, "+") + HEAD + W(">1>2"))
four("h_last_line", PAIR + L(1, "+", 2, "+") + W(">1>2") + "H\tVN:Z:9.9\n")

# ---- walk lines (on a graph with a C/T site: segment 3 is replaced by segment 2 in the C to T graph) ----
SITE = (HEAD + S(1, "ACGTC") + S(2, "C") + S(3, "T") + S(4, "GGCG")
        + L(1, "+", 2, "+") + L(1, "+", 3, "+") + L(2, "+", 4, "+") + L(3, "+", 4, "+"))
W_FORMS = {
    "through_replaced": W(">1>3>4"),
    "reverse_through_replaced": W("<4<3<1"),
    "mixed_directions": W(">1<3>4"),
    "only_replaced": W(">3"),
    "replaced_last": W(">1>3"),
    "replaced_first": W(">3>4"),
    "text_before_direction": W("x>1>3>4"),
    "replaced_before_direction": W("3>1>3>4"),
    "no_direction": W("3"),
    "no_direction_other": W("134"),
    "two_directions": W(">1><3>4"),
    "directions_only": W("><><"),
    "one_direction_only": W(">"),
    "direction_last": W(">1>3>"),
    "empty_walk": "W\tsmp\t1\tchr1\t0\t50\t\n",
    "six_fields": "W\tsmp\t1\tchr1\t0\t50\n",
    "one_field": "W\n",
    "more_fields": W(">1>3>4").rstrip("\n") + "\tXX:i:1\tYY:Z:b\n",
    "blanks_in_walk": W(">1> 3 >4"),
    "trailing_blanks": W(">1>3>4").rstrip("\n") + "  \n",
    "trailing_tab": W(">1>3>4").rstrip("\n") + "\t\n",
    "blank_w": " " + W(">1>3>4"),
    "walk_word": "WALK\tsmp\t1\tchr1\t0\t50\t>1>3>4\n",
    "w_blank": "W \tsmp\t1\tchr1\t0\t50\t>1>3>4\n",
    "w_no_tab": "W1\tsmp\t1\tchr1\t0\t50\t>3\n",
    "unknown_nodes": W(">7>3>99"),
    "unicode": W(">1>\u00e9>3"),
    "unicode_direction_like": W("\uff1e1\uff1e3"),
    "names_with_signs": W(">1+>3-"),
    "several": W(">1>2>4", sample="a") + W(">1>3>4", sample="b") + W("<4<3<1", sample="c"),
    "crlf": W(">1>3>4").replace("\n", "\r\n"),
    "no_final_newline": W(">1>3>4").rstrip("\n"),
    "long_walk": W(">1" + ">3>4" * 5000),
    "empty_inner_fields": "W\t\t\t\t\t\t>1>3>4\n",
    "bad_then_good": "W\tsmp\t1\n" + W(">1>3>4"),
    "good_then_bad": W(">1>3>4") + "W\tsmp\t1\n" + W(">1>2>4"),
}
for key, form in W_FORMS.items():
    four("w_" + key, SITE + form)
four("w_before_segments", HEAD + W(">1>3>4") + SITE[len(HEAD):])
four("w_between_segments", HEAD + S(1, "ACGTC") + S(2, "C") + W(">1>3>4") + S(3, "T") + S(4, "GGCG")
     + L(1, "+", 2, "+") + L(1, "+", 3, "+") + L(2, "+", 4, "+") + W("<4<3<1") + L(3, "+", 4, "+"))

# ---- other lines ----
four("other_lines", HEAD + "# a comment\n" + "\n" + "P\tp1\t1+,2+\t*\n" + PAIR + "C\t1\t+\t2\t+\t0\t2M\n" + "\t\n" + "  \n"
     + L(1, "+", 2, "+") + "J\t1\t+\t2\t+\t10\n" + "E\tx\n" + "s\t5\tACGT\n" + "l\t1\t+\t2\t+\t0M\n" + "w\tlower\n"
     + "\u00e9\n" + "X" * 9000 + "\n" + W(">1>2"))
four("other_only_blank_lines", "\n\n  \n\t\n")
four("other_empty_file", "")
four("other_one_newline", "\n")
four("other_only_header", HEAD)
four("other_only_walks", W(">1>2") + W("<2<1"))


# ---- sites of one base: a segment with two children that hold the two bases and lead to the same segment ----
def bubble(alleles, more=""):
    """segment 1, a child for every allele (segments 2, 3, ...), all of them with a link to the last segment"""
    n = len(alleles)
    last = n + 2
    text = HEAD + S(1, "ACGTC") + "".join(S(i + 2, a) for i, a in enumerate(alleles)) + S(last, "GGCG")
    for i in range(n):
        text += L(1, "+", i + 2, "+") + L(i + 2, "+", last, "+")
    text += more
    for i in range(n):
        text += W(">1>%d>%d" % (i + 2, last), sample="w%d" % i) + W("<%d<%d<1" % (last, i + 2), sample="r%d" % i)
    return text


ALLELES = [["C", "T"], ["T", "C"], ["G", "A"], ["A", "G"], ["C", "C"], ["T", "T"], ["G", "G"], ["A", "A"], ["C", "A"],
           ["C", "G"], ["T", "A"], ["T", "G"], ["C", "T", "A"], ["C", "T", "G"], ["C", "T", "T"], ["C", "C", "T"],
           ["T", "C", "C"], ["C", "T", "CT"], ["C", "T", ""], ["C", "T", "GA"], ["C", "T", "G", "A"], ["A", "T", "G", "C"],
           ["C", "T", "ACGT"], ["CT", "C"], ["CT", "T"], ["", "C"], ["", "T"], ["", ""], ["CT", "CT"], ["GA", "A"],
           ["TC", "C"], ["c", "t"], ["C", "t"], ["c", "T"], ["g", "a"], ["*", "C"], ["*", "*"], ["N", "C"], ["CC", "TT"],
           ["C"], ["T"], ["C", "T", "C", "T"], ["G", "A", "A"], ["C", "T", "N"], ["C", "T", "*"], ["Y", "C"],
           ["C", "T", "c", "t"], ["G", "A", "", "N"]]
for alleles in ALLELES:
    four("bub_" + "_".join(a.replace("*", "star") or "empty" for a in alleles), bubble(alleles))

CT = bubble(["C", "T"])
GA = bubble(["G", "A"])
BUBBLES = {
    # the segments after the two children
    "other_grandchildren": CT.replace(L(3, "+", 4, "+"), S(5, "TTCG") + L(3, "+", 5, "+")),
    "child_without_child": CT.replace(L(3, "+", 4, "+"), ""),
    "first_child_without_child": CT.replace(L(2, "+", 4, "+"), ""),
    "child_with_two_children": CT.replace(L(3, "+", 4, "+"), S(5, "TTCG") + L(3, "+", 4, "+") + L(3, "+", 5, "+")),
    "child_same_link_twice": CT.replace(L(3, "+", 4, "+"), L(3, "+", 4, "+") * 2),
    "child_with_two_parents": CT + S(5, "TTCG") + L(5, "+", 3, "+"),
    "first_child_with_two_parents": CT + S(5, "TTCG") + L(5, "+", 2, "+"),
    "parent_link_twice": CT.replace(L(1, "+", 3, "+"), L(1, "+", 3, "+") * 2),
    "parent_link_twice_other_strand": CT.replace(L(1, "+", 3, "+"), L(1, "+", 3, "+") + L(1, "-", 3, "-")),
    "grandchild_is_the_parent": CT.replace(L(2, "+", 4, "+"), L(2, "+", 1, "+")).replace(L(3, "+", 4, "+"), L(3, "+", 1, "+")),
    "grandchild_is_the_other_child": CT.replace(L(3, "+", 4, "+"), L(3, "+", 2, "+")),
    "children_link_each_other": CT.replace(L(2, "+", 4, "+"), L(2, "+", 3, "+")).replace(L(3, "+", 4, "+"), L(3, "+", 2, "+")),
    "child_self_loop": CT.replace(L(3, "+", 4, "+"), L(3, "+", 3, "+")),
    "parent_self_loop": CT + L(1, "+", 1, "+"),
    "parent_self_loop_first": CT.replace(L(1, "+", 2, "+"), L(1, "+", 1, "+") + L(1, "+", 2, "+")),
    "grandchild_back_to_parent": CT + L(4, "+", 1, "+"),
    "grandchild_back_to_child": CT + L(4, "+", 3, "+"),
    # the directions of the links
    "grand_plus_minus": CT.replace(L(3, "+", 4, "+"), L(3, "+", 4, "-")),
    "grand_minus_plus": CT.replace(L(3, "+", 4, "+"), L(3, "-", 4, "+")),
    "grand_minus_minus": CT.replace(L(3, "+", 4, "+"), L(3, "-", 4, "-")),
    "grand_both_minus_minus": CT.replace(L(3, "+", 4, "+"), L(3, "-", 4, "-")).replace(L(2, "+", 4, "+"), L(2, "-", 4, "-")),
    "grand_first_plus_minus": CT.replace(L(2, "+", 4, "+"), L(2, "+", 4, "-")),
    "grand_long_strands": CT.replace(L(3, "+", 4, "+"), "L\t3\t++\t4\t\t0M\n"),
    "grand_empty_strands": CT.replace(L(3, "+", 4, "+"), "L\t3\t\t4\t\t0M\n"),
    "grand_one_strand": CT.replace(L(3, "+", 4, "+"), "L\t3\t+\t4\t\t0M\n"),
    "parent_minus_plus": CT.replace(L(1, "+", 3, "+"), L(1, "-", 3, "+")),
    "parent_plus_minus": CT.replace(L(1, "+", 3, "+"), L(1, "+", 3, "-")),
    "parent_minus_minus_both": CT.replace(L(1, "+", 3, "+"), L(1, "-", 3, "-")).replace(L(1, "+", 2, "+"), L(1, "-", 2, "-")),
    "parent_empty_strands": CT.replace(L(1, "+", 3, "+"), "L\t1\t\t3\t\t0M\n"),
    "star_cigars": CT.replace("\t0M\n", "\t*\n"),
    "star_cigar_one": CT.replace(L(3, "+", 4, "+"), L(3, "+", 4, "+", "*")),
    "links_with_tags": CT.replace("\t0M\n", "\t0M\tXX:i:1\n"),
    # the order of the lines
    "links_first_to_last_child": HEAD + S(1, "ACGTC") + S(2, "C") + S(3, "T") + S(4, "GGCG")
    + L(3, "+", 4, "+") + L(1, "+", 3, "+") + L(2, "+", 4, "+") + L(1, "+", 2, "+") + W(">1>3>4") + W(">1>2>4"),
    "segments_in_other_order": HEAD + S(4, "GGCG") + S(3, "T") + S(2, "C") + S(1, "ACGTC")
    + L(1, "+", 2, "+") + L(1, "+", 3, "+") + L(2, "+", 4, "+") + L(3, "+", 4, "+") + W(">1>3>4"),
    "child_defined_again": CT + S(3, "T") + W(">1>3>4"),
    "child_defined_again_with_links": CT + S(3, "T") + L(1, "+", 3, "+") + L(3, "+", 4, "+"),
    "child_defined_again_other_base": CT + S(3, "G") + L(3, "+", 4, "+"),
    "first_child_defined_again": CT + S(2, "C"),
    "first_child_defined_again_as_t": CT + S(2, "T") + L(2, "+", 4, "+"),
    "parent_defined_again": CT + S(1, "ACGTC"),
    "parent_defined_again_with_links": CT + S(1, "ACGTC") + L(1, "+", 2, "+") + L(1, "+", 3, "+"),
    "grandchild_defined_again": CT + S(4, "GGCG"),
    "walk_before_the_links": HEAD + S(1, "ACGTC") + S(2, "C") + S(3, "T") + S(4, "GGCG") + W(">1>3>4")
    + L(1, "+", 2, "+") + L(1, "+", 3, "+") + L(2, "+", 4, "+") + L(3, "+", 4, "+"),
    # more than one site
    "chain": HEAD + S(1, "ACGTC") + S(2, "C") + S(3, "T") + S(4, "GGCG") + S(5, "T") + S(6, "C") + S(7, "AACG")
    + S(8, "G") + S(9, "A") + S(10, "CCGG") + S(11, "A") + S(12, "G") + S(13, "TTCGA")
    + "".join(L(a, "+", c, "+") for a, c in [(1, 2), (1, 3), (2, 4), (3, 4), (4, 5), (4, 6), (5, 7), (6, 7), (7, 8), (7, 9),
                                              (8, 10), (9, 10), (10, 11), (10, 12), (11, 13), (12, 13)])
    + W(">1>3>4>5>7>9>10>11>13") + W("<13<12<10<8<7<6<4<2<1") + W(">1>2>4>6>7>8>10>12>13"),
    "sites_in_reverse_order": HEAD + S(13, "TTCGA") + S(12, "T") + S(11, "C") + S(10, "CCGG") + S(9, "T") + S(8, "C")
    + S(7, "AACG") + S(3, "T") + S(2, "C") + S(1, "ACGTC")
    + "".join(L(a, "+", c, "+") for a, c in [(10, 11), (10, 12), (11, 13), (12, 13), (7, 8), (7, 9), (8, 10), (9, 10),
                                              (1, 2), (1, 3), (2, 7), (3, 7)])
    + W(">1>3>7>9>10>12>13"),
    "two_sites_one_grandchild": HEAD + S(1, "ACGTC") + S(2, "C") + S(3, "T") + S(4, "GGCG") + S(5, "AA") + S(6, "C")
    + S(7, "T") + "".join(L(a, "+", c, "+") for a, c in [(1, 2), (1, 3), (2, 4), (3, 4), (5, 6), (5, 7), (6, 4), (7, 4)])
    + W(">1>3>4") + W(">5>7>4"),
    "site_below_a_child": HEAD + S(1, "ACGTC") + S(2, "C") + S(3, "T") + S(4, "G") + S(5, "A") + S(6, "GGCG")
    + "".join(L(a, "+", c, "+") for a, c in [(1, 2), (1, 3), (2, 4), (3, 4), (1, 5), (5, 6), (4, 6)]) + W(">1>3>4>6") + W(">1>5>6"),
    "t_allele_leads_to_g_a_site": HEAD + S(1, "ACGTC") + S(2, "C") + S(3, "T") + S(4, "GG") + S(5, "G") + S(6, "A") + S(7, "CG")
    + "".join(L(a, "+", c, "+") for a, c in [(1, 2), (1, 3), (2, 4), (3, 4), (4, 5), (4, 6), (5, 7), (6, 7), (7, 1)])
    + W(">1>3>4>6>7"),
    "site_on_the_minus_strand": GA.replace("\t+\t", "\t-\t"),
}
for key, graph in BUBBLES.items():
    four("bub_" + key, graph)

# names that are not numbers (without the lambda genome), and names that the table of replacements has to quote
NAMES = {
    "words": ["root", "c", "t", "end"],
    "quotes": ['"p"', 'c"1', "t\\1", "e/2"],
    "control": ["p\x01", "c\x08", "t\x0c\x1f", "e\x7f"],
    "unicode": ["pé", "c中", "t\U0001f600", "eß"],
    "blanks": ["p 1", "c 1", "t 1", "e 1"],
    "numbers_like": ["01", "1.0", "1e0", "+1"],
    "long": ["p" * 300, "c" * 300, "t" * 9000, "e" * 300],
    "directions": ["a>b", "c<d", "t>", "<e"],
    "same_but_case": ["N", "n", "Nn", "nN"],
}
for key, (p, c, t, e) in NAMES.items():
    graph = (HEAD + S(p, "ACGTC") + S(c, "C") + S(t, "T") + S(e, "GGCG")
             + L(p, "+", c, "+") + L(p, "+", t, "+") + L(c, "+", e, "+") + L(t, "+", e, "+")
             + W(">%s>%s>%s" % (p, t, e)) + W("<%s<%s<%s" % (e, t, p)))
    prep_case("bub_names_" + key, graph)
    prep_case("bub_names_" + key + "_trim", graph, opts=["-trim", "Y"])

# ---- the text of the graph file ----
ENDS = ["\n", "\r\n", "\r"]
four("text_crlf", RICH.replace("\n", "\r\n"))
four("text_cr_only", RICH.replace("\n", "\r"))
four("text_mixed_line_ends", "".join(line + ENDS[i % 3] for i, line in enumerate(RICH.split("\n")[:-1])))
four("text_cr_inside_lines", RICH.replace("\tSR:i:0", "\rSR:i:0"))
four("text_cr_inside_walks", SITE + W(">1>3\r>4") + W(">1>2>4"))
four("text_no_final_newline", RICH[:-1])
four("text_no_final_newline_link", (HEAD + PAIR + W(">1>2") + L(1, "+", 2, "+"))[:-1])
four("text_no_final_newline_link_tag", (HEAD + PAIR + W(">1>2") + L(1, "+", 2, "+", "0M", "XX:i:1"))[:-1])
four("text_no_final_newline_segment", (HEAD + PAIR)[:-1])
four("text_no_final_newline_segment_tags", (HEAD + S(1, "GCGTC") + S(2, "GCAC", *hg("chr1", 5)))[:-1])
four("text_no_final_newline_walk", (HEAD + PAIR + L(1, "+", 2, "+") + W(">1>2"))[:-1])
four("text_no_final_newline_header", (PAIR + HEAD)[:-1])
four("text_no_final_newline_other", HEAD + PAIR + "# the end")
four("text_final_cr", RICH[:-1] + "\r")
four("text_final_blanks", RICH + "  \t ")
four("text_final_blank_lines", RICH + "\n\n\n")
four("text_bom", "\ufeff" + RICH)
four("text_bom_before_segment", "\ufeff" + RICH[len(HEAD):])
four("text_blanks_at_line_ends", "".join(line + [" ", "\t", "\u3000", "\x1c", "\x0b\x0c", "\u2028", "\x85", ""][i % 8] + "\n"
                                         for i, line in enumerate(RICH.split("\n")[:-1])))
four("text_blanks_at_line_starts", "".join([" ", "\t", "\u3000", "\x1c", "\x0c", "\u00a0", ""][i % 7] + line + "\n"
                                           for i, line in enumerate(SITE.split("\n")[:-1])))
four("text_nul_bytes", RICH.replace("GTTACG", "GTT\0CG"))
four("text_nul_lines", RICH.replace("\nS\t3", "\n\0\n\0S\t30\tACGT\nS\t3"))
four("text_form_feeds_between_lines", RICH.replace("\n", "\n\x0c"))
four("text_utf16", RICH.encode("utf-16"))
four("text_latin1_header", b"H\tVN:Z:\xe9\n" + SITE[len(HEAD):].encode())

# a graph of some size: errors in the text come up piece by piece (a piece is 8192 bytes)
BIG = (HEAD + "".join(S(i, "ACGTTGCACG" * 3 + "ACGT"[i % 4:]) for i in range(1, 801))
       + "".join(L(i, "+", i + 1, "+") for i in range(1, 800)) + W("".join(">%d" % i for i in range(1, 801)))).encode()
four("text_big", BIG)
for offset in (0, 100, 8191, 8192, 8193, 16383, 16384, 16500, 32768, 40000, len(BIG) - 3000, len(BIG) - 2, len(BIG) - 1):
    bad = BIG[:offset] + b"\xff" + BIG[offset + 1:]
    name = "text_not_utf8_at_%d" % offset if offset < 45000 else "text_not_utf8_%d_before_end" % (len(BIG) - offset)
    prep_case(name, bad)
    prep_case(name + "_lp", bad, lp=LAMBDA)
four("text_not_utf8_after_end", BIG + b"\xff")
four("text_not_utf8_cut_character_at_end", BIG + b"\xe4\xb8")
four("text_not_utf8_cut_character_last_line", BIG[:-1] + b"\xe4\xb8")
four("text_not_utf8_cut_character_short_file", HEAD.encode() + b"S\t1\tACGT\n#\xf0\x9f")
four("text_not_utf8_in_skipped_line", HEAD.encode() + b"# \xc3\x28\n" + PAIR.encode())
four("text_not_utf8_overlong", HEAD.encode() + b"# \xc0\xaf\n" + PAIR.encode())
four("text_not_utf8_surrogate", HEAD.encode() + b"# \xed\xa0\x80\n" + PAIR.encode())
four("text_not_utf8_too_high", HEAD.encode() + b"# \xf4\x90\x80\x80\n" + PAIR.encode())
# characters of several bytes that lie across the end of a piece are fine
for char, start in (("\u00e9", 8191), ("\u4e2d", 8190), ("\u4e2d", 8191), ("\U0001f600", 8189), ("\U0001f600", 8190),
                    ("\U0001f600", 8191), ("\u00e9", 16383), ("\u00e9", 8192)):
    fill = start - len(HEAD) - 1
    text = HEAD + "#" + "x" * fill + char + "\n" + SITE[len(HEAD):] + W(">1>3>4")
    assert text.encode().index(char.encode()) == start
    four("text_character_%d_bytes_at_%d" % (len(char.encode()), start), text)
for cut in (b"\xe4\xb8", b"\xf0\x9f\x98", b"\xc3"):
    data = HEAD.encode() + b"#" + b"x" * (8192 - len(cut) - len(HEAD) - 1) + cut + b"\n" + SITE[len(HEAD):].encode()
    assert data.index(cut) + len(cut) == 8192
    prep_case("text_not_utf8_cut_%d_bytes_at_piece_end" % len(cut), data)
# a carriage return as the last character of a piece, the line feed in the next one
for end, name in (("\r\n", "crlf"), ("\r", "cr"), ("\r\r\n", "cr_crlf")):
    text = HEAD + "#" + "x" * (8191 - len(HEAD) - 1) + end + SITE[len(HEAD):] + W(">1>3>4")
    assert text.encode()[8191:8192] == b"\r"
    four("text_%s_across_pieces" % name, text)

# long lines
four("text_long_sequence", HEAD + S(1, "ACGTTGCACG" * 10000) + S(2, "CG" * 40000 + "C") + S(3, "G" + "TACG" * 3000)
     + L(1, "+", 2, "+") + L(2, "+", 3, "+") + L(3, "-", 1, "-") + W(">1>2>3"))
four("text_long_tags", HEAD + S(1, "ACGTC", "XX:Z:" + "t" * 70000, "SN:Z:GRCh38.chr1", "SO:i:7") + S(2, "GCG", *hg("chr1", 12))
     + L(1, "+", 2, "+"))
four("text_long_name", HEAD + S("7" * 18, "ACGTC") + S("n" * 70000, "GCG") + L("7" * 18, "+", "n" * 70000, "+")
     + W(">" + "7" * 18 + ">" + "n" * 70000))
four("text_many_short_lines", HEAD + "".join(S(i, "CG") for i in range(1, 5001)) + "".join(L(i, "+", i + 1, "+") for i in range(1, 5000)))

# ---- files and directories ----
GRAPH = SITE + W(">1>3>4")
REPORT = "out/p.prepare.genome.report.txt"
prep_case("fs_prefix_missing_directory", GRAPH, prefix="nodir/p")
prep_case("fs_prefix_missing_directory_lp_trim", GRAPH, lp=LAMBDA, prefix="nodir/p", opts=["-trim", "Y"])
prep_case("fs_prefix_below_a_file", GRAPH, prefix="g.gfa/p")
prep_case("fs_prefix_name_too_long", GRAPH, prefix="out/" + "p" * 230)
prep_case("fs_prefix_name_longest", GRAPH, prefix="out/" + "p" * 229)
prep_case("fs_readonly_directory", GRAPH, extra={"out/": (None, 0o555)})
prep_case("fs_readonly_directory_report_there", GRAPH, extra={"out/": (None, 0o555), REPORT: "old\n" * 50})
OLD = {REPORT: "old report\n" * 2000, "out/p.wl.gfa": "old\n" * 5000, "out/p.wl.C2T.gfa": "old\n" * 5000,
       "out/p.wl.G2A.gfa": "old\n" * 5000, "out/p.wl.node.replacement.json": "{}" * 3000, "out/p.cpg.tsv": "old\n" * 3000}
for n, name in enumerate(OLD):
    there = {k: OLD[k] for k in list(OLD)[:n + 1]}
    there["out/"] = (None, 0o555)
    prep_case("fs_readonly_directory_%d_files_there" % (n + 1), GRAPH, extra=there)
    prep_case("fs_readonly_directory_%d_files_there_lp_trim" % (n + 1), GRAPH, lp=LAMBDA, opts=["-trim", "Y"], extra=there)
    four("fs_readonly_file_" + name[6:].replace(".", "_"), GRAPH, extra={name: (OLD[name], 0o444)})
    four("fs_directory_" + name[6:].replace(".", "_"), GRAPH, extra={name + "/": None})
OLD.update({"out/p.wl.C2T.dist": "old\n" * 100, "out/p.wl.C2T.min": "old\n" * 100, "out/p.wl.G2A.giraffe.gbz": "old\n" * 100})
four("fs_outputs_there", GRAPH, extra=OLD)

prep_case("fs_gfa_missing", MISSING)
prep_case("fs_gfa_missing_lp", MISSING, lp=LAMBDA)
prep_case("fs_gfa_missing_output_there", MISSING, extra={"out/p.wl.gfa": "old\n"})
prep_case("fs_gfa_missing_lp_missing", MISSING, lp=MISSING)
prep_case("fs_gfa_directory", MISSING, extra={"g.gfa/": None})
prep_case("fs_gfa_directory_lp", MISSING, lp=LAMBDA, extra={"g.gfa/": None})
prep_case("fs_gfa_directory_output_there", MISSING, extra={"g.gfa/": None, "out/p.wl.gfa": "old\n"})
prep_case("fs_gfa_unreadable", (GRAPH, 0))
prep_case("fs_gfa_unreadable_lp", (GRAPH, 0), lp=LAMBDA)
prep_case("fs_gfa_unreadable_output_there", (GRAPH, 0), extra={"out/p.wl.gfa": "old\n"})
prep_case("fs_gfa_empty_name", MISSING, gfa_name="")
prep_case("fs_gfa_is_the_output", MISSING, gfa_name="out/p.wl.gfa", extra={"out/p.wl.gfa": GRAPH})
prep_case("fs_gfa_is_the_output_lp_trim", MISSING, lp=LAMBDA, opts=["-trim", "Y"], gfa_name="out/p.wl.gfa",
          extra={"out/p.wl.gfa": GRAPH})
prep_case("fs_gfa_is_the_output_other_spelling", MISSING, gfa_name="out/../out/./p.wl.gfa", extra={"out/p.wl.gfa": GRAPH})
prep_case("fs_gfa_symlink_to_the_output", Link("out/p.wl.gfa"), extra={"out/p.wl.gfa": GRAPH})
prep_case("fs_output_symlink_to_the_gfa", GRAPH, extra={"out/p.wl.gfa": Link("../g.gfa")})
prep_case("fs_output_hard_link_of_the_gfa", GRAPH, extra={"out/p.wl.gfa": Link("g.gfa", hard=True)})
prep_case("fs_output_dangling_symlink", GRAPH, extra={"out/p.wl.gfa": Link("elsewhere.gfa")})
prep_case("fs_output_symlink_to_other_file", GRAPH, lp=LAMBDA, extra={"out/p.wl.gfa": Link("../other.gfa"), "other.gfa": "old\n" * 100})
prep_case("fs_output_symlink_to_directory", GRAPH, extra={"out/p.wl.gfa": Link("../d"), "d/": None})
prep_case("fs_gfa_symlink", Link("real.gfa"), lp=LAMBDA, extra={"real.gfa": GRAPH})
prep_case("fs_gfa_dangling_symlink", Link("nothing.gfa"))
prep_case("fs_gfa_dangling_symlink_output_there", Link("nothing.gfa"), extra={"out/p.wl.gfa": "old\n"})
prep_case("fs_report_symlink", GRAPH, extra={REPORT: Link("../report.txt")})
prep_case("fs_report_symlink_to_the_gfa", GRAPH, extra={REPORT: Link("../g.gfa")})
prep_case("fs_cpg_table_is_the_gfa", GRAPH, lp=LAMBDA, extra={"out/p.cpg.tsv": Link("../g.gfa")})
prep_case("fs_converted_is_the_gfa", GRAPH, extra={"out/p.wl.C2T.gfa": Link("../g.gfa")})
prep_case("fs_converted_is_the_gfa_trim", GRAPH, opts=["-trim", "Y"], extra={"out/p.wl.C2T.gfa": Link("../g.gfa")})
prep_case("fs_lambda_is_the_output", GRAPH, lp=MISSING, lp_name="out/p.wl.gfa", extra={"out/p.wl.gfa": LAMBDA})

# the prefix goes into the command line of vg as it is
PREFIXES = {
    "blank": "out/my p",
    "semicolon": "out/p;echo hi",
    "current_directory": "p",
    "ends_with_slash": "out/",
    "empty": "",
    "dot": ".",
    "variable": "out/p$UNSET_VARIABLE_OF_THE_TEST",
    "star": "out/p*",
    "question_mark": "out/?",
    "quote": "out/p'q",
    "double_quote": 'out/p"q',
    "hash": "out/p #q",
    "backslash": "out/p\\q",
    "unicode": "out/pé中",
    "tilde": "~nobody_of_the_test/p",
    "dashes": "out/-p",
    "redirect": "out/p>q",
    "parentheses": "out/p(q)",
    "brace": "out/{a,b}",
    "tab": "out/p\tq",
    "two_slashes": "out//p",
    "dot_slash": "./out/./p",
}
for key, prefix in PREFIXES.items():
    prep_case("fs_prefix_" + key, GRAPH, prefix=prefix)
    prep_case("fs_prefix_" + key + "_lp_trim", GRAPH, lp=LAMBDA, opts=["-trim", "Y"], prefix=prefix)

prep_case("fs_gfa_name_blank", GRAPH, lp=LAMBDA, gfa_name="my g.gfa")
prep_case("fs_gfa_name_unicode", GRAPH, lp=LAMBDA, gfa_name="gräph.gfa")
prep_case("fs_gfa_in_directory", GRAPH, lp=LAMBDA, gfa_name="graphs/deep/g.gfa")
four("fs_gfa_name_gz_plain_text", GRAPH, gfa_name="g.gfa.gz")
four("fs_gfa_name_gz_empty", "", gfa_name="g.gfa.gz")
four("fs_gfa_name_gz_one_newline", "\n", gfa_name="g.gfa.gz")
four("fs_gfa_name_gz_compressed", gzipped(GRAPH), gfa_name="g.gfa.gz")
prep_case("fs_gfa_compressed", gzipped(GRAPH))
prep_case("fs_gfa_name_upper_gz", GRAPH, lp=LAMBDA, gfa_name="g.gfa.GZ")
prep_case("fs_gfa_name_gzip", GRAPH, lp=LAMBDA, gfa_name="g.gfa.gzip")
prep_case("fs_gfa_name_only_gz", GRAPH, gfa_name=".gz")
prep_case("fs_gfa_name_gz_header_only", "H\tVN:Z:1.1\n", gfa_name="g.gfa.gz")
prep_case("fs_gfa_name_gz_one_character", "#", gfa_name="g.gfa.gz")
prep_case("fs_gfa_name_gz_blank_lines", "\n\n", gfa_name="g.gfa.gz")

# ---- vg ----
four("vg_autoindex_fails", GRAPH, env={"FAKEVG_AUTOINDEX_RC": "1"})
prep_case("vg_autoindex_new_files", GRAPH, lp=LAMBDA, env={"FAKEVG_AUTOINDEX_NEW": "1"})
four("vg_missing", GRAPH, vg="/nonexistent/dir/vg")
prep_case("vg_not_executable", GRAPH, vg="./g.gfa")
prep_case("vg_empty_path", GRAPH, vg="")
prep_case("vg_version_stderr", GRAPH, env={"FAKEVG_VERSION_ERR": "warning: something about vg"})
prep_case("vg_version_fails", GRAPH, env={"FAKEVG_VERSION_RC": "9"})
VERSIONS = {
    "other_text": "something else\n",
    "empty": "",
    "not_utf8": b"vg version v1.59.0 \xff\n",
    "not_utf8_second_line": b"vg version v1.59.0\nBuilt by \xe9\n",
    "no_final_newline": "vg version v1.59.0",
    "crlf": "vg version v1.59.0\r\nline two\r\n",
    "cr_only": "vg version v1.59.0\rline two\r",
    "unicode": "vg version v1.59.0 é中\U0001f600\n",
    "nul": b"vg version v1.59.0\n\0\0\n",
    "blank_lines": "\n\nvg version v1.59.0\n\n\n",
    "twice": "vg version v1.59.0\nvg version v1.60.0\n",
}
for key, text in VERSIONS.items():
    prep_case("vg_version_" + key, GRAPH, extra={"v.txt": text}, env={"FAKEVG_VERSION_FILE": "v.txt"})
    prep_case("vg_version_" + key + "_lp_trim", GRAPH, lp=LAMBDA, opts=["-trim", "Y"], extra={"v.txt": text},
              env={"FAKEVG_VERSION_FILE": "v.txt"})

# what the shell makes of the path of vg: text for the two pipes of the command (the output of vg itself goes to the report)
SHELL = {
    "echo": "echo vg version v1.2.3 #",
    "two_commands": "echo to the pipe; " + FAKEVG,
    "stderr_text": "echo to the errors >&2; " + FAKEVG,
    "both_texts": "echo to the pipe; echo to the errors >&2; echo more to the pipe; " + FAKEVG,
    "exit": "exit 3; ",
    "syntax_error": "'",
    "no_newline": "printf 'no newline'; printf 'none here' >&2; " + FAKEVG,
    "crlf": "printf 'one\\r\\ntwo\\rthree\\n'; " + FAKEVG,
    "blank_lines": "printf '\\n\\n'; printf '\\n' >&2; " + FAKEVG,
    "unicode": "echo 'é中\U0001f600'; " + FAKEVG,
    "true": "true",
    "false": "false",
    "colon": ":",
    "variable": "VG=" + FAKEVG + "; $VG",
    "kill_itself": "kill -9 $$; ",
    "kill_itself_after_text": "echo before the end; kill -TERM $$; ",
    "closes_the_pipes": "exec > /dev/null 2>&1; " + FAKEVG,
}
for key, vg in SHELL.items():
    prep_case("vg_shell_" + key, GRAPH, vg=vg)
    prep_case("vg_shell_" + key + "_lp_trim", GRAPH, lp=LAMBDA, opts=["-trim", "Y"], vg=vg)


def at_exit(text):
    """a path of vg with which the shell prints a text when an autoindex command has ended (not after vg version)"""
    return "trap 'if [ -e flag ]; then %s; fi; : > flag' EXIT; %s" % (text, FAKEVG)


AT_EXIT = {
    "lines": "seq 1 30",
    "lines_stderr": "seq 1 30 >&2",
    "lines_both": "seq 1 300; seq 1000 1400 >&2",
    "many_lines": "seq 1 3000",
    "many_lines_stderr": "seq 1 3000 >&2",
    "many_lines_both": "seq 1 3000; seq 5000 9000 >&2",
    "more_than_the_pipe_holds": "seq 1 20000",
    "long_line": "head -c 30000 /dev/zero | tr \"\\\\0\" x; echo; echo end",
    "long_line_no_newline": "head -c 9000 /dev/zero | tr \"\\\\0\" y",
    "exactly_8192": "head -c 8191 /dev/zero | tr \"\\\\0\" z; echo",
    "not_utf8": "printf \"good\\\\nbad \\\\377 byte\\\\nnot seen\\\\n\"",
    "not_utf8_stderr": "echo good; printf \"bad \\\\377 byte\\\\n\" >&2",
    "not_utf8_after_many_lines": "seq 1 3000; printf \"bad \\\\377 byte\\\\n\"",
    "cut_character": "printf \"cut \\\\344\\\\270\"",
    "character_across_lines": "printf \"\\\\344\\\\n\\\\270\\\\255\\\\n\"",
    "unicode": "printf \"\\\\303\\\\251 \\\\344\\\\270\\\\255\\\\n\"; seq 1 2500 | sed \"s/$/ \\\\303\\\\251/\"",
    "nul": "printf \"a\\\\0b\\\\n\"",
    "crlf": "printf \"one\\\\r\\\\ntwo\\\\rthree\\\\n\"",
    "exit_status": "seq 1 20; exit 5",
}
for key, text in AT_EXIT.items():
    four("vg_at_exit_" + key, GRAPH, vg=at_exit(text))
    prep_case("vg_at_exit_" + key + "_more_output", GRAPH, lp=LAMBDA, vg=at_exit(text), env={"FAKEVG_AUTOINDEX_EXTRA": "300"})
prep_case("vg_at_exit_stderr_more_than_the_pipe_holds", GRAPH, vg=at_exit("echo one; seq 1 20000 >&2"), timeout=10,
          accept="python-hangs")
prep_case("vg_at_exit_very_many_lines", GRAPH, lp=LAMBDA, vg=at_exit("seq 1 120000"))

# ---- the report: Python holds its text back in two buffers, and vg writes at the end of the file in the meantime ----
CHECK = len("Checking vg binary @ " + FAKEVG + "\n") + len("Success: vg binary seems to be fine\n") + 2
B_NO = len("NO lambda phage genome provided. \nNOT able to estimate conversion rate.")
B_LP = len("Insert lambda phage genome into genome graph as segment: 5\n")


def version_text(n):
    """n bytes for vg version to print"""
    text = 'vg version v1.59.0 "Casatico"\n' + "".join("line %06d of the version text of vg\n" % i for i in range(n // 30 + 1))
    return text[:n - 1] + "\n"


FIRST = sorted(set([1000, 4095, 4096, 4097, 8191, 8192, 8193, 12287, 12288, 12289, 16383, 16384, 16385, 20480, 60000]
                   + [8192 - b + d for b in (B_NO, B_LP) for d in (-1, 0, 1, 2)] + [4096 - b + d for b in (B_NO, B_LP) for d in (0, 1)]))
for first in FIRST:
    for extra_lines in (0, 300):
        env = {"FAKEVG_VERSION_FILE": "v.txt", "FAKEVG_AUTOINDEX_EXTRA": str(extra_lines)}
        files = {"v.txt": version_text(first - CHECK)}
        name = "report_%d%s" % (first, "_more_output" if extra_lines else "")
        prep_case(name, GRAPH, extra=files, env=env)
        prep_case(name + "_lp", GRAPH, lp=LAMBDA, extra=files, env=env)
prep_case("report_8192_trim", GRAPH, opts=["-trim", "Y"], extra={"v.txt": version_text(8192 - CHECK)},
          env={"FAKEVG_VERSION_FILE": "v.txt", "FAKEVG_AUTOINDEX_EXTRA": "300"})
prep_case("report_8192_at_exit", GRAPH, lp=LAMBDA, vg=at_exit("seq 1 3000; seq 5000 9000 >&2"),
          extra={"v.txt": version_text(8192 - CHECK)}, env={"FAKEVG_VERSION_FILE": "v.txt", "FAKEVG_AUTOINDEX_EXTRA": "300"})
prep_case("report_5000_at_exit", GRAPH, vg=at_exit("seq 1 3000; seq 5000 9000 >&2"),
          extra={"v.txt": version_text(5000 - CHECK)}, env={"FAKEVG_VERSION_FILE": "v.txt", "FAKEVG_AUTOINDEX_EXTRA": "300"})
# an error after the first text: what Python holds back is written when it ends
prep_case("report_error_after_8192", MISSING, extra={"v.txt": version_text(8192 - CHECK)}, env={"FAKEVG_VERSION_FILE": "v.txt"})
prep_case("report_error_after_5000", MISSING, extra={"v.txt": version_text(5000 - CHECK)}, env={"FAKEVG_VERSION_FILE": "v.txt"})
prep_case("report_error_after_autoindex", GRAPH, gfa_name="g.gfa.gz", extra={"v.txt": version_text(5000 - CHECK)},
          env={"FAKEVG_VERSION_FILE": "v.txt", "FAKEVG_AUTOINDEX_EXTRA": "300"})
prep_case("report_error_after_autoindex_8192", GRAPH, gfa_name="g.gfa.gz", extra={"v.txt": version_text(8192 - CHECK)},
          env={"FAKEVG_VERSION_FILE": "v.txt", "FAKEVG_AUTOINDEX_EXTRA": "300"})

# ---- the report with buffers of more than 8192 bytes: 128 KiB at least from Python 3.14 on, and the block size of the
# file system (524288 on BeeGFS). A text of exactly the size of the buffer is where Python 3.13 changed. ----
LONG_VG = FAKEVG + " " * 75000  # the first text can be longer than what the pipe of vg version holds


def first_text(first, vg=FAKEVG):
    """the text for vg version to print with which the first text of the report has `first` bytes"""
    check = len("Checking vg binary @ " + vg + "\n") + len("Success: vg binary seems to be fine\n") + 2
    return version_text(first - check)


for first in (131071, 131072, 131073, 131072 - B_NO, 131072 - B_LP, 140000):
    files = {"v.txt": first_text(first, LONG_VG)}
    env = {"FAKEVG_VERSION_FILE": "v.txt", "FAKEVG_AUTOINDEX_EXTRA": "300"}
    prep_case("report_%d" % first, GRAPH, vg=LONG_VG, extra=files, env=env)
    prep_case("report_%d_lp" % first, GRAPH, lp=LAMBDA, vg=LONG_VG, extra=files, env=env)


def at_exit_once(text):
    """as at_exit, but only when the first autoindex command has ended: what vg writes in the second one stays in sight"""
    return "trap 'if [ -e flag ] && [ ! -e flag2 ]; then %s; : > flag2; fi; : > flag' EXIT; %s" % (text, FAKEVG)


def long_line(n):
    """shell commands that print "short" and a line of n bytes (with its line end)"""
    return "echo short; head -c %d /dev/zero | tr \"\\\\0\" x; echo" % (n - 1)


LINE_ENV = {"FAKEVG_VERSION_FILE": "v.txt", "FAKEVG_AUTOINDEX_EXTRA": "300"}
for size in (131072, 524288):
    for lp, b in ((None, B_NO), (LAMBDA, B_LP)):
        held = 1000 + b + len("short\n")  # what Python holds back when the long line comes
        for n in (size - held - 1, size - held, size - held + 1, size - len("short\n"), size - 1, size, size + 1, 2 * size):
            name = "report_line_%d_%s" % (size, ("minus_%d" % (size - n)) if n < size else ("plus_%d" % (n - size)) if n > size else "exactly")
            prep_case(name + ("_lp" if lp else ""), GRAPH, lp=lp, vg=at_exit_once(long_line(n)), extra={"v.txt": first_text(1000)},
                      env=LINE_ENV)
    # the long line as the first thing that is written after vg, and after every command of vg
    alone = "head -c %d /dev/zero | tr \"\\\\0\" x; echo"
    for n in (size - 1071 - 1, size - 1071, size - 1071 + 1, size - 1, size, size + 1):
        prep_case("report_line_%d_alone_%d" % (size, n), GRAPH, vg=at_exit_once(alone % (n - 1)), extra={"v.txt": first_text(1000)},
                  env=LINE_ENV)
    prep_case("report_line_%d_twice" % size, GRAPH, vg=at_exit(long_line(size)), extra={"v.txt": first_text(1000)}, env=LINE_ENV)
    # the first text is in the buffer of the file when the line comes
    for n in (size - 20000 - b - 1 for b in (B_NO,)):
        for d in (0, 1, 2):
            prep_case("report_20000_line_%d_%d" % (size, n + d), GRAPH, vg=at_exit_once(alone % (n + d - 1)),
                      extra={"v.txt": first_text(20000)}, env=LINE_ENV)
# many lines that fill the buffers several times, after a first text that is in the buffer
prep_case("report_60000_very_many_lines", GRAPH, vg=at_exit("seq 1 150000"), extra={"v.txt": first_text(60000)},
          env={"FAKEVG_VERSION_FILE": "v.txt", "FAKEVG_AUTOINDEX_EXTRA": "300"})
# lines that fill the buffer of the file once, a little before the end of what Python writes: where exactly the buffer is
# handed on decides where vg writes next
for size, last in ((131072, 24184), (524288, 89720)):
    for more in (0, 500, 1000):
        prep_case("report_lines_fill_%d_%d" % (size, last + more), GRAPH, vg=at_exit_once("seq 1 %d" % (last + more)),
                  extra={"v.txt": first_text(1000)}, env=LINE_ENV)
        prep_case("report_lines_fill_%d_%d_lp" % (size, last + more), GRAPH, lp=LAMBDA, vg=at_exit_once("seq 1 %d" % (last + more)),
                  extra={"v.txt": first_text(1000)}, env=LINE_ENV)

# ---- the table of the CpGs: the positions on the reference ----
# A segment of the reference has a tag "SN:Z:GRCh38.<chromosome>"; its position is kept only when the line has more than
# two tags, and it is the number of an "SO:i:" tag.
OLD_TABLE = {"out/p.cpg.tsv": "old table\n" * 400}


def cpg_case(name, body, lp=None, **kw):
    prep_case("cpg_" + name, HEAD + body, lp=lp, **kw)


TWO = ["SN:Z:GRCh38.chr1", "SO:i:100"]
TAGS = {
    "three": hg("chr1", 100),
    "two": TWO,
    "one": ["SN:Z:GRCh38.chr1"],
    "none": [],
    "three_no_so": ["SN:Z:GRCh38.chr1", "SR:i:0", "LN:i:5"],
    "three_no_sn": ["SO:i:100", "SR:i:0", "LN:i:5"],
    "three_other_sn": ["SN:Z:CHM13.chr1", "SO:i:100", "SR:i:0"],
    "three_others": ["XX:i:1", "SR:i:0", "LN:i:5"],
    "four": ["LN:i:5"] + hg("chr1", 100),
    "six": ["LN:i:5", "XX:Z:a b"] + hg("chr1", 100) + ["YY:f:0.5"],
    "order": ["SR:i:0", "SO:i:100", "SN:Z:GRCh38.chr1"],
    "so_twice": ["SN:Z:GRCh38.chr1", "SO:i:100", "SO:i:200"],
    "so_twice_bad_first": ["SN:Z:GRCh38.chr1", "SO:i:x", "SO:i:200"],
    "so_twice_bad_last": ["SN:Z:GRCh38.chr1", "SO:i:100", "SO:i:x"],
    "sn_twice": ["SN:Z:GRCh38.chr1", "SN:Z:GRCh38.chr7", "SO:i:100"],
    "sn_then_other_sn": ["SN:Z:GRCh38.chr1", "SN:Z:CHM13.chr7", "SO:i:100"],
    "sn_other_then_sn": ["SN:Z:CHM13.chr7", "SN:Z:GRCh38.chr1", "SO:i:100"],
    "sn_empty": ["SN:Z:GRCh38.", "SO:i:100", "SR:i:0"],
    "sn_no_dot": ["SN:Z:GRCh38", "SO:i:100", "SR:i:0"],
    "sn_lower": ["SN:Z:grch38.chr1", "SO:i:100", "SR:i:0"],
    "sn_blank_before": [" SN:Z:GRCh38.chr1", "SO:i:100", "SR:i:0"],
    "sn_odd_chrom": ["SN:Z:GRCh38.chr1 x:(y)#é中", "SO:i:100", "SR:i:0"],
    "sn_chrom_with_dots": ["SN:Z:GRCh38.GRCh38.chr1.2", "SO:i:100", "SR:i:0"],
    "sn_long_chrom": ["SN:Z:GRCh38." + "c" * 9000, "SO:i:100", "SR:i:0"],
    "sn_inside_other_tag": ["XX:Z:SN:Z:GRCh38.chr1", "SO:i:100", "SR:i:0"],
    "sn_last_with_blank": ["SO:i:100", "SR:i:0", "SN:Z:GRCh38.chr1 "],
    "so_lower": ["SN:Z:GRCh38.chr1", "so:i:100", "SR:i:0"],
    "so_other_type": ["SN:Z:GRCh38.chr1", "SO:Z:100", "SR:i:0"],
    "so_inside_other_tag": ["SN:Z:GRCh38.chr1", "XX:Z:SO:i:100", "SR:i:0"],
    "so_blank_before": ["SN:Z:GRCh38.chr1", " SO:i:100", "SR:i:0"],
    "empty_tags_first": ["", "", "SN:Z:GRCh38.chr1"],
    "empty_tag_between": ["SN:Z:GRCh38.chr1", "", "SO:i:100"],
    "empty_tags_last": TWO + ["", ""],
    "blank_tag_last": TWO + [" "],
    "blank_tag_between": ["SN:Z:GRCh38.chr1", " ", "SO:i:100"],
}
# segment 7 has a CpG of its own (the table has a line before anything goes wrong); segment 1 is the one with the tags
for key, tags in TAGS.items():
    for seq, what in (("ACGTC", ""), ("ATTAC", "_edge_only"), ("ATTAA", "_no_cpg")):
        body = (S(7, "CCGGA") + S(1, seq, *tags) + S(2, "GCGA", *hg("chr1", 105)) + S(3, "GGCG")
                + L(7, "+", 1, "+") + L(1, "+", 2, "+") + L(1, "+", 3, "+") + W(">7>1>2"))
        cpg_case("tags_%s%s" % (key, what), body, extra=OLD_TABLE if key in ("two", "so_twice_bad_first", "three_no_so") else None)
cpg_case("tags_two_lp", S(7, "CCGGA") + S(1, "ACGTC", *TWO) + S(2, "GCGA", *hg("chr1", 105)) + L(1, "+", 2, "+"), lp=LAMBDA)
cpg_case("tags_two_trim", S(7, "CCGGA") + S(1, "ACGTC", *TWO) + S(2, "GCGA", *hg("chr1", 105)) + L(1, "+", 2, "+"), opts=["-trim", "Y"])
cpg_case("tags_crlf", (S(7, "CCGGA") + S(1, "ACGTC", *hg("chr1", 100)) + S(2, "GCGA", *TWO) + L(1, "+", 2, "+")).replace("\n", "\r\n"))
cpg_case("tags_cr_before_the_third", S(1, "ACGTC", *hg("chr1", 100)).replace("\tSR", "\rSR") + S(2, "GCGA") + L(1, "+", 2, "+"))

# the number of the SO:i: tag is read with int()
SO_FORMS = ["0", "+5", "-3", "-200", "1_0", " 7 ", "0007", "-0", "9" * 18, "-" + "9" * 18, "9" * 19, "1" + "0" * 30, "1__0", "_1",
            "1_", "5.0", "0x10", "1e3", "", " ", "+", "-", "１２", "٣", "5\x0c", "\x1c7\x1f", "12abc", "abc", "0b1",
            "0o7", "00", "+-1", "1 2", "+ 1", " 5", "5　", "1_000_000", "٣٤"]
for n, form in enumerate(SO_FORMS):
    body = (S(7, "CCGGA") + S(1, "ACGTCG", "SN:Z:GRCh38.chr1", "SO:i:" + form, "SR:i:0") + S(2, "GCGA", *hg("chr1", 105))
            + L(7, "+", 1, "+") + L(1, "+", 2, "+") + L(1, "-", 2, "-"))
    cpg_case("so_%d" % n, body, extra=OLD_TABLE if n % 3 == 0 else None)
    # in a segment that is not of the reference the number is read all the same
    cpg_case("so_%d_other_segment" % n, S(7, "CCGGA") + S(1, "ACGTCG", "SO:i:" + form) + S(2, "GCGA") + L(1, "+", 2, "+"))
cpg_case("so_last_tag_with_blank", S(1, "ACGTCG", "SN:Z:GRCh38.chr1", "SR:i:0", "SO:i:12 ") + S(2, "GCGA") + L(1, "+", 2, "+"))
cpg_case("so_bad_in_the_last_segment", "".join(S(i, "ACGTCG", *hg("chr1", 10 * i)) for i in range(1, 40)) + S(40, "CG", "SO:i:1.5"),
         extra=OLD_TABLE)
cpg_case("so_bad_lp", S(1, "ACGTCG", "SO:i:x") + S(2, "GCGA") + L(1, "+", 2, "+"), lp=LAMBDA, extra=OLD_TABLE)

# a segment that is defined again: the sequence is the last one, the place in the table the first one; it stays a segment
# of the reference, and its position is replaced only by a line with more than two tags
REF = S(1, "ACGTC", *hg("chr1", 100))
AGAIN = {
    "plain_after_ref": REF + S(1, "TTCGCGC"),
    "ref_after_plain": S(1, "TTCGCGC") + REF,
    "others_with_so_after_ref": REF + S(1, "TTCGCGC", "SO:i:7", "SR:i:1", "LN:i:7"),
    "others_without_so_after_ref": REF + S(1, "TTCGCGC", "XX:i:7", "SR:i:1", "LN:i:7"),
    "others_without_so_after_ref_no_cpg": REF + S(1, "TTAAC", "XX:i:7", "SR:i:1", "LN:i:7"),
    "two_tags_after_ref": REF + S(1, "TTCGCGC", "SN:Z:GRCh38.chr9", "SO:i:7"),
    "other_chrom_after_ref": REF + S(1, "TTCGCGC", *hg("chr9", 7)),
    "three_others_after_two_tags": S(1, "ACGTC", *TWO) + S(1, "TTCGCGC", "SO:i:7", "SR:i:1", "LN:i:7"),
    "ref_after_two_tags": S(1, "ACGTC", *TWO) + REF,
    "two_tags_after_two_tags": S(1, "ACGTC", *TWO) + S(1, "TTCGCGC", *TWO),
    "other_sn_after_ref": REF + S(1, "TTCGCGC", "SN:Z:CHM13.chr1", "SO:i:7", "SR:i:1"),
    "ref_three_times": REF + S(1, "TTCGCGC", *hg("chr2", 7)) + S(1, "CGC", *hg("chr3", 50)),
    "bad_so_after_ref": REF + S(1, "TTCGCGC", "SO:i:x"),
    "no_cpg_after_ref": REF + S(1, "TTAAC"),
}
for key, lines in AGAIN.items():
    body = S(7, "CCGGA") + lines + S(2, "GCGA", *hg("chr1", 105)) + L(7, "+", 1, "+") + L(1, "+", 2, "+")
    cpg_case("again_" + key, body)
    # the segment is defined again after the others and after its links
    first, rest = lines.split("\n", 1)
    cpg_case("again_" + key + "_later", S(7, "CCGGA") + first + "\n" + S(2, "GCGA", *hg("chr1", 105)) + L(7, "+", 1, "+")
             + L(1, "+", 2, "+") + rest + S(3, "CG"))

# a CpG that a link puts together: both segments of the reference, one of them, or none
ENDS_CG = [("+", "+"), ("-", "+"), ("+", "-"), ("-", "-")]  # with "GAAC" and "GTTC" every one of them gives CG
EDGE_TAGS = {
    "ref_ref": (hg("chr1", 100), hg("chr1", 104)),
    "ref_ref_far": (hg("chr1", 100), hg("chr1", 5000)),
    "ref_ref_before": (hg("chr1", 104), hg("chr1", 100)),
    "ref_ref_same_offset": (hg("chr1", 100), hg("chr1", 100)),
    "ref_ref_negative": (hg("chr1", -2), hg("chr1", -50)),
    "ref_ref_other_chrom": (hg("chr1", 100), hg("chr2", 104)),
    "ref_ref_chrom_case": (hg("chr1", 100), hg("Chr1", 104)),
    "ref_ref_empty_chroms": (hg("", 100), hg("", 104)),
    "ref_other": (hg("chr1", 100), []),
    "other_ref": (["SN:Z:CHM13.chr1", "SO:i:5", "SR:i:0"], hg("chr1", 104)),
    "other_other": ([], ["SO:i:5"]),
    "ref_two_tags": (hg("chr1", 100), TWO),
    "two_tags_ref": (TWO, hg("chr1", 104)),
    "two_tags_both": (TWO, TWO),
    "two_tags_other": (TWO, []),
    "ref_no_so": (hg("chr1", 100), ["SN:Z:GRCh38.chr1", "SR:i:0", "LN:i:4"]),
    "no_so_ref": (["SN:Z:GRCh38.chr1", "SR:i:0", "LN:i:4"], hg("chr1", 104)),
    "no_so_other_chrom": (["SN:Z:GRCh38.chr1", "SR:i:0", "LN:i:4"], ["SN:Z:GRCh38.chr2", "SR:i:0", "LN:i:4"]),
    "no_so_two_tags": (["SN:Z:GRCh38.chr1", "SR:i:0", "LN:i:4"], TWO),
}
for key, (tags1, tags2) in EDGE_TAGS.items():
    for d1, d2 in ENDS_CG:
        strands = {"+": "p", "-": "m"}[d1] + {"+": "p", "-": "m"}[d2]
        cpg_case("edge_%s_%s" % (key, strands), S(7, "CCGGA") + S(1, "GAAC", *tags1) + S(2, "GTTC", *tags2) + L(7, "+", 1, "+")
                 + L(1, d1, 2, d2) + W(">7>1>2"))
    # the ends do not make a CpG: nothing is looked up
    cpg_case("edge_%s_not_cg" % key, S(7, "CCGGA") + S(1, "GAAT", *tags1) + S(2, "GTTC", *tags2) + L(7, "+", 1, "+") + L(1, "+", 2, "+"))
    # all four links and the links back
    cpg_case("edge_%s_all" % key, S(7, "CCGGA") + S(1, "GAAC", *tags1) + S(2, "GTTC", *tags2) + S(3, "GAAC") + L(7, "+", 1, "+")
             + L(3, "+", 2, "+") + "".join(L(2, d1, 1, d2) for d1, d2 in ENDS_CG[:1]) + L(1, "-", 2, "-") + L(2, "-", 3, "-")
             + L(1, "+", 1, "+") + L(2, "+", 2, "+"))

# a chromosome that is None: a segment of the reference that is defined again with three other tags
NONE1 = S(1, "GAAC", *hg("chr1", 100)) + S(1, "GAAC", "SO:i:7", "A:i:1", "B:i:2")
NONE2 = S(2, "GTTC", *hg("chr1", 104)) + S(2, "GTTC", "SO:i:9", "A:i:1", "B:i:2")
cpg_case("edge_none_chrom_first", NONE1 + S(2, "GTTC", *hg("chr1", 104)) + L(1, "+", 2, "+"))
cpg_case("edge_none_chrom_second", S(1, "GAAC", *hg("chr1", 100)) + NONE2 + L(1, "+", 2, "+"))
cpg_case("edge_none_chrom_both", NONE1 + NONE2 + L(1, "+", 2, "+") + L(1, "-", 2, "-") + L(2, "+", 1, "+"))
cpg_case("edge_none_chrom_named_none", NONE1 + S(2, "GTTC", *hg("None", 104)) + L(1, "+", 2, "+"))
cpg_case("edge_none_offset_both", S(1, "GAAC", *hg("chr1", 100)) + S(1, "GAAC", "C:i:7", "A:i:1", "B:i:2")
         + S(2, "GTTC", *hg("chr1", 104)) + S(2, "GTTC", "C:i:7", "A:i:1", "B:i:2") + L(1, "+", 2, "+"))

# links of a segment with itself, and the same link several times (the last strands count, the first place)
SELF = S(7, "CCGGA") + S(1, "GAAC", *hg("chr1", 100)) + S(2, "GTTC", *hg("chr1", 104)) + S(3, "GC")
cpg_case("edge_self", SELF + L(1, "+", 1, "+") + L(2, "-", 2, "-") + L(3, "+", 3, "-"))
cpg_case("edge_self_strands", SELF + L(1, "+", 1, "-") + L(2, "-", 2, "+") + L(3, "-", 3, "+"))
cpg_case("edge_twice", SELF + L(1, "+", 2, "+") + L(1, "+", 3, "+") + L(1, "-", 2, "+") + L(7, "+", 1, "+") + L(1, "+", 2, "-"))
cpg_case("edge_twice_last_not_cg", SELF + L(3, "-", 1, "+") + L(1, "+", 2, "+") + L(3, "+", 1, "+") + L(3, "-", 1, "+")
         + L(1, "x", 2, "y", "*"))
cpg_case("edge_order", SELF + L(3, "-", 2, "+") + L(1, "+", 2, "+") + L(3, "-", 1, "+") + L(2, "-", 3, "-") + L(1, "-", 3, "-")
         + L(2, "+", 1, "+") + L(1, "+", 1, "+"))
# the error comes after the lines of the links before it
cpg_case("edge_error_after_lines", SELF + S(4, "GTTC", *hg("chr2", 7)) + L(1, "+", 2, "+") + L(3, "-", 1, "+") + L(1, "+", 4, "+")
         + L(2, "-", 1, "-"), extra=OLD_TABLE)
cpg_case("edge_empty_sequence_after_lines", SELF + S(4, "", "LN:i:0") + L(1, "+", 2, "+") + L(3, "-", 1, "+") + L(1, "+", 4, "+")
         + L(2, "-", 1, "-"), extra=OLD_TABLE)

# the CpGs inside the segments
INSIDE = ["CG", "C", "G", "GC", "CGCG", "CGCGCG", "CCGG", "cg", "cG", "Cg", "acgtnNCG", "CGN", "NCG", "CNG", "C*G", "TCGA" * 50,
          "CG" * 3000, "C" * 500 + "G" * 500, "*", "CGcgCGcg", "GCGCGC", "ACGT" * 2500 + "C"]
for n, seq in enumerate(INSIDE):
    cpg_case("inside_%d" % n, S(1, seq, *hg("chr1", 1000)) + S(2, seq) + S(3, seq, *hg("chrX", -5)) + S(4, "GCGA", *hg("chr1", 2000))
             + L(1, "+", 2, "+") + L(2, "+", 3, "-") + L(3, "+", 4, "+") + L(1, "-", 4, "-"))
cpg_case("inside_many_segments", "".join(S(i, "ACGTTGCACG"[i % 7:] + "CG" * (i % 3), *(hg("chr%d" % (i % 4), i * 10) if i % 5 else []))
                                         for i in range(1, 3001))
         + "".join(L(i, "+-"[i % 2], i + 1, "+-"[i % 3 % 2]) for i in range(1, 3000)))

# ---- graphs made at random (always the same ones): a line of segments of the reference with sites between them ----
PAIRS = [("C", "T"), ("T", "C"), ("G", "A"), ("A", "G"), ("C", "T"), ("G", "A"), ("C", "A"), ("C", "G"), ("T", "A"), ("T", "G"),
         ("A", "C"), ("G", "C"), ("C", "C"), ("T", "T"), ("G", "G"), ("A", "T")]


def random_graph(seed, sites, names="numbers", order="grouped", chroms=1, cross_links=False):
    rng = random.Random(seed)
    used = set()
    count = [0]

    def new_name():
        count[0] += 1
        if names == "numbers":
            return str(count[0])
        if names == "scattered":
            while True:
                n = rng.randrange(1, 40 * sites + 100)
                if n not in used:
                    used.add(n)
                    return str(n)
        return "s%d" % count[0]

    def sequence(n):
        s = []
        while len(s) < n:
            if rng.random() < 0.3:
                s += ["C", "G"]
            else:
                s.append(rng.choice("ACGT"))
        s = "".join(s[:n])
        r = rng.random()
        if r < 0.05:
            return s.lower()
        if r < 0.1:
            k = rng.randrange(n)
            return s[:k] + "N" + s[k + 1:]
        return s

    state = {"chrom": "chr1", "offset": rng.randrange(100000)}
    lines = []    # in the order in which the parts are made
    segments, links, walks = [], [], []

    def segment(seq, tags):
        name = new_name()
        text = S(name, seq, *tags)
        segments.append(text)
        lines.append(text)
        return name

    def reference(seq):
        tags = hg(state["chrom"], state["offset"], "SR:i:0")
        state["offset"] += len(seq)
        return segment(seq, tags)

    def other(seq):
        r = rng.random()
        if r < 0.5:
            tags = []
        elif r < 0.8:
            tags = ["SN:Z:HG002#1#chr1", "SO:i:%d" % rng.randrange(10 ** 6), "SR:i:%d" % rng.randrange(1, 9)]
        elif r < 0.9:
            tags = ["LN:i:%d" % len(seq)]
        else:
            tags = ["SN:Z:CHM13.chr1", "SO:i:%d" % rng.randrange(10 ** 6)]
        return segment(seq, tags)

    def link(a, b, plain=0.93):
        s1, s2 = ("+", "+") if rng.random() < plain else rng.choice([("+", "-"), ("-", "+"), ("-", "-")])
        text = L(a, s1, b, s2, "0M" if rng.random() < 0.9 else "*")
        links.append(text)
        lines.append(text)

    per_chrom = max(sites // chroms, 1)
    backbone = [reference(sequence(rng.randrange(1, 40)))]
    routes = [[[backbone[0]]]]  # for every part of the line the ways through it
    starts = [0]                # the parts with which a chromosome starts
    for site in range(sites):
        if site and site % per_chrom == 0 and len(starts) < chroms:  # a new chromosome: no link to the one before
            state["chrom"] = "chr%d" % (len(starts) + 1)
            state["offset"] = rng.randrange(100000)
            backbone.append(reference(sequence(rng.randrange(1, 40))))
            starts.append(len(routes))
            routes.append([[backbone[-1]]])
        p = backbone[-1]
        kind = rng.random()
        ways = []
        if kind < 0.55:      # two alleles of one base
            a, b = rng.choice(PAIRS)
            if rng.random() < 0.5:
                first, second = reference(a), other(b)
            else:
                first, second = other(b), reference(a)
            ways = [[first], [second]]
        elif kind < 0.65:    # three or four alleles
            alleles = [rng.choice(["C", "T", "G", "A", "C", "T", "CT", "TC", "GA"]) for _ in range(rng.randrange(3, 5))]
            ways = [[reference(alleles[0])]] + [[other(x)] for x in alleles[1:]]
            rng.shuffle(ways)
        elif kind < 0.8:     # an allele and a longer one, or none at all
            short = rng.choice(["C", "T", "G", "A"])
            ways = [[reference(short)], [other(sequence(rng.randrange(2, 12)))]] if rng.random() < 0.6 else [[reference(short)], []]
        elif kind < 0.9:     # two segments after each other on one side
            x, y = other(rng.choice("CTGA")), other(sequence(rng.randrange(1, 6)))
            link(x, y)
            ways = [[reference(rng.choice("CTGA"))], [x, y]]
        else:                # no site, only the next segment
            ways = [[]]
        q = reference(sequence(rng.randrange(1, 40)))
        for way in ways:
            if way:
                link(p, way[0])
                link(way[-1], q)
            else:
                link(p, q)
        backbone.append(q)
        routes.append(ways)
        routes.append([[q]])
    # some more links, between segments of the same chromosome
    names_by_chrom = {}
    for text in segments:
        fields = text.rstrip("\n").split("\t")
        chrom = next((t for t in fields[3:] if t.startswith("SN:Z:GRCh38.")), None)
        names_by_chrom.setdefault(chrom, []).append(fields[1])
    all_names = [text.split("\t")[1] for text in segments]
    for _ in range(sites // 8):
        if cross_links:
            a, b = rng.choice(all_names), rng.choice(all_names)
        else:
            group = names_by_chrom[rng.choice([c for c in names_by_chrom if c])]
            a, b = rng.choice(group), rng.choice(group + names_by_chrom.get(None, []))
        link(a, b, plain=0.5)
    # walks: one way through every site, forwards or backwards
    bounds = starts + [len(routes)]
    for w in range(6):
        for c in range(len(starts)):
            way = [name for part in routes[bounds[c]:bounds[c + 1]] for name in rng.choice(part)]
            if w % 3 == 2:
                text = "".join("<" + name for name in reversed(way))
            else:
                text = "".join(">" + name for name in way)
            walk = W(text, sample="sample%d" % (w // 2), hap=str(w % 2), seq="chr%d" % (c + 1), end=str(len(way)))
            walks.append(walk)
            lines.insert(rng.randrange(len(lines) + 1), walk) if order == "mixed" else lines.append(walk)
    if order == "grouped":
        return HEAD + "".join(segments) + "".join(links) + "".join(walks)
    if order == "shuffled":
        rng.shuffle(segments)
        rng.shuffle(links)
        return HEAD + "".join(segments) + "".join(walks) + "".join(links)
    return HEAD + "".join(lines)   # "made", "mixed": every link after its segments


RANDOM = [(1, 150, "numbers", "grouped", 1), (2, 150, "numbers", "made", 1), (3, 150, "scattered", "shuffled", 1),
          (4, 150, "scattered", "mixed", 2), (5, 150, "words", "grouped", 3), (6, 300, "numbers", "shuffled", 2),
          (7, 300, "scattered", "made", 1), (8, 40, "numbers", "mixed", 1), (9, 40, "scattered", "grouped", 4),
          (10, 600, "numbers", "grouped", 1), (11, 600, "scattered", "shuffled", 3), (12, 80, "words", "mixed", 2)]
for seed, sites, names, order, chroms in RANDOM:
    graph = random_graph(seed, sites, names, order, chroms)
    if names == "words":  # not with the lambda genome: the names are not numbers
        prep_case("random_%d_%s_%s" % (seed, names, order), graph)
        prep_case("random_%d_%s_%s_trim" % (seed, names, order), graph, opts=["-trim", "Y"])
    else:
        four("random_%d_%s_%s" % (seed, names, order), graph)
for seed in (21, 22, 23, 24):
    four("random_%d_cross_links" % seed, random_graph(seed, 200, "numbers", "grouped", 3, cross_links=True))
four("random_large", random_graph(31, 9000, "numbers", "grouped", 5), timeout=300)
four("random_large_scattered", random_graph(32, 6000, "scattered", "shuffled", 2), timeout=300)


# ---- names that are not UTF-8 text: they work as file names; only the path of vg has to be written as text (into the report) ----
four("bytes_gfa_name", RICH, gfa_name=b"g\xff.gfa")
four("bytes_prefix", RICH, prefix=b"out/p\xff")
four("bytes_lambda_name", RICH, lp_name=b"lambda\xe9.fa")
four("bytes_directories", RICH, prefix=b"o\xfft/p\xc3", gfa_name=b"gr\xff/g.gfa", lp_name=b"\xa0/l.fa", extra={b"o\xfft/": None})
prep_case("bytes_gfa_missing", MISSING, gfa_name=b"g\xff.gfa")
prep_case("bytes_prefix_no_directory", RICH, prefix=b"nowhere\xff/p")
prep_case("bytes_lambda_missing", RICH, lp=MISSING, lp_name=b"lambda\xe9.fa")
prep_case("bytes_vg_path", RICH, lp=LAMBDA, vg=b"touch ran\xff; " + FAKEVG.encode())
prep_case("bytes_vg_path_trim", RICH, opts=["-trim", "Y"], vg=b"touch ran\xff; " + FAKEVG.encode())
prep_case("bytes_vg_path_not_there", RICH, vg=b"./vg\xff")
prep_case("bytes_vg_path_link", RICH, vg=b"./vg\xff", extra={b"vg\xff": Link(FAKEVG)})
prep_case("bytes_vg_path_gfa_missing", MISSING, vg=b"./vg\xff")
prep_case("bytes_vg_path_old_report", RICH, vg=b"./vg\xff", extra={REPORT: "old report\n" * 2000})
prep_case("bytes_vg_path_bad_output", RICH, vg=b"echo \xff vg version v1.2.3 #")
