"""mergegaf: the temporary files alignment.<i>.gaf put together into alignment.gaf (tmp_gaf_processing)."""
import random

from cases_lib import b, case

HANG = 20  # seconds given to a run in which the Python program is expected not to end


def gaf_case(name, by_index, args=None, extra=None, missing=(), **kw):
    files = {"wd/alignment.%d.gaf" % i: "" for i in range(1000) if i not in missing}
    for i, content in by_index.items():
        files["wd/alignment.%d.gaf" % i] = content
    if extra:
        files.update(extra)
    case("merge_" + name, args or ["mergegaf", "-work_dir", "wd", "-t", "1"], files=files, **kw)


def aln(name="rA", conv="C2T", idx=5, seq="ACGT", end=1, mapq=60, AS=100, path=">1>2", extra=(), fields=None, mate="mate"):
    """One line of a temporary file. end: 1 (fn tag), 2 (fp tag), 0 (no tag)."""
    f = ["%s_%s_%s_%s" % (name, conv, idx, seq), "100", "0", "100", "+", path, "500", "10", "110", "100", "100", str(mapq)]
    if fields is not None:
        f = f[:fields]
    if AS is not None:
        f.append("AS:i:%s" % AS)
    if end == 1:
        f.append("fn:Z:" + mate)
    elif end == 2:
        f.append("fp:Z:" + mate)
    f.extend(extra)
    return "\t".join(f) + "\n"


def one(name, text, **kw):
    gaf_case(name, {5: text}, **kw)


def hang(name, text, **kw):
    gaf_case(name, {5: text}, timeout=HANG, **kw)


# ---- which alignment of a read end is kept ----
one("single_r1", aln(end=1))
one("single_r2", aln(end=2))
one("single_se", aln(end=0))
one("pair", aln(end=1) + aln(end=2, path="<7"))
one("pair_r2_first", aln(end=2, path="<7") + aln(end=1))
one("reads_in_order", aln(name="b") + aln(name="a") + aln(name="b", end=2) + aln(name="c", end=0) + aln(name="a", end=2))
one("mapq_best", aln(mapq=10) + aln(mapq=60, path=">9") + aln(mapq=30, path=">8"))
one("mapq_best_first", aln(mapq=60, path=">9") + aln(mapq=10) + aln(mapq=59, path=">8"))
one("tie_identical", aln() + aln())
one("tie_identical_three", aln() + aln() + aln())
one("tie_identical_but_mate", aln(mate="x") + aln(mate="y"))
one("tie_identical_two_of_three", aln() + aln() + aln(path=">5"))
one("tie_as_best", aln(AS=90) + aln(AS=95, path=">7") + aln(AS=80, path=">8"))
one("tie_as_best_first", aln(AS=95, path=">7") + aln(AS=90) + aln(AS=95, mapq=30, path=">8"))
one("tie_as_tie_shared", aln(path=">1>2") + aln(path=">2<3"))
one("tie_as_tie_disjoint", aln(path=">1>2") + aln(path=">3>4"))
one("tie_three_pairwise_only", aln(path=">1>2") + aln(path=">2>3") + aln(path=">3>1"))
one("tie_three_common", aln(path=">1>2") + aln(path=">2>3") + aln(path="<2"))
one("tie_orientation_only", aln(path=">1") + aln(path="<1"))
one("tie_same_path_other_fields", aln(extra=["cs:Z::100"]) + aln(extra=["cs:Z::99"]))
one("tie_lower_as_ignored_in_paths", aln(path=">1", AS=100) + aln(path=">2", AS=100) + aln(path=">1>2", AS=99))
one("tie_lower_mapq_ignored_in_as", aln(path=">1", AS=90) + aln(path=">2", AS=95, mapq=30) + aln(path=">3", AS=92))
one("both_ends_several", aln(end=1, path=">1") + aln(end=2, path=">2") + aln(end=1, path=">3") + aln(end=2, path=">2", mapq=30))
one("same_read_two_conversions", aln(conv="C2T") + aln(conv="G2A"))
one("same_read_two_sequences", aln(seq="ACGT") + aln(seq="ACGA"))
one("segment_names_are_text", aln(path=">01") + aln(path=">1"))
one("segment_names_with_blank", aln(path="> 1") + aln(path=">1"))
one("segment_names_unicode", aln(path=">\u00e9>\u00fc") + aln(path="<\u00fc>e"))
one("path_repeats", aln(path=">1<1>1") + aln(path=">2>2"))

# ---- AS:i: ----
one("as_twice_same_alignment", aln(extra=["AS:i:100"]) + aln(AS=90, path=">9"))
one("as_twice_one_lower", aln(extra=["AS:i:50"]) + aln(path=">9"))
one("as_twice_disjoint", aln(extra=["AS:i:100"], path=">1") + aln(path=">9", AS=3))
one("as_last_colon", aln(AS="1:200") + aln(AS=150, path=">9"))
one("as_missing_in_one", aln(AS=None) + aln(AS=5, path=">9"))
hang("as_missing_in_all", aln(AS=None) + aln(AS=None, path=">9"))
hang("as_below_minus_one", aln(AS=-5) + aln(AS=-7, path=">9"))
one("as_minus_one", aln(AS=-1) + aln(AS=-1, path=">9"))
one("as_minus_one_and_lower", aln(AS=-1) + aln(AS=-2, path=">9"))
hang("as_not_a_number", aln(AS="x") + aln(path=">9"))
hang("as_empty", aln(AS="") + aln(path=">9"))
hang("as_float", aln(AS="7.0") + aln(path=">9"))
one("as_blanks", aln(AS=" 7 ") + aln(AS="7", path=">9"))
one("as_plus", aln(AS="+7") + aln(AS="6", path=">9"))
one("as_underscore", aln(AS="1_0") + aln(AS="9", path=">9"))
one("as_zeros", aln(AS="007") + aln(AS="6", path=">9"))
one("as_in_name", aln(name="AS:i:500", AS=3) + aln(name="AS:i:500", AS=4, path=">9"))
one("as_in_name_higher_tag", aln(name="AS:i:5", AS=30) + aln(name="AS:i:5", AS=40, path=">9"))
one("as_bad_not_looked_at", aln(AS="x", mapq=10) + aln(mapq=60, path=">9"))
one("as_bad_single", aln(AS="x"))
one("as_lower_case", aln(AS=None, extra=["as:i:5"]) + aln(AS=4, path=">9"))
one("as_wide", aln(AS="999999999999999999") + aln(AS="999999999999999998", path=">9"))
gaf_case("as_too_wide", {5: aln(AS="9" * 25) + aln(path=">9")})
gaf_case("as_other_digits", {5: aln(AS="\uff17") + aln(path=">9")})

# ---- the mapping quality ----
hang("mapq_below_minus_one", aln(mapq=-5) + aln(mapq=-7, path=">9"))
one("mapq_minus_one", aln(mapq=-1) + aln(mapq=-1, path=">9"))
one("mapq_minus_one_and_lower", aln(mapq=-1) + aln(mapq=-3, path=">9"))
hang("mapq_not_a_number", aln(mapq="x") + aln(path=">9"))
hang("mapq_not_a_number_second", aln() + aln(mapq="x", path=">9"))
one("mapq_not_a_number_single", aln(mapq="x"))
one("mapq_not_a_number_other_end", aln(mapq="x") + aln(end=2) + aln(end=2, path=">9", mapq=3))
hang("mapq_float", aln(mapq="60.0") + aln(path=">9"))
hang("mapq_empty", aln(mapq="") + aln(path=">9") + aln(path=">8"))
hang("mapq_hex", aln(mapq="0x3c") + aln(path=">9"))
hang("mapq_double_underscore", aln(mapq="6__0") + aln(path=">9"))
hang("mapq_underscore_first", aln(mapq="_60") + aln(path=">9"))
hang("mapq_underscore_last", aln(mapq="60_") + aln(path=">9"))
hang("mapq_sign_only", aln(mapq="-") + aln(path=">9"))
hang("mapq_two_signs", aln(mapq="+-6") + aln(path=">9"))
hang("mapq_inner_blank", aln(mapq="6 0") + aln(path=">9"))
hang("mapq_nul", aln(mapq="60\0") + aln(path=">9"))
one("mapq_blanks", aln(mapq=" 60 ") + aln(mapq="\x0b60\x0c", path=">9"))
one("mapq_plus", aln(mapq="+60") + aln(mapq="59", path=">9"))
one("mapq_underscore", aln(mapq="6_0") + aln(mapq="59", path=">9"))
one("mapq_zeros", aln(mapq="0060") + aln(mapq="-0", path=">9"))
one("mapq_minus_zero", aln(mapq="-0") + aln(mapq="0", path=">9") + aln(mapq="+0", path=">8", AS=101))
one("mapq_wide", aln(mapq="100000000000000000") + aln(mapq="99999999999999999", path=">9"))
gaf_case("mapq_too_wide", {5: aln(mapq="1" + "0" * 30) + aln(path=">9")})
gaf_case("mapq_other_digits", {5: aln(mapq="\u0666\u0660") + aln(path=">9")})
gaf_case("mapq_other_blank", {5: aln(mapq="\u00a060") + aln(path=">9")})

# ---- fewer fields, moved fields ----
hang("fields_8", aln(fields=8, AS=None, end=0) + aln(fields=8, AS=None, end=0, path=">9"))
hang("fields_9", aln(fields=9, AS=None, end=0) + aln(fields=9, AS=None, end=0, path=">9"))
hang("fields_11", aln(fields=11, AS=None, end=0) + aln(fields=11, AS=None, end=0, path=">9"))
hang("fields_11_with_fn", aln(fields=11, AS=None, end=1) + aln(fields=11, AS=None, end=1, path=">9"))
one("fields_8_single", aln(fields=8, AS=None, end=0))
one("fields_1_single", aln(fields=1, AS=None, end=0))
one("fields_1_pair", aln(fields=1, AS=None, end=1) + aln(fields=1, AS=None, end=2))
one("fields_1_identical", aln(fields=1, AS=None, end=1) + aln(fields=1, AS=None, end=1, mate="other"))
hang("fields_5_path_missing", aln(fields=5, AS=None, end=0, extra=["x"] * 6 + ["60", "AS:i:1"]) +
    aln(fields=5, AS=None, end=0, extra=["y"] * 6 + ["60", "AS:i:1"]))
one("fn_in_the_middle", "rA_C2T_5_ACGT\t100\t0\tfn:Z:m\t100\t+\t>1\t500\t10\t110\t100\t100\t60\tAS:i:5\n"
    "rA_C2T_5_ACGT\t100\t0\tfn:Z:m\t100\t+\t>2\t500\t10\t110\t100\t100\t60\tAS:i:5\n")
one("fn_in_the_middle_moves_mapq", "rA_C2T_5_ACGT\tfn:Z:m\t100\t0\t100\t+\t>1\t500\t10\t110\t100\t7\t60\tAS:i:5\n"
    "rA_C2T_5_ACGT\tfn:Z:m\t100\t0\t100\t+\t>2\t500\t10\t110\t100\t3\t61\tAS:i:5\n")
one("fn_twice", aln(end=1, extra=["fn:Z:second"]) + aln(end=1, extra=["fn:Z:third"], path=">9", mapq=3))
one("fp_twice", aln(end=2, extra=["x:i:1", "fp:Z:second"]))
hang("fn_and_fp", aln(end=1, extra=["fp:Z:x"]))
hang("fp_and_fn", aln() + aln(end=2, extra=["fn:Z:x"]))
one("fn_in_name", aln(name="fn:Z:x", end=0) + aln(name="fn:Z:x", end=0, path=">9", mapq=3))
one("fp_in_name", aln(name="fp:Z:x", end=0))
hang("fp_in_name_and_fn", aln(name="fp:Z:x", end=1))
one("fn_in_name_and_fn", aln(name="fn:Z:x", end=1))
one("fn_bare", aln(end=0, extra=["fn:Z:"]))
one("fn_upper", aln(end=0, extra=["FN:Z:x"]) + aln(end=0, extra=["Fn:Z:x"], path=">9", mapq=3))
one("fn_not_first_in_field", aln(end=0, extra=["xfn:Z:x"]))

# ---- the name of a read ----
one("name_underscores", aln(name="a_b_c_d") + aln(name="a_b_c", end=2))
hang("name_no_underscore", "abc\t100\t0\t100\t+\t>1\t500\t10\t110\t100\t100\t60\n")
hang("name_one_underscore", "a_bcd\t100\t0\t100\t+\t>1\t500\t10\t110\t100\t100\t60\n")
hang("name_two_underscores", "a_C2T_5\t100\t0\t100\t+\t>1\t500\t10\t110\t100\t100\t60\n")
hang("name_conversion_two_chars", aln(conv="C2"))
hang("name_conversion_empty", aln(conv=""))
one("name_conversion_long", aln(conv="XYZW") + aln(conv="X.Z", end=2))
one("name_conversion_unicode", aln(conv="\u00e92\u00fc") + aln(conv="\U0001f600-\u4e2d", end=2))
hang("name_only_underscores", "___\t100\t0\t100\t+\t>1\t500\t10\t110\t100\t100\t60\n")
one("name_empty_read", aln(name="") + aln(name="", end=2))
one("name_empty_sequence", aln(seq=""))
one("name_number_is_text", aln(idx="xx") + aln(idx="", end=2) + aln(idx="-1", name="q"))
one("name_blanks", aln(name="a b") + aln(name="a  b") + aln(name="a b", end=2))
one("name_unicode", aln(name="r\u00e9\u4e2d\U0001f600") + aln(name="r\u00e9\u4e2d\U0001f600", end=2))
one("name_tags", aln(name="os:Z:x") + aln(name="ri:i:9", end=2) + aln(name="mp:i:1", path=">1") + aln(name="mp:i:1", path=">9"))

# ---- lines ----
hang("line_empty", "\n")
hang("line_empty_between", aln() + "\n" + aln(name="b"))
hang("line_empty_last", aln() + "\n")
hang("line_blanks", "   \t \n")
one("line_tab_at_end", aln()[:-1] + "\t\n" + aln(name="b")[:-1] + "\t\t \n")
one("line_tab_at_start", "\t" + aln() + " \t" + aln(name="b"))
one("line_blanks_at_ends", "  " + aln()[:-1] + "  \n")
one("line_empty_field_inside", "rA_C2T_5_ACGT\t100\t\t100\t+\t>1\t500\t10\t\t100\t100\t60\tAS:i:5\t\tfn:Z:m\n")
one("line_crlf", aln()[:-1] + "\r\n" + aln(name="b")[:-1] + "\r\n")
one("line_cr_only", aln()[:-1] + "\r" + aln(name="b")[:-1] + "\r")
one("line_cr_splits", aln()[:-1] + "\r" + aln(name="b", end=2))
hang("line_cr_inside_a_record", "rA_C2T_5_ACGT\t100\r0\t100\t+\t>1\t500\t10\t110\t100\t100\t60\n")
one("line_cr_cr_lf", aln(end=2)[:-1] + "\r")
hang("line_cr_cr_lf_empty_line", aln()[:-1] + "\r\r\n")
one("line_no_final_newline", aln() + aln(name="b")[:-1])
one("line_no_final_newline_single", aln()[:-1])
one("line_unicode_blanks_at_ends", "\u00a0" + aln()[:-1] + "\u2003\n" + "\u3000" + aln(name="b")[:-1] + "\u2028\n")
one("line_separators_at_ends", "\x1c" + aln()[:-1] + "\x1f\n" + "\x1d\x1e" + aln(name="b")[:-1] + "\x85\n")
one("line_vt_ff_inside", "rA_C2T_5_ACGT\t10\x0b0\t0\t1\x0c00\t+\t>1\t500\t10\t110\t100\t100\t60\tfn:Z:m\n")
one("line_separators_inside", "rA_C2T_5_ACGT\t10\x1c0\t0\t1\x850\t+\t>1\t5\u20280\t10\t110\t100\t100\t60\tfn:Z:m\n")
one("line_nul_inside", "rA_C2T_5_ACGT\t10\x000\t0\t100\t+\t>1\t500\t10\t110\t100\t100\t60\tfn:Z:m\n" + aln(name="b\0c"))
one("line_bom", "\ufeff" + aln() + aln())
one("line_tab_only_fields", "rA_C2T_5_ACGT\t\t\t\t\t\t\t\t\t\t\t\t\tx\n")
one("line_long", aln(extra=["zz:Z:" + "ACGT" * 60000]) + aln(name="b"))
hang("bytes_ff", b(aln())[:-1] + b"\txx:Z:\xff\n")
hang("bytes_surrogate", b(aln())[:-1] + b"\txx:Z:\xed\xa0\x80\n")
hang("bytes_overlong", b(aln())[:-1] + b"\txx:Z:\xc0\xaf\n")
hang("bytes_too_high", b(aln())[:-1] + b"\txx:Z:\xf4\x90\x80\x80\n")
hang("bytes_cut_at_end", b(aln())[:-1] + b"\txx:Z:\xe2\x82")
hang("bytes_bad_after_many_lines", b(aln() * 3000) + b"\xff\n")
one("bytes_highest", b(aln())[:-1] + b"\txx:Z:\xf4\x8f\xbf\xbf\xef\xbf\xbf\xed\x9f\xbf\n")

# ---- the path, where alignments are still tied ----
for i, p in enumerate(["1", ">", "", ">>1", ">1>", "a>1", ">1>>2", "<<", "<", ">1<", "1>", "1>2", ">>", "*", ">1><2"]):
    hang("path_bad_%d" % i, aln(path=p) + aln(path=">9"))
    hang("path_bad_second_%d" % i, aln(path=">9") + aln(path=p))
one("path_bad_not_looked_at", aln(path="1", mapq=3) + aln(path=">9") + aln(path=">8", AS=1))
one("path_bad_single", aln(path=">>") + aln(path="", end=2))
one("path_bad_identical", aln(path="x") + aln(path="x"))
one("path_unicode_marker_lookalike", aln(path=">1\uff1e2") + aln(path=">1\uff1e2", AS=100, extra=["z"]))

# ---- several files ----
gaf_case("files_in_order", {999: aln(name="z"), 0: aln(name="y"), 500: aln(name="x") + aln(name="w", end=2)})
gaf_case("files_same_read", {3: aln(path=">1"), 7: aln(path=">2"), 8: aln(path=">1", end=2)})
gaf_case("files_all_empty", {})
gaf_case("files_missing_one", {4: aln()}, missing=[5], timeout=HANG)
gaf_case("files_missing_first", {4: aln()}, missing=[0], timeout=HANG)
gaf_case("files_missing_all", {}, missing=range(1000), extra={"wd/": None}, timeout=HANG)
gaf_case("files_one_is_a_directory", {4: aln()}, missing=[6], extra={"wd/alignment.6.gaf/": None}, timeout=HANG)
gaf_case("files_one_not_readable", {4: aln(), 6: (aln(), 0)}, timeout=HANG)
gaf_case("files_error_after_results", {4: aln() * 2000, 6: "\n", 8: aln(name="b")}, timeout=HANG)

# ---- the workers ----
gaf_case("t0", {5: aln()}, args=["mergegaf", "-work_dir", "wd", "-t", "0"], timeout=HANG)
gaf_case("t_negative", {5: aln()}, args=["mergegaf", "-work_dir", "wd", "-thread", "-3"], timeout=HANG)
gaf_case("t4_one_file", {5: aln() + aln(name="b") + aln(name="b", path=">7")}, args=["mergegaf", "-work_dir", "wd", "-t", "4"])
gaf_case("t16_one_file", {998: aln() + aln(name="b")}, args=["mergegaf", "-work_dir", "wd", "-t", "16"])
gaf_case("t4_error", {5: aln(), 700: "\n"}, args=["mergegaf", "-work_dir", "wd", "-t", "4"], timeout=HANG)
gaf_case("t_from_config", {5: aln()}, args=["mergegaf", "-work_dir", "wd"], extra={"config.ini": "[default]\nvg_path = vg\nthread = 0\n"},
         timeout=HANG)

# ---- the directory and what is removed at the end ----
case("merge_workdir_default", ["mergegaf", "-t", "1"],
     files=dict({"alignment.%d.gaf" % i: "" for i in range(1000)}, **{"alignment.5.gaf": aln(), "C2T.R1.fastq": "x\n"}))
gaf_case("workdir_slash", {5: aln()}, args=["mergegaf", "-work_dir", "wd/", "-t", "1"])
gaf_case("workdir_dot_slash", {5: aln()}, args=["mergegaf", "-work_dir", "./wd//", "-t", "1"])
gaf_case("cleanup", {5: aln()}, extra={
    "wd/C2T.R1.fastq": "a\n", "wd/C2T.R2.fastq": "a\n", "wd/G2A.R1.fastq": "a\n", "wd/G2A.R2.fastq": "a\n",
    "wd/C2T.R1.fastq.gz": "a\n", "wd/C2T.R2.fastq.gz": "a\n", "wd/G2A.R1.fastq.gz": "a\n", "wd/G2A.R2.fastq.gz": "a\n",
    "wd/C2T.R3.fastq": "kept\n", "wd/c2t.R1.fastq": "kept\n", "wd/C2T.R1.fq": "kept\n", "wd/alignment.1000.gaf": "kept\n",
    "wd/alignment.05.gaf": "kept\n", "wd/alignment.gaf.old": "kept\n", "wd/sub/alignment.5.gaf": "kept\n",
    "wd/alignment.Ref_C2T.R1_C2T.R2_G2A.log": "kept\n", "wd/graph.methyl": "kept\n", "C2T.R1.fastq": "kept\n",
    "alignment.5.gaf": "kept\n"})
gaf_case("cleanup_directory_in_the_way", {5: aln()}, extra={
    "wd/C2T.R1.fastq": "a\n", "wd/C2T.R2.fastq.gz": "a\n", "wd/G2A.R1.fastq.gz/": None, "wd/G2A.R2.fastq": "a\n"})
gaf_case("output_replaced", {5: aln()}, extra={"wd/alignment.gaf": "old text\n" * 1000})
# The Python program loses its writer here and ends with status 0 and without alignment.gaf.
gaf_case("output_is_a_directory", {5: aln()}, extra={"wd/alignment.gaf/": None}, accept="c-stops")
case("merge_workdir_missing", ["mergegaf", "-work_dir", "nowhere", "-t", "1"], accept="c-stops")

# ---- many alignments without anything wrong in them ----
rng = random.Random(20261205)
PATHS = [">1", "<1", ">2", ">1>2", ">2>3", "<3<2", ">4", ">5>6>7", "<7", ">s1>s2", "<s2", ">10"]


def random_alignment(name, end):
    return aln(name=name, conv=rng.choice(["C2T", "G2A"]), idx=rng.randrange(1000), seq=rng.choice(["ACGT", "ACGTT", "CCGG"]),
               end=end, mapq=rng.choice([0, 0, 30, 60, 60, 60, -1]), AS=rng.choice([None, 80, 90, 100, 100, 100, "1:100"]),
               path=rng.choice(PATHS), mate=rng.choice(["m1", "m2"]), extra=rng.choice([(), (), ("cs:Z::100",), ("AS:i:100",)]))


def random_file(reads, paired):
    lines = []
    for r in range(reads):
        name = "read%d" % rng.randrange(reads * 2)
        for end in ((1, 2) if paired else (0,)):
            for _ in range(rng.choice([0, 1, 1, 1, 2, 2, 3, 5])):
                lines.append(random_alignment(name, end))
    rng.shuffle(lines)
    # tied alignments need a score: without one the Python program stops
    return "".join(line if "AS:i:" in line else line[:-1] + "\tAS:i:77\n" for line in lines)


gaf_case("random_paired", {i: random_file(400, True) for i in (0, 1, 2, 500, 999)})
gaf_case("random_single", {i: random_file(600, False) for i in (3, 4, 998)})
gaf_case("random_one_read", {5: "".join(random_alignment("r", rng.choice([1, 2])) for _ in range(4000)).replace("\n", "\tAS:i:1\n")})
gaf_case("random_all_files", {i: random_file(8, True) for i in range(1000)})


# ---- a directory with a name that is not UTF-8 text ----
BYTES_WD = b"w\xffd"
BYTES_FILES = {BYTES_WD + b"/alignment.%d.gaf" % i: "" for i in range(1000)}
BYTES_FILES[BYTES_WD + b"/alignment.5.gaf"] = (aln() + aln(end=2) + aln(name="rB", mapq=20) + aln(name="rB", mapq=30, path=">7")
                                               + aln(name="rC", end=2, AS=90) + aln(name="rC", end=2, AS=95, path="<3"))
BYTES_FILES[BYTES_WD + b"/alignment.998.gaf"] = aln(name="rD", idx=998) + aln(name="rD", idx=998, path=">9")
BYTES_FILES[BYTES_WD + b"/C2T.R1.fastq"] = "@r\nA\n+\nI\n"
BYTES_FILES[BYTES_WD + b"/G2A.R2.fastq.gz"] = "not looked at\n"
case("merge_bytes_work_dir", ["mergegaf", "-work_dir", BYTES_WD, "-t", "1"], files=BYTES_FILES)
case("merge_bytes_work_dir_t3", ["mergegaf", "-work_dir", BYTES_WD, "-t", "3"], files=BYTES_FILES, unordered=["*/alignment.gaf"])
case("merge_bytes_work_dir_slash", ["mergegaf", "-work_dir", BYTES_WD + b"/", "-t", "1"], files=BYTES_FILES)
case("merge_bytes_work_dir_missing", ["mergegaf", "-work_dir", BYTES_WD, "-t", "1"], timeout=HANG, accept="c-stops")
case("merge_bytes_work_dir_one_missing", ["mergegaf", "-work_dir", BYTES_WD, "-t", "1"],
     files={k: v for k, v in BYTES_FILES.items() if not k.endswith(b"/alignment.3.gaf")}, timeout=HANG)
