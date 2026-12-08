"""The command line as main.py reads it, vg_check, and config.ini."""
from cases_lib import FAKEVG, Link, case

# ---- commands and help ----
case("cli_noargs", [])
for i, a in enumerate(["help", "-h", "--help", "HELP", "Help", "--HELP"]):
    case("cli_help_%d" % i, [a])
case("cli_unknown_cmd", ["foo"])
case("cli_unknown_cmd_upper", ["FooBar", "-t", "x"])
case("cli_unknown_cmd_empty", [""])
case("cli_unknown_cmd_dash", ["-t"])
case("cli_unknown_arg", ["align", "x"])
case("cli_unknown_arg_after_options", ["align", "-fq1", "a.fq", "stray", "-t", "zz"])
case("cli_unknown_arg_empty", ["help", ""])
case("cli_missing_value", ["align", "-fq1"])
case("cli_missing_value_second", ["help", "-t", "2", "-work_dir"])
case("cli_dash_only_no_value", ["help", "-"])
case("cli_dash_only_value", ["help", "-", "x"])
case("cli_double_dash_option", ["help", "--t", "x"])
case("cli_unknown_option_ignored", ["help", "-nonsense", "1", "-T", "x", "-Thread", "y"])
case("cli_value_looks_like_option", ["help", "-work_dir", "-t", "-t", "2"])

# ---- yes/no options: they are read before anything else is done ----
for i, v in enumerate(["Y", "n", " YES ", "tRuE", "F", "0", "1", "no", "T", "false", "\tyes\n".replace("\n", " ")]):
    case("cli_bool_ok_%d" % i, ["help", "-trim", v, "-cg_only", v, "-compress", v])
for i, v in enumerate(["maybe", "", "yes!", "it's", '"q"', "a'b\"c", "tab\there", "é", "\x7f", "\U0001f600", "2", "truee",
                       "y e s", "\\", " ", "ok ", "\x1b[0m", "­", "͸", "퟿", "ｙ"]):
    case("cli_bool_bad_%d" % i, ["help", "-trim", v])
case("cli_bool_order", ["help", "-trim", "bad1", "-discard_multimapped", "bad2", "-directional", "bad3"])
case("cli_bool_twice", ["help", "-trim", "bad", "-trim", "Y"])
case("cli_bool_twice_bad_last", ["help", "-trim", "Y", "-trim", "bad"])
case("cli_bool_before_int", ["help", "-t", "x", "-genotyping_cytosine", "what"])

# ---- whole numbers ----
for i, v in enumerate(["3", " 12 ", "1_0", "+3", "-2", "0", "007", "\t5", "1__0", "_1", "1_", "abc", "1.5", "", " ", "0x10",
                       "1e3", "٣", "12345678901234567890", "-12345678901234567890", "+-1", "１２", "1 2", "9" * 30]):
    case("cli_int_t_%d" % i, ["help", "-t", v])
case("cli_int_thread_then_t", ["help", "-thread", "x", "-t", "3"])
case("cli_int_t_then_thread", ["help", "-t", "x", "-thread", "3"])
case("cli_int_identity_negative", ["help", "-minimum_identity", "-1"])
case("cli_int_mapq_negative", ["help", "-minimum_mapq", "-5"])
case("cli_int_identity_bad", ["help", "-minimum_identity", "x", "-minimum_mapq", "y"])
case("cli_int_mapq_bad", ["help", "-minimum_mapq", "y", "-batch_size", "z"])
case("cli_int_batch_bad", ["help", "-batch_size", "z"])
case("cli_int_batch_negative", ["help", "-batch_size", "-7"])
case("cli_int_huge_thresholds", ["help", "-minimum_identity", "9" * 40, "-minimum_mapq", "9" * 40])
# the longest number that int() takes: 4300 digits from Python 3.11 on (and in the late releases of 3.7 to 3.10), any before
for o in ("thread", "t", "minimum_identity", "minimum_mapq", "batch_size"):
    case("cli_int_digits_4300_" + o, ["help", "-" + o, "0" * 4298 + "20"])
    case("cli_int_digits_4301_" + o, ["help", "-" + o, "0" * 4299 + "20"])
case("cli_int_digits_4300_sign_blanks", ["help", "-t", " +" + "0" * 4298 + "2_0 "])
case("cli_int_digits_4301_sign_blanks", ["help", "-t", " -" + "0" * 4299 + "2_0 "])
case("cli_int_digits_4301_then_bad_bool", ["help", "-t", "0" * 4301, "-trim", "bad"])
case("cli_int_digits_4301_twice", ["help", "-t", "0" * 4301, "-t", "2"])
case("cli_int_digits_4301_thread_then_t", ["help", "-thread", "0" * 4301, "-t", "2"])
case("cli_int_digits_4301_unknown_command", ["nosuch", "-t", "0" * 4301])
case("cli_int_digits_4301_stray", ["help", "-t", "0" * 4301, "stray"])

# ---- what a command needs ----
case("cli_prepare_no_gfa", ["PrepareGenome"])
case("cli_prepare_no_prefix", ["PrepareGenome", "-gfa", "x.gfa"])
case("cli_prepare_no_gfa_with_prefix", ["preparegenome", "-prefix", "p"])
case("cli_align_no_fq1", ["Align"])
case("cli_align_no_index", ["Align", "-fq1", "a.fq"])
case("cli_align_no_fq1_with_index", ["ALIGN", "-index_prefix", "p"])
case("cli_methylcall_no_index", ["MethylCall"])
case("cli_conversionrate_no_index", ["ConversionRate"])
case("cli_mergecpg_no_index", ["MergeCpG"])
case("cli_main_no_fq1", ["Main"])
case("cli_main_no_index", ["main", "-fq1", "a.fq"])

# ---- vg_check ----
case("vgcheck_fake", ["vg_check", "-vg_path", FAKEVG])
case("vgcheck_path_default", ["vg_check"])
case("vgcheck_missing", ["vg_check", "-vg_path", "/nonexistent/dir/vg"])
case("vgcheck_shell_text", ["vg_check", "-vg_path", "echo vg version v1.2.3 #"])
case("vgcheck_shell_quote", ["vg_check", "-vg_path", "echo 'unbalanced"])
case("vgcheck_rc", ["vg_check", "-vg_path", FAKEVG], env={"FAKEVG_VERSION_RC": "7"})
case("vgcheck_stderr_only", ["vg_check", "-vg_path", FAKEVG],
     files={"v.txt": ""}, env={"FAKEVG_VERSION_FILE": "v.txt", "FAKEVG_VERSION_ERR": "vg version v1.2.3"})
case("vgcheck_both_streams", ["vg_check", "-vg_path", FAKEVG], env={"FAKEVG_VERSION_ERR": "a warning of vg"})
for i, text in enumerate([b"vg version v", b"vg version v1", b"vg version v12", b"vg version v\n1.2", b"vg version v\xc3\xa9",
                          b"vg version v\xc3\xa9\xc3\xa9", b"xvg version v1.2.3", b"VG VERSION V1.2.3", b"vg version v\r\r",
                          b"vg  version v1.2.3", b"", b"\n\n", b"vg version v1.59.0\nvg version v1.60.0\n",
                          b"no newline at the end: vg version v1.5.0", b"vg version v1.2.3 \xff\xfe not utf-8\n",
                          b"first line\nsecond \xe9 line\nvg version v1.2.3\n", b"vg version v\xf0\x9f\x98\x80x",
                          b"nul \0 inside vg version v1.2.3\n", b"vg version v1\r\n", b"vg version vab"]):
    case("vgcheck_text_%d" % i, ["vg_check", "-vg_path", FAKEVG], files={"v.txt": text}, env={"FAKEVG_VERSION_FILE": "v.txt"})
# Python waits for the command before it reads: with more text than a pipe holds it never ends.
case("vgcheck_big", ["vg_check", "-vg_path", FAKEVG],
     files={"v.txt": "".join("line %d of a long text\n" % i for i in range(60000)) + "vg version v1.2.3\n"},
     env={"FAKEVG_VERSION_FILE": "v.txt"}, timeout=10, accept="python-hangs")
case("vgcheck_60k", ["vg_check", "-vg_path", FAKEVG],
     files={"v.txt": "".join("line %04d of a long text\n" % i for i in range(2500)) + "vg version v1.2.3\n"},
     env={"FAKEVG_VERSION_FILE": "v.txt"})


# ---- config.ini ----
def ini(vg=FAKEVG, extra=""):
    return "[default]\n# Provide the path to the executable\nvg_path = %s\n%s" % (vg, extra)


TINY_GFA = "H\tVN:Z:1.0\nS\ts1\tACGTCGA\nS\ts2\tCCGG\nL\ts1\t+\ts2\t+\t0M\n"
PREP = ["PrepareGenome", "-gfa", "g.gfa", "-prefix", "p"]

case("config_cwd", ["vg_check"], files={"config.ini": ini("echo cwd: vg version v1.2.3 #")})
case("config_tilde", ["vg_check"], files={"config.ini": ini("echo cwd: vg version v1.2.3 #"),
                                          "~/config.ini": ini("echo tilde: vg version v1.2.3 #")})
case("config_tilde_only", ["vg_check"], files={"~/config.ini": ini("echo tilde: vg version v1.2.3 #")})
case("config_progdir", ["vg_check"], progdir={"config.ini": ini("echo progdir: vg version v1.2.3 #")})
case("config_progdir_and_cwd", ["vg_check"], files={"config.ini": ini("echo cwd: vg version v1.2.3 #")},
     progdir={"config.ini": ini("echo progdir: vg version v1.2.3 #")})
case("config_progdir_and_tilde", ["vg_check"], files={"~/config.ini": ini("echo tilde: vg version v1.2.3 #")},
     progdir={"config.ini": ini("echo progdir: vg version v1.2.3 #")})
case("config_progdir_tilde_inside", ["vg_check"], files={"~/config.ini": ini("echo tilde: vg version v1.2.3 #")},
     progdir={"config.ini": ini("echo progdir: vg version v1.2.3 #"),
              "~/config.ini": ini("echo progdir tilde: vg version v1.2.3 #")})
case("config_option_wins", ["vg_check", "-vg_path", FAKEVG], files={"config.ini": ini("echo cwd: vg version v1.2.3 #")})
case("config_is_directory", ["vg_check"], files={"config.ini/": None})
case("config_unreadable", ["vg_check"], files={"config.ini": (ini("echo cwd: vg version v1.2.3 #"), 0)})

CONFIGS = {
    "no_vg_path": "[default]\nthread = 3\n",
    "empty": "",
    "only_comment": "# nothing\n",
    "no_section": "vg_path = echo vg version v1.2.3 #\n",
    "two_equals": "[default]\nvg_path = echo a=b vg version v1.2.3 #\n",
    "two_equals_later": "[default]\nvg_path = echo vg version v1.2.3 #\n[other]\nx = y = z\n",
    "open_bracket": "[default\nvg_path = echo vg version v1.2.3 #\n",
    "bracket_text_after": "[default]]\nvg_path = echo vg version v1.2.3 #\n",
    "section_spaces": "  [default]  \n   vg_path   =   echo vg version v1.2.3 #   \n",
    "section_inner_space": "[ default ]\nvg_path = echo vg version v1.2.3 #\n",
    "second_default_resets": "[default]\nvg_path = echo one: vg version v1.2.3 #\n[default]\nthread = 2\n",
    "other_section": "[other]\nvg_path = echo other: vg version v1.2.3 #\n[default]\nga_path = x\n",
    "other_section_after": "[default]\nvg_path = echo first: vg version v1.2.3 #\n[other]\nvg_path = echo other: vg version v1.2.3 #\n",
    "key_without_value": "[default]\nvg_path = echo vg version v1.2.3 #\nvg_path\n",
    "bare_word_first": "[default]\nsomething\nvg_path = echo vg version v1.2.3 #\n",
    "bare_word_after_other_key": "[default]\nvg_path = echo vg version v1.2.3 #\nga_path = x\nsomething\n",
    "bare_word_other_section": "[default]\nvg_path = echo vg version v1.2.3 #\n[other]\nsomething\n",
    "bare_word_other_section_key": "[default]\nthread = 2\n[other]\nvg_path = q\n[default]\nsomething\n",
    "empty_value": "[default]\nvg_path =\n",
    "semicolon": "[default]\n; vg_path = no\nvg_path = echo vg version v1.2.3 #\n",
    "hash_inside": "[default]\nvg_path = echo vg version v1.2.3 # not a comment\n",
    "crlf": "[default]\r\nvg_path = echo crlf: vg version v1.2.3 #\r\n",
    "cr_only": "[default]\rvg_path = echo cr: vg version v1.2.3 #\r",
    "bom": "﻿[default]\nvg_path = echo vg version v1.2.3 #\n",
    "not_utf8": b"[default]\nvg_path = echo \xff vg version v1.2.3 #\n",
    "nul": b"[default]\nvg_path = echo vg version v1.2.3 # \0\n",
    "unicode_blank": "[default]\n vg_path =　echo blank: vg version v1.2.3 # \n",
    "form_feed_line": "[default]\nvg_path = echo ff:\x0c vg version v1.2.3 #\n",
    "section_one_char": "[\nvg_path = echo vg version v1.2.3 #\n",
    "section_multibyte_end": "[defaulté\nvg_path = echo vg version v1.2.3 #\n",
    "key_case": "[default]\nVG_PATH = echo upper: vg version v1.2.3 #\n",
    "dup_key": "[default]\nvg_path = echo one: vg version v1.2.3 #\nvg_path = echo two: vg version v1.2.3 #\n",
    "no_final_newline": "[default]\nvg_path = echo nonl: vg version v1.2.3 #",
    "equals_first": "[default]\n= echo vg version v1.2.3 #\n",
    "line_separators": "[default]\nvg_path = echo a\x1cb\x1dc\x1ed\x85e f vg version v1.2.3 #\n",
}
for name, text in CONFIGS.items():
    case("config_text_" + name, ["vg_check"], files={"config.ini": text})

# the thread entry: seen in the command that PrepareGenome runs
THREADS = ["4", " 8 ", "abc", "", "1_6", "+2", "-3", "0", "2.0", "٣", "9" * 25, "1 = 2", "0x4"]
for i, t in enumerate(THREADS):
    case("config_thread_%d" % i, PREP, files={"g.gfa": TINY_GFA, "config.ini": ini(extra="thread = %s\n" % t)})
case("config_thread_none", PREP, files={"g.gfa": TINY_GFA, "config.ini": ini(extra="thread = 5\nthread\n")})
case("config_thread_digits_4300", PREP, files={"g.gfa": TINY_GFA, "config.ini": ini(extra="thread = %s\n" % ("0" * 4299 + "3"))})
case("config_thread_digits_4301", PREP, files={"g.gfa": TINY_GFA, "config.ini": ini(extra="thread = %s\n" % ("0" * 4300 + "3"))})
case("config_thread_digits_4301_option", PREP + ["-t", "2"],
     files={"g.gfa": TINY_GFA, "config.ini": ini(extra="thread = %s\n" % ("0" * 4300 + "3"))})
case("config_thread_digits_4301_help", ["help"], files={"config.ini": ini(extra="thread = %s\n" % ("0" * 4300 + "3"))})
case("cli_int_digits_4301_prepare", PREP + ["-vg_path", FAKEVG, "-t", "0" * 4300 + "3"], files={"g.gfa": TINY_GFA})
case("cli_int_digits_4300_prepare", PREP + ["-vg_path", FAKEVG, "-t", "0" * 4299 + "3"], files={"g.gfa": TINY_GFA})
case("config_thread_option_wins", PREP + ["-t", "7"], files={"g.gfa": TINY_GFA, "config.ini": ini(extra="thread = 5\n")})
case("config_thread_option_thread_wins", PREP + ["-thread", "6"], files={"g.gfa": TINY_GFA, "config.ini": ini(extra="thread = 5\n")})
case("config_thread_both_options", PREP + ["-t", "7", "-thread", "6"], files={"g.gfa": TINY_GFA, "config.ini": ini()})
case("config_no_vg_path_prepare", PREP, files={"g.gfa": TINY_GFA, "config.ini": "[default]\nthread = 2\n"})


# ---- arguments that are not UTF-8 text: Python has them as text, with a character of its own for every such byte ----
NOT_TEXT = [b"\xff", b"\xe2@AN", b"\xe3\x80@Y", b"N\xe2\x80\t", b"\xffN", b"y\xc3", b"\xed\xa0\x80", b"\xf4\x90\x80\x80", b"\xc0\xaf",
            b"caf\xe9", b" \xa0Y ", b"Y\xa0", b"\x85Y", b"Y\xc2", b"\xe2\x80Y", b"\xc2\xa0Y\xff", b"Y\xe2\x80", b"\xf0\x9f\x98",
            b"\xa0", b"1\xc2\x85\x85"]
# One of them is written like UTF-8 for a number above U+10FFFF. In a UTF-8 locale the interpreters up to 3.8.8 and
# 3.9.2 end with a fatal error before they read main.py when an argument has such bytes (docs/BEHAVIOUR.md).
BEYOND_UNICODE = b"\xf4\x90\x80\x80"
assert BEYOND_UNICODE in NOT_TEXT
for i, v in enumerate(NOT_TEXT):
    old = "python-does-not-start" if v == BEYOND_UNICODE else None
    case("cli_bytes_command_%d" % i, [v], accept=old)
    case("cli_bytes_command_help_%d" % i, [b"help" + v], accept=old)
    case("cli_bytes_command_then_options_%d" % i, [v, "-trim", "bad"], accept=old)
    case("cli_bytes_stray_%d" % i, ["help", b"x" + v], accept=old)
    case("cli_bytes_stray_bare_%d" % i, ["help", v, "-t"], accept=old)
    case("cli_bytes_stray_late_%d" % i, ["align", "-t", "2", b"x" + v, "-trim", "bad"], accept=old)
    case("cli_bytes_key_%d" % i, ["help", b"-" + v, "1"], accept=old)
    case("cli_bytes_key_no_value_%d" % i, ["help", b"-" + v], accept=old)
    case("cli_bytes_unknown_value_%d" % i, ["help", "-nonsense", v], accept=old)
    case("cli_bytes_bool_%d" % i, ["help", "-trim", v], accept=old)
    case("cli_bytes_int_%d" % i, ["help", "-t", v], accept=old)
    case("cli_bytes_path_help_%d" % i, ["help", "-work_dir", v, "-index_prefix", v, "-fq1", v, "-fq2", v, "-gfa", v, "-prefix", v,
                                        "-lp", v, "-vg_path", v], accept=old)
for o in ("discard_multimapped", "cg_only", "genotyping_cytosine", "compress", "directional", "trim"):
    case("cli_bytes_bool_" + o, ["help", "-" + o, b"\xffN"])
for o in ("thread", "t", "minimum_identity", "minimum_mapq", "batch_size"):
    case("cli_bytes_int_" + o, ["help", "-" + o, b"1\xff"])
case("cli_bytes_bool_twice", ["help", "-trim", b"\xff", "-trim", "Y"])
case("cli_bytes_bool_twice_bad_last", ["help", "-trim", "Y", "-trim", b"\xff"])
case("cli_bytes_bool_before_int", ["help", "-t", b"\xff", "-compress", b"\xfe"])
case("cli_bytes_int_twice", ["help", "-t", b"\xff", "-t", "2"])
case("cli_bytes_missing_value", ["align", "-fq1", b"r\xff.fq", "-work_dir"])
case("cli_bytes_unknown_command_after", ["foo", b"\xff"])
for cmd in ("PrepareGenome", "Align", "MethylCall", "ConversionRate", "MergeCpG", "Main", "MergeGAF", "vg_check"):
    # nothing is there: what the commands need first
    # (MergeGAF without its directory: the Python program ends with status 0 and without a result, like merge_workdir_missing)
    case("cli_bytes_nothing_there_" + cmd.lower(), [cmd, "-work_dir", b"w\xff", "-index_prefix", b"p\xff", "-fq1", b"r\xff.fq",
                                                    "-gfa", b"g\xff.gfa", "-prefix", b"o\xff", "-t", "1"],
         accept="c-stops" if cmd == "MergeGAF" else None)

# vg_check prints the path of vg: it runs the command and fails then
case("vgcheck_bytes_path", ["vg_check", "-vg_path", b"./vg\xff"], files={b"vg\xff": Link(FAKEVG)})
case("vgcheck_bytes_path_missing", ["vg_check", "-vg_path", b"./vg\xff"])
case("vgcheck_bytes_shell_text", ["vg_check", "-vg_path", b"touch ran\xff; echo vg version v1.2.3 #"])
case("vgcheck_bytes_printed_by_the_command", ["vg_check", "-vg_path", b"echo \xff vg version v1.2.3 #"])
case("vgcheck_bytes_not_found", ["vg_check", "-vg_path", b"touch ran\xff; echo no version #"])
case("vgcheck_bytes_option_over_config", ["vg_check", "-vg_path", b"touch ran\xff; echo vg version v1.2.3 #"],
     files={"config.ini": ini("echo cwd: vg version v1.2.3 #")})
case("vgcheck_bytes_stderr", ["vg_check", "-vg_path", b"touch ran\xff; " + FAKEVG.encode()], env={"FAKEVG_VERSION_ERR": "a warning of vg"})
