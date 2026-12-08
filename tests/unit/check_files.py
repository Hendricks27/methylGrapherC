#!/usr/bin/env python3
"""Compare how methylGrapherC reads two side files with how the Python program reads them.

    check_files.py <path to build/json_tool> <path to build/config_tool>

1. The node replacement table (src/replacement.c against Python's json module): random tables
   in many spellings, valid and damaged. Where Python cannot read a file, the C code must
   decline it; where Python can, it must arrive at the same table. (It is allowed to decline a
   group that is a list with something in it, which Python accepts when it is a list of pairs.)

2. config.ini (src/config.c against utility.ConfigParser and the lines of main.py around it):
   the default number of threads and the vg executable.

Both tools are told the version of the interpreter that runs this script, as methylGrapherC
is with -python_version: Pythons differ in the longest number they read.
"""
import os
import sys
import json
import random
import shutil
import tempfile
import subprocess

JSON_TOOL, CONFIG_TOOL = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
INVALID_ID = 0xFFFFFFFF
failures = 0
rng = random.Random(12022026)
work = tempfile.mkdtemp(prefix="methylGrapherC_files_")
PYTHON_VERSION = "%d.%d.%d" % sys.version_info[:3]


# ---- the node replacement table ----------------------------------------------------------

def plain_segment_id(name):
    # fastcall._plain_segment_id of methylGrapher
    return (isinstance(name, str) and name.isascii() and name.isdigit() and (name == "0" or name[0] != "0")
            and len(name) <= 10 and int(name) < INVALID_ID - 1)


def python_table(path):
    """The table as alignment_parse_worker() builds it, cut down to what can match a segment."""
    with open(path) as fh:
        raw = json.load(fh)
    merged = {}
    for group in raw.values():
        merged.update(group)
    table = {}
    for key, value in merged.items():
        if plain_segment_id(key):
            table[int(key)] = int(value) if plain_segment_id(value) else None
    return table, any(isinstance(group, list) and group for group in raw.values())


def spell(text):
    """A JSON string for `text`, spelled in one of several ways."""
    how = rng.random()
    if how < 0.6:
        return json.dumps(text)
    if how < 0.8:
        return '"' + "".join(f"\\u{ord(c):04x}" if rng.random() < 0.5 and ord(c) < 0x10000 else json.dumps(c)[1:-1] for c in text) + '"'
    return json.dumps(text, ensure_ascii=False)


KEYS = [str(i) for i in range(1, 25)] + ["0", "007", "+3", "12 ", " 12", "", "abc", "4294967293", "4294967294", "4294967295", "12345678901",
                                         "1é", "١٢", "1.0", "1e1", "😀", "tab\there", "quote\"", "back\\slash", "nl\n"]


class Raw:
    """A value given as JSON text."""

    def __init__(self, text):
        self.text = text


# CPython 3.11 and later (and patched earlier ones) refuse integers of more than 4300 digits
VALUES = KEYS + [5, 7.5, None, True, [], ["1"], {"1": "2"}, {}, -0.0, 1e300, Raw("7" * 4300), Raw("7" * 4301), Raw("-" + "7" * 4301),
                 Raw("7" * 4301 + ".5"), Raw("7" * 4301 + "e3")]


def render(value):
    if isinstance(value, Raw):
        return value.text
    if isinstance(value, str):
        return spell(value)
    if isinstance(value, float) and rng.random() < 0.1:
        return rng.choice(["NaN", "Infinity", "-Infinity", "1E+2", "0.5e-3", "-0"])
    return json.dumps(value)


def ws():
    return "".join(rng.choice([" ", "\n", "\t", "\r", "\r\n", ""]) for _ in range(rng.randint(0, 3)))


def random_table_text():
    groups = []
    names = ["CT", "GA", "", "x", "CT", "é", "esc\n"]
    for _ in range(rng.randint(0, 4)):
        name = rng.choice(names)
        kind = rng.random()
        if kind < 0.85:
            members = []
            for _ in range(rng.randint(0, 12)):
                members.append(spell(rng.choice(KEYS)) + ws() + ":" + ws() + render(rng.choice(VALUES)))
            body = "{" + ws() + ("," + ws()).join(members) + ws() + "}"
        else:
            body = rng.choice(["[]", '""', "[[\"1\", \"2\"]]", "5", "null", "\"12\"", "[1, 2]", "true"])
        groups.append(spell(name) + ws() + ":" + ws() + body)
    text = ws() + "{" + ws() + ("," + ws()).join(groups) + ws() + "}" + ws()
    data = text.encode("utf-8", "surrogatepass") if rng.random() < 0.02 else text.encode("utf-8", "replace")
    damage = rng.random()
    if damage < 0.25 and data:
        kind = rng.choice(["cut", "flip", "insert", "bom", "tail", "control", "escape", "comma", "top"])
        at = rng.randrange(len(data))
        if kind == "cut":
            data = data[:at]
        elif kind == "flip":
            data = data[:at] + bytes([rng.randrange(256)]) + data[at + 1:]
        elif kind == "insert":
            data = data[:at] + rng.choice([b"\xff", b"\xc3", b",", b"}", b"{", b"\"", b"\\", b"\x00", b"0", b" "]) + data[at:]
        elif kind == "bom":
            data = b"\xef\xbb\xbf" + data
        elif kind == "tail":
            data += rng.choice([b"x", b"{}", b",", b"\x00", b"\n\n", b"]"])
        elif kind == "control":
            data = data.replace(b"\"1", b"\"\x01", 1)
        elif kind == "escape":
            data = data.replace(b"\\u", rng.choice([b"\\x", b"\\u12", b"\\U", b"\\"]), 1)
        elif kind == "comma":
            data = data.replace(b"}", b",}", 1)
        else:
            data = rng.choice([b"[]", b"\"x\"", b"5", b"", b"null", b"{\"CT\": {\"1\": \"2\"}} {}", b"{'CT': {}}"])
    return data


def check_tables(rounds):
    global failures
    path = os.path.join(work, "table.json")
    counts = {"same": 0, "both decline": 0, "declined (group is a list)": 0}
    for _ in range(rounds):
        data = random_table_text()
        with open(path, "wb") as fh:
            fh.write(data)
        try:
            expect, odd_group = python_table(path)
            python_ok = True
        except Exception:
            expect, odd_group, python_ok = None, False, False
        p = subprocess.run([JSON_TOOL, path, PYTHON_VERSION], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        problem = None
        if p.returncode == 0:
            got = {}
            for line in p.stdout.decode().splitlines():
                source, target = line.split()
                got[int(source)] = None if target == "-" else int(target)
            if not python_ok:
                problem = "the C code reads a file Python cannot read"
            elif got != expect:
                problem = f"tables differ: python {expect}, C {got}"
            else:
                counts["same"] += 1
        elif p.returncode == 3:
            if python_ok and not odd_group:
                problem = "the C code declines a table Python reads: " + p.stderr.decode()[:160]
            else:
                counts["both decline" if not python_ok else "declined (group is a list)"] += 1
        else:
            problem = f"exit status {p.returncode}: {p.stderr.decode()[:200]}"
        if problem:
            failures += 1
            if failures < 12:
                print("MISMATCH", problem, "\n   ", data[:300])
    print(f"{'ok      ' if not failures else 'MISMATCH'} node replacement table: {rounds} files, {counts}", flush=True)


# ---- config.ini ----------------------------------------------------------------------------

class ConfigParser(object):
    # verbatim from methylGrapher's utility.py, without find()

    def __init__(self, filename):
        self._path = filename
        self._data = {}
        self.parse()

    def parse(self):
        with open(self._path, "r") as f:
            block_name = ""
            key = ""
            for line in f:
                line = line.strip()
                if len(line) == 0 or line.startswith("#"):
                    continue

                if line.startswith("["):
                    block_name = line[1:-1]
                    self._data[block_name] = {}
                    continue
                else:
                    if "=" in line:
                        key, value = line.split("=")
                        key = key.strip()
                        value = value.strip()
                        self._data[block_name][key] = value
                    else:
                        self._data[block_name][key] = None
        return

    def get(self, block_name, key):
        res = None
        try:
            res = self._data[block_name][key]
        except KeyError:
            pass
        return res


def python_defaults(path):
    # the lines of main.py around the configuration file
    vg_path = "vg"
    thread = 1
    try:
        config = ConfigParser(path)
        vg_path = config.get("default", "vg_path")
        thread = config.get("default", "thread")
    except:  # noqa: E722 (as in main.py)
        pass
    try:
        thread = int(thread)
    except:  # noqa: E722
        thread = 1
    return vg_path, thread


CONFIG_LINES = ["[default]", "[default]", "[default]", "[other]", "[]", "[", "[default", " [default] ", "thread = 4", "thread=8", "thread = ", "thread",
                "vg_path = vg", "ga_path", "a = b = c", "# thread = 9", "", "   ", "  thread =  7  ", "thread = x", "thread = 1_0", "thread = +3",
                "thread = -2", "thread = 0", "THREAD = 5", "thread : 5", "thread = 2.5", "= 5", "thread == 6", "thread = 99999999999999999999999",
                "# caf\u00e9", " thread = 6 ", "thread =  11", "thread = \u0663", "x\u00e9 = 1", "thread\t=\t12", "thread = 1 2",
                "\x1cthread = 13\x1f", "thread = 14\x0b", "[default]\u3000", "\ufeff[default]", "thread = 4 # four",
                "thread = " + "0" * 4299 + "3", "thread = " + "0" * 4300 + "3",
                "vg_path = /opt/apps/vg/1.59.0/vg", "vg_path=vg", "vg_path = ", "vg_path", "vg_path = a b", "vg_path = caf\u00e9/vg",
                "vg_path = x\x00y", " vg_path\u00a0=\u3000vg\u2003", "vg_path = 'vg'", "VG_PATH = no", "vg_path = -", "vg_path = \U0001f600",
                "vg_path = v\x1cg", "[default]x", "x[default]", "[default]]", "[[default]]", "[\u00e9default\u00e9]", "vg_path = \x85vg\x85"]


def check_configs(rounds):
    global failures
    directory = os.path.join(work, "config")
    os.makedirs(directory)
    path = os.path.join(directory, "config.ini")
    bad = declined = 0
    for _ in range(rounds):
        lines = [rng.choice(CONFIG_LINES) for _ in range(rng.randint(0, 9))]
        data = "".join(line + rng.choice(["\n", "\n", "\r\n", "\r"]) for line in lines).encode()
        if lines and rng.random() < 0.2:
            data = data[:-1]
        if rng.random() < 0.03:
            data += b"\xff"
        with open(path, "wb") as fh:
            fh.write(data)
        vg_path, expect = python_defaults(path)
        p = subprocess.run([CONFIG_TOOL, PYTHON_VERSION], cwd=directory, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if p.returncode == 3 and "outside ASCII" in p.stderr.decode():
            declined += 1  # a thread entry in another script: allowed to decline
            continue
        got = got_vg = None
        if p.returncode == 0:
            first, second = p.stdout.decode().split("\n")[:2]
            got = int(first)
            got_vg = second
        if abs(expect) >= 10 ** 18:
            expect = 2 ** 63 - 1 if expect > 0 else -2 ** 63
        if vg_path is None:
            expect_vg = "None"
        elif "\x00" in vg_path:  # the C code keeps the text up to there and notes that there is one
            expect_vg = "=" + vg_path.split("\x00")[0].encode().hex() + " NUL"
        else:
            expect_vg = "=" + vg_path.encode().hex()
        if got != expect or got_vg != expect_vg:
            bad += 1
            if bad < 10:
                print(f"MISMATCH config.ini {data!r}: python {expect} {expect_vg}, C {got} {got_vg} (status {p.returncode})")
    failures += bad
    print(f"{'ok      ' if not bad else 'MISMATCH'} config.ini: {rounds} files, {bad} different, {declined} declined for a thread entry outside ASCII", flush=True)


check_tables(int(os.environ.get("TABLE_ROUNDS", 6000)))
check_configs(int(os.environ.get("CONFIG_ROUNDS", 4000)))
shutil.rmtree(work, ignore_errors=True)
print(f"DONE {failures} mismatches")
sys.exit(1 if failures else 0)
