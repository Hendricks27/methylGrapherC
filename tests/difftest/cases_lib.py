"""The test cases of run_cases.sh are described in Python and written out as directories."""
import gzip
import os
import shutil

HERE = os.path.dirname(os.path.abspath(__file__))
FAKEVG = os.path.join(HERE, "fakevg")

CASES = {}


class Link:
    """a symbolic link to target (as it is written), or with hard=True another name of a file of the case"""

    def __init__(self, target, hard=False):
        self.target, self.hard = target, hard


def b(text):
    """bytes of a str (UTF-8), or the bytes themselves"""
    return text.encode("utf-8") if isinstance(text, str) else text


def gzipped(text):
    """gzip.compress(), with the header that it writes up to Python 3.10 and from 3.13 on: 3.11 and 3.12 put another
    number for the operating system there (the tenth byte), and the cases are to be the same under every Python"""
    data = gzip.compress(b(text), mtime=0)
    assert data[:9] == b"\x1f\x8b\x08\0\0\0\0\0\x02" and data[9] in (3, 255), data[:10]
    return data[:9] + b"\xff" + data[10:]


def case(name, args, files=None, env=None, timeout=None, ignore=None, progdir=None, accept=None, unordered=None):
    """One run of both programs.

    args     the arguments (str or bytes; no line breaks in them)
    files    {relative path: content}; a path that ends with "/" is a directory;
             a content that is a tuple (content, mode) sets the permissions (in the copies
             that the programs work on), for a directory (None, mode); a Link is a link
    env      {name: value} for both programs
    timeout  seconds
    ignore   files that are not compared
    unordered  files of which the lines are compared without their order
    progdir  {name: content}: files beside the programs
    accept   a known difference (see run_cases.sh): "python-hangs", "c-stops" or "python-does-not-start"
    """
    assert name not in CASES, name
    CASES[name] = dict(args=args, files=files or {}, env=env or {}, timeout=timeout, ignore=ignore or [], progdir=progdir,
                       accept=accept, unordered=unordered or [])


def _write_tree(root, files, modes):
    """The paths may be bytes (names that are not UTF-8 text); permissions are for paths that are text."""
    root = os.fsencode(root)
    os.makedirs(root, exist_ok=True)
    dir_modes = []
    links = []
    for path, content in files.items():
        full = os.path.join(root, b(path))
        if isinstance(content, Link):  # made when the files are there
            links.append((full, content))
            continue
        if b(path).endswith(b"/"):
            os.makedirs(full, exist_ok=True)
            if isinstance(content, tuple):  # (None, mode): set when all the files are there
                dir_modes.append("%o %s\n" % (content[1], path))
            continue
        os.makedirs(os.path.dirname(full) or b".", exist_ok=True)
        if isinstance(content, tuple):
            content, mode = content
            modes.append("%o %s\n" % (mode, path))
        with open(full, "wb") as fh:
            fh.write(b(content))
    for full, link in links:
        os.makedirs(os.path.dirname(full) or b".", exist_ok=True)
        if link.hard:
            os.link(os.path.join(root, b(link.target)), full)
        else:
            os.symlink(b(link.target), full)
    modes.extend(dir_modes)


def write_all(root, only=None):
    for name, c in CASES.items():
        if only and not any(name.startswith(o) for o in only):
            continue
        d = os.path.join(root, name)
        if os.path.exists(d):
            shutil.rmtree(d)
        modes = []
        _write_tree(os.path.join(d, "input"), c["files"], modes)
        if modes:  # set in the copies that the programs get (a file without permissions cannot be copied)
            with open(os.path.join(d, "modes"), "w") as fh:
                fh.write("".join(modes))
        with open(os.path.join(d, "args"), "wb") as fh:
            for a in c["args"]:
                a = b(a)
                assert b"\n" not in a and b"\0" not in a, name
                fh.write(a + b"\n")
        if c["env"]:
            with open(os.path.join(d, "env"), "wb") as fh:
                for k, v in c["env"].items():
                    assert b"\n" not in b(v), name
                    fh.write(b(k) + b"=" + b(v) + b"\n")
        if c["timeout"]:
            with open(os.path.join(d, "timeout"), "w") as fh:
                fh.write("%d\n" % c["timeout"])
        if c["ignore"]:
            with open(os.path.join(d, "ignore"), "w") as fh:
                fh.write("".join(p + "\n" for p in c["ignore"]))
        if c["unordered"]:
            with open(os.path.join(d, "unordered"), "w") as fh:
                fh.write("".join(p + "\n" for p in c["unordered"]))
        if c["accept"]:
            with open(os.path.join(d, "accept"), "w") as fh:
                fh.write(c["accept"] + "\n")
        if c["progdir"] is not None:
            _write_tree(os.path.join(d, "progdir"), c["progdir"], [])
