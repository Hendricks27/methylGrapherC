"""How a Python hands the text of a file on to the operating system.

    python -I report_buffers.py <seed> <count> <file> [<size>...]

For <count> random sequences of write() calls on a file opened with open(<file>, "w"), one line
is printed: "<multi> <length> ... | <size> ...": the lengths of the texts in bytes (<multi> 1:
texts with characters of two bytes), and the size of the file after each call and after close().
The lengths are drawn around the sizes at which the buffers of a file object are handed on:
4096, 8192 and the <size>s (default: the block size of the directory of <file>, which is the
size of the buffer of io.BufferedWriter up to Python 3.13; give 131072 as well for Python 3.14).

report_buffers.c does the same writes with src/pyout.c and prints the same lines; see
report_buffers.sh.
"""
import os
import random
import sys

seed, count, path = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
sizes = [int(a) for a in sys.argv[4:]] or [os.stat(os.path.dirname(os.path.abspath(path))).st_blksize]
rng = random.Random(seed)


def length():
    k = rng.randrange(12)
    big = rng.choice(sizes)
    if k < 3:
        return rng.randrange(0, 120)
    if k < 5:
        return rng.choice([4096, 8192, big, 2 * big]) + rng.randrange(-3, 4)
    if k < 7:
        return rng.randrange(0, 9000)
    if k < 8:
        return rng.randrange(0, 3 * big)
    if k < 9:
        return rng.choice([8192 - 71, 8192 - 59, 16384, 12288, big + 8192, max(big - 8192, 1)]) + rng.randrange(-2, 3)
    if k < 10:
        return rng.choice([big, big, 2 * big, big - 100, big - 8192, big - 4096])
    if k < 11:
        return rng.choice([8192, 8191, 8193, 4096, 100, 71, 59])
    return rng.randrange(0, 40)


for _ in range(count):
    lens = [max(length(), 0) for i in range(rng.randrange(1, 12))]
    multi = rng.randrange(4) == 0  # text with characters of two bytes
    f = open(path, "w", encoding="utf-8")
    seen = []
    for m in lens:
        f.write(("é" * (m // 2) + "x" * (m % 2)) if multi else "x" * m)
        seen.append(os.path.getsize(path))
    f.close()
    seen.append(os.path.getsize(path))
    print(int(multi), " ".join(map(str, lens)), "|", " ".join(map(str, seen)))
