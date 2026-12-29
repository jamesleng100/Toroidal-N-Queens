"""Recompute and check the first two generic ranks on 8 through 12 rows."""

import argparse
import csv
from fractions import Fraction
from math import factorial
from pathlib import Path
import re
from struct import Struct
import subprocess
import sys

HERE = Path(__file__).resolve().parent
HEADER = ("m", "excess", "stress_dim", "orbits", "nonzero", "labels", "weight", "loss")
SIZES = range(8, 13)
RANKS = [(m, m % 2 + j) for m in SIZES for j in (0, 2)]


def build(work):
    """Reuse complete ranks and resume the atomic checkpoints of unfinished ranks."""
    work.mkdir(parents=True, exist_ok=True)
    for part in ("atoms", "balance", "combine", "eval", "audit"):
        subprocess.run(["g++", "-O2", "-std=c++17", "-Wall", "-Wextra",
                        str(HERE / f"sub12_{part}.cpp"), "-o", str(work / part)], check=True)
    for m in SIZES:
        if m >= 10:
            for d in range(m % 2, 4, 2):
                for q in range(d + 1):
                    output = work / f"a-{m}-{d}-{q}"
                    if d == 2 and q == 0:
                        subprocess.run([str(work / "balance"), str(m), str(d), str(output)],
                                       check=True)
                    else:
                        subprocess.run([str(work / "atoms"), str(m), str(d), str(q), str(output)],
                                       check=True)
        subprocess.run([str(work / "combine"), str(m), str(work)], check=True)
        for d in range(m % 2, 4, 2):
            subprocess.run([str(work / "audit"), str(m), str(d),
                            str(work / f"c-{m}-{d}")], check=True)
            for a, b in intervals(m, d):
                subprocess.run([str(work / "eval"), str(m), str(d), str(work),
                                str(a), str(b)], check=True)


def intervals(m, d):
    return ((1, 1), (2, 24)) if m >= 11 and d >= 2 else ((1, 24),)


def bank(work, m, d):
    """Check the ranks, orbit sizes and strict key order of a binary result."""
    head = Struct("=qQ")
    item = Struct("=12HI")
    stats = {}
    rank = (3 * m - 2 + d) // 2
    order = 8 * factorial(m)
    with (work / f"c-{m}-{d}").open("rb") as f:
        status, count = head.unpack(f.read(head.size))
        assert status == -1
        last = ()
        for _ in range(count):
            record = item.unpack(f.read(item.size))
            key, size = record[:-1], record[-1]
            assert last < key and not any(key[m:])
            assert size > 0 and order % size == 0
            last = key
            dim = sum(bool((ref >> shift) & 15) for ref in key[:m]
                      for shift in (0, 4, 8, 12)) - rank
            assert 1 <= dim <= 2 * m
            entry = stats.setdefault(dim, [0, 0])
            entry[0] += 1
            entry[1] += size
        assert not f.read(1)
    return stats


def collect(work):
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    for m, d in RANKS:
        checks = bank(work, m, d)
        records = []
        for a, b in intervals(m, d):
            lines = (work / f"e-{m}-{d}-{a}-{b}").read_text().splitlines()
            assert len(lines) == b - a + 2
            done, total = map(int, lines[0].split())
            assert done == total == sum(k for i, (k, _) in checks.items() if a <= i <= b)
            records.extend(lines[1:])
        for j, line in enumerate(records, 1):
            dim, count, nz, labels, w, h = map(int, line.split())
            assert dim == j and checks.get(dim, [0, 0]) == [count, labels]
            assert 0 <= nz <= count and (nz or (not w and not h))
            assert d < 2 or not h
            if count:
                writer.writerow((m, d, dim, count, nz, labels, w, h))


def check():
    result = {(m, d): [0, 0, 0] for m, d in RANKS}
    seen = set()
    with (HERE / "sub12.csv").open(newline="") as f:
        reader = csv.reader(f)
        assert tuple(next(reader)) == HEADER
        for line in reader:
            m, d, dim, count, nz, labels, w, h = map(int, line)
            assert (m, d, dim) not in seen
            seen.add((m, d, dim))
            assert 0 <= nz <= count <= labels <= count * 8 * factorial(m)
            assert count > 0 and 1 <= dim <= 2 * m and (d < 2 or h == 0)
            a = result[m, d]
            a[0] += count
            a[1] += w
            a[2] += h
    with (HERE / "sub10.csv").open(newline="") as f:
        small = {int(row[0]): list(map(int, row[1:])) for row in list(csv.reader(f))[1:]}
    leading = dict((int(m), int(w)) for m, w in
                   re.findall(r"^m=(\d+) leading=(-?\d+)", (HERE / "lead12.out").read_text(), re.M))
    combined = Fraction()
    for m in SIZES:
        low, w, loss = result[m, m % 2]
        high, upper, unused = result[m, m % 2 + 2]
        assert low and high and not unused
        assert w == leading[m]
        sub = upper - loss
        if m <= 10:
            assert [low, high, w, loss, upper, sub] == small[m]
        else:
            combined += Fraction(sub, factorial(m))
        print(f"m={m} leading={w} loss={loss} upper={upper} subleading={sub}")
    print("Combined subleading term on 11 and 12 rows", combined)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--build", type=Path, metavar="DIR")
    mode.add_argument("--collect", type=Path, metavar="DIR")
    args = parser.parse_args()
    if args.build:
        build(args.build.resolve())
    elif args.collect:
        collect(args.collect.resolve())
    else:
        check()
