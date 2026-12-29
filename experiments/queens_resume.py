#!/usr/bin/env python3
"""Compute T(n) by disjoint orbits of the second point and checkpoint each branch.

Usage after compiling queens_shard.cpp:
    python3 queens_resume.py /tmp/qs 25 /tmp/branches25.csv
Repeat this command with the same CSV to continue an interrupted calculation.
"""
import csv
from math import gcd
from pathlib import Path
from subprocess import check_output
from sys import argv

HEADER = ["n", "y1", "y2", "orbit", "completions", "nodes"]


def orbit(n, a):
    out = set()
    for x, y in [(1, a), (a, 1), (1+a, 1-a), (1-a, 1+a)]:
        if gcd(x, n) == 1:
            j = (pow(x, -1, n)*y) % n
            out.update((j, n-j))
    return out


def branches(n):
    assert 5 <= n <= 31 and gcd(n, 6) == 1
    used = set()
    work = {}
    for a in range(2, n-1):
        if a in used:
            continue
        group = orbit(n, a)
        assert all(orbit(n, j) == group for j in group)
        used |= group
        for b in range(n):
            if b in {0, 2, n-2, a-1, a, a+1}:
                continue
            work[(n, a, b)] = len(group)
    assert used == set(range(2, n-1))
    return work


def run(binary, n, path):
    work = branches(n)
    done = {}
    if path.exists():
        with path.open(newline="") as f:
            reader = csv.reader(f)
            assert next(reader) == HEADER
            for row in reader:
                order, a, b, size, count, nodes = map(int, row)
                key = (order, a, b)
                assert key not in done and work[key] == size and 0 <= count <= nodes
                done[key] = (count, nodes)
    else:
        with path.open("x") as f:
            print(*HEADER, sep=",", file=f)
    for key, size in work.items():
        if key in done:
            continue
        s = check_output([binary, *map(str, key)], text=True)
        count, nodes = map(int, s.strip().split(","))
        assert 0 <= count <= nodes
        with path.open("a") as f:
            print(*key, size, count, nodes, sep=",", file=f, flush=True)
        done[key] = (count, nodes)
        print(f"Completed {len(done)} of {len(work)} branches", key, count, nodes, flush=True)
    assert done.keys() == work.keys()
    total = n*sum(work[k]*done[k][0] for k in work)
    nodes = sum(pair[1] for pair in done.values())
    print("n,T,nodes")
    print(n, total, nodes, sep=",")
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python with assertions enabled")
    run(argv[1], int(argv[2]), Path(argv[3]))
