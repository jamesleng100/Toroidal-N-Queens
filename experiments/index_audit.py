"""Read index_audit.cpp's CSV on stdin. Check even.out and cubic.csv.

    /tmp/tq-index-audit 12 | python3 experiments/index_audit.py
"""
from ast import literal_eval
from collections import Counter
from csv import DictReader, reader
from fractions import Fraction
from math import factorial
from pathlib import Path
import re
import sys


def evaluate(m, counts):
    # Multinomial expansion of (2) in notes/referee_index.md. The keys
    # are the increasing sequences of piece sizes in experiments/even.out.
    def visit(left, pieces, coefficient):
        if left == 0:
            value = (-coefficient * factorial(m-1) * factorial(4*m)
                     / factorial(4*m+1-len(pieces)))
            assert value.denominator == 1
            yield pieces, value.numerator
            return
        for size in range(pieces[-1] if pieces else 2, left+1, 2):
            q = -3 if size == 2 else (-1)**(size//2)*counts[size]
            factor = Fraction(-q, factorial(size-1)*(pieces.count(size)+1))
            yield from visit(left-size, pieces+(size,), coefficient*factor)

    return dict(visit(m, (), Fraction(1)))


def main():
    root = Path(__file__).parent
    simple = {(int(m),int(p)): int(q) for m,p,q in reader(sys.stdin)}
    limit = max(m for m,p in simple)
    fields = {p for m,p in simple}
    assert limit >= 10
    counts = Counter()
    with (root/"cubic.csv").open() as source:
        for row in DictReader(source):
            m, p = int(row["m"]), int(row["characteristic"])
            counts[m,p] += int(row["labelled"])
            fields.add(p)
    for (m,p), value in counts.items():
        if m <= limit:
            assert simple.get((m,p),simple[m,0]) == value

    known = {}
    values = {}
    for line in (root/"even.out").read_text().splitlines():
        if line.startswith("m = "):
            m = int(line.split()[-1])
            known[m] = {}
        if " gives " in line:
            shape, value = line.strip().split(" gives ")
            known[m][literal_eval(shape)] = int(value)
        match = re.fullmatch(r"  L_(\d+) in characteristic (\d+) = (-?\d+)",line)
        if match:
            m, p, v = map(int,match.groups())
            values[m,p] = v
            fields.add(p)

    print("rows,characteristic,simple,leading,difference")
    for m in range(2, limit+1, 2):
        for p in sorted(fields):
            data = {i: simple.get((i,p),simple[i,0]) for i in range(4,m+1,2)}
            by_shape = evaluate(m,data)
            result = sum(by_shape.values())
            if p == 0:
                generic = result
                if m in known:
                    assert by_shape == known[m]
            if (m,p) in values:
                assert result == values.pop((m,p))
            if not p or result != generic:
                print(m,p,data.get(m,0),result,result-generic,sep=",")
    assert not values


if __name__ == "__main__":
    main()
