#!/usr/bin/env python3
"""Run partial_polynomials.cpp in separate resumable pieces.

    python3 partial_resume.py /tmp/tq-poly /tmp/new-work 8 14 32 > /tmp/table.csv

Keep a separate directory for each binary. Each intermediate file is installed
atomically when its process completes, and validated before merging.
"""
from collections import Counter
import csv
from pathlib import Path
from subprocess import run
import sys

HEADER = ["k", "rank", "coefficient", "gcd_factors"]


def collect(binary, root, maximum, degree, parts):
    assert 1 <= maximum <= 8 and 0 <= degree <= 16 and parts >= 1
    folder = root / f"k{maximum}-d{degree}-n{parts}"
    folder.mkdir(parents=True, exist_ok=True)
    data = Counter()
    for k in range(maximum+1):
        n = parts if k == maximum else 1
        for part in range(n):
            path = folder / f"partial-{k}-{part}.csv"
            if not path.exists():
                temp = path.with_suffix(".tmp")
                with temp.open("wb") as f:
                    run([binary, str(k), str(degree), str(part), str(n)],
                        stdout=f,check=True)
                temp.replace(path)
            seen = set()
            with path.open(newline="") as f:
                rows = csv.reader(f)
                assert next(rows) == HEADER
                for j, r, c, factors in rows:
                    assert int(j) == k
                    key = (k, int(r), factors)
                    assert key not in seen
                    seen.add(key)
                    data[key] += int(c)
            assert all((k,r,"1") in seen for r in range(min(degree,max(0,2*k-2))+1))
            print(f"Finished k={k}, part {part+1} of {n}",file=sys.stderr)
        assert data[k,0,"1"] == 1
    print(*HEADER,sep=",")
    for (k,r,factors), c in sorted(data.items(),
          key=lambda item:(item[0][0],tuple(map(int,item[0][2].split("*"))),item[0][1])):
        if factors == "1" or c != 0:
            print(k,r,c,factors,sep=",")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    collect(sys.argv[1], Path(sys.argv[2]), *map(int,sys.argv[3:6]))
