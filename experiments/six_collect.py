#!/usr/bin/env python3
"""Check and combine per-closure output from six_resume.py.

No hard-coded order of isomorphism classes. Record indices refer to the
stable order by stress dimension in each single generator run.
"""
from collections import defaultdict, Counter
import csv
from pathlib import Path
from sys import argv

CLUSTERS = ((5, 2, 2), (6, 3), (5, 4), (7, 2), (3, 3, 3), (4, 3, 2),
            (4, 4, 2), (4, 3, 3), (5, 3, 2), (6, 2, 2), (3, 2, 2, 2),
            (3, 3, 2, 2), (4, 2, 2, 2), (2, 2, 2, 2, 2))
PRIMES = (5, 7, 11, 13, 17, 19)
HERE = Path(__file__).parent


def catalogue(path, m):
    for line in path.open():
        n, d, size, *blocks = map(int, line.split())
        assert n == m and len(blocks) == 4*n and d % 2 == n % 2
        assert size > 0 and 0 <= d <= 14 - n
        e = 4*n - sum(b & -b == 1 << (i % n) for i, b in enumerate(blocks))
        dim = e - (3*n + d - 2)//2
        collinear = ()
        if dim >= 10 and (1 << n)-1 in blocks:
            other = [tuple(blocks[j:j+n]) for j in range(0, 4*n, n)
                     if blocks[j] != (1 << n)-1]
            assert len(other) == 3 and len(set(other)) == 1
            collinear = tuple(sorted(Counter(other[0]).values(), reverse=True))
        yield dim, d, size, collinear


def read_generic(folder, m, pieces=None):
    meta = sorted(catalogue(folder / f"n{m}.txt", m), key=lambda x: x[0])
    partials = {}
    if pieces is None:
        pieces = (folder / f"n{m}.low", folder / f"n{m}.high")
    for path in pieces:
        for row in Path(path).read_text().splitlines():
            i, d, dim, a, b, c = map(int, row.split())
            assert 0 <= i < len(meta) and (dim, d) == meta[i][:2]
            assert (not b or d <= 12-m) and (not c or d <= 10-m)
            assert partials.setdefault(i, (a, b, c)) == (a, b, c), (path, i)
    out = defaultdict(lambda: [0, 0, 0, 0])
    tested = set()
    for i, (dim, d, size, shape) in enumerate(meta):
        if shape:
            assert shape in CLUSTERS and shape not in tested
            value = int((folder / ('c' + ''.join(map(str, shape)))).read_text()) * size
            if d == 14-m:
                partials.setdefault(i, (value, 0, 0))
            assert value == partials[i][0], (shape, value, partials[i])
            tested.add(shape)
        a, b, c = partials.pop(i)
        v = out[d, dim]
        for j, x in enumerate((1, a, b, c)):
            v[j] += x
    assert not partials and tested == {s for s in CLUSTERS if sum(s) == m}
    return out


def read_elementary(folder, m, prime):
    result = [0, 0, 0, 0]
    path = folder / f"p{prime}-{m}.eval"
    for j, line in enumerate(path.open()):
        i, d, total, loss = map(int, line.split())
        assert j == i and d in (m % 2, m % 2 + 2)
        result[d//2] += 1
        if d < 2:
            result[2] += total
            result[3] -= loss
        else:
            assert loss == 0
            result[3] += total
    assert sum(result[:2]) == sum(1 for _ in (folder / f"p{prime}-{m}.txt").open())
    return result


def aggregate(rows):
    out = [0, 0, 0]
    for (d, dim), (count, a, b, c) in rows.items():
        for i, x in enumerate((a, b, c)):
            if x:
                out[d//2 + i] += x
    return out


def main(folder):
    with (HERE / 'sub10.csv').open() as f:
        prior = {int(r['m']): [int(r[x]) for x in ('leading', 'subleading')]
                 for r in csv.DictReader(f)}
    generic, fields = [], []
    for m in (9, 10):
        rows = read_generic(folder, m)
        for (d, dim), values in sorted(rows.items()):
            generic.append([m, d, dim, *values])
        a, b, c = aggregate(rows)
        print('generic', m, a, b, c)
        assert [a, b] == prior[m]
        for p in PRIMES:
            q, s, L, U = read_elementary(folder, m, p)
            fields.append([m, p, q, s, L, U])
            print('elementary', m, p, 'delta', L-a, U-b)
    for fn, names, data in [
        ('six.csv', 'm,excess,dim,closures,constant,linear,quadratic', generic),
        ('six_fields.csv', 'm,p,first_count,second_count,leading,subleading', fields),
    ]:
        with (folder / fn).open('w') as f:
            w = csv.writer(f, lineterminator='\n')
            w.writerow(names.split(','))
            w.writerows(data)


if __name__ == "__main__":
    main(Path(argv[1]))
