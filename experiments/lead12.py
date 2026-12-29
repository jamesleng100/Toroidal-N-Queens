#!/usr/bin/env python3
"""Sum leading connected terms by a tree of closed pieces, through twelve rows.

Generate the input with experiments/lead12.cpp. See notes/lead12.md.
This program needs only the Python standard library.
"""
from collections import Counter, defaultdict
from csv import DictReader
from fractions import Fraction as Q
from functools import cache
from math import factorial
from pathlib import Path
import re
import sys

# Powers of y=x^2. An attachment always uses at least two rows.
D = 5
ZERO = (Q(0),)*(D+1)
ONE = (Q(1),) + ZERO[1:]


def plus(*args):
    return tuple(sum(column) for column in zip(*args))


def scale(a, factor, shift=0):
    return ZERO[:shift] + tuple(x*factor for x in a[:D+1-shift])


def mul(a, b):
    return tuple(sum(a[i]*b[j-i] for i in range(j+1)) for j in range(D+1))


@cache
def power(a, k):
    if k == 0:
        return ONE
    return mul(power(a,k-1),a)


def reciprocal(a):
    assert a[0] == 1
    out = [Q(1)]
    for j in range(1,D+1):
        out.append(-sum(a[i]*out[j-i] for i in range(1,j+1)))
    return tuple(out)


@cache
def graphs(k):
    """Connected multigraphs on parts of the 2k endpoints of labelled edges.

    Return signed weights grouped by vertex degrees and the bridge cuts.
    Vertex names are assigned in order of first appearance.
    """
    which = [0]*(2*k)
    degrees = [0]*(k+1)
    answer = Counter()

    def visit(pos, q, weight):
        if pos == 2*k:
            edges = tuple(zip(which[::2], which[1::2]))
            full = (1<<q)-1

            def reach(exclude):
                seen = 1
                old = 0
                while old != seen:
                    old = seen
                    for j, (a,b) in enumerate(edges):
                        if j == exclude:
                            continue
                        pair = (1<<a)|(1<<b)
                        if seen & pair:
                            seen |= pair
                return seen

            if reach(-1) == full:
                cuts = tuple(sorted(m for j in range(k) if (m:=reach(j)) != full))
                answer[tuple(degrees[:q]),cuts] += weight
            return
        for v in range(min(k+1,q+1)):
            which[pos] = v
            factor = -degrees[v] if v < q else 1
            degrees[v] += 1
            visit(pos+1,max(q,v+1),weight*factor)
            degrees[v] -= 1

    assert k > 0
    visit(0,0,1)
    return answer


@cache
def block(pattern, k):
    """One connected part of the parent leg with k pair children.

    pattern[mask] says whether the corresponding parent currents sum
    identically to zero. A bridge then forces zero precisely when this
    holds on one side of its cut.
    """
    a = len(pattern).bit_length()-1
    assert len(pattern) == 1<<a and pattern[0] == pattern[-1] == '1'
    if k == 0:
        return ((0,(-1)**(a-1)*factorial(a-1)),)
    total = Counter()
    for (degrees,cuts), weight in graphs(k).items():
        if not cuts or a == 1:
            for j in range(a):
                weight *= -(2*k+j)
            total[len(cuts)] += weight
            continue
        slots = [0]*len(degrees)
        sizes = list(degrees)

        def insert(i,w):
            if i == a:
                zeros = 0
                for cut in cuts:
                    mask = 0
                    for v,x in enumerate(slots):
                        if (cut>>v)&1:
                            mask |= x
                    zeros += pattern[mask] == '1'
                total[zeros] += w
                return
            for v in range(len(slots)):
                factor = -sizes[v]
                slots[v] |= 1<<i
                sizes[v] += 1
                insert(i+1,w*factor)
                sizes[v] -= 1
                slots[v] ^= 1<<i
        insert(0,weight)
    return tuple(sorted(total.items()))


def kernel(pattern, incoming, degree=D):
    """Allow a forest of children at a specified refined parent part."""
    single, live, zero = incoming
    a = len(pattern).bit_length()-1
    inv = reciprocal(plus(ONE,single))
    live, zero = mul(live,power(inv,2)), mul(zero,power(inv,2))
    terms = []
    for k in range(degree+1):
        for z,w in block(pattern,k):
            p = mul(power(live,k-z),power(zero,z))
            terms.append(scale(p,Q(w,factorial(k))))
    return mul(power(inv,a),plus(*terms))


def descendants(even, incoming):
    """Series for a child with a specified incoming color."""
    one = kernel('11', incoming)
    two = kernel('1001',incoming)

    def legs(a,b):
        return mul(power(one,a),power(two,b))

    zero = scale(legs(0,3),Q(1,2),1)
    live = plus(zero,scale(legs(2,2),Q(3,2),1))
    single = ZERO
    for m,w in even.items():
        if m == 2 or m//2>D:
            continue
        f = Q(w,factorial(m))
        single = plus(single,scale(legs(m-1,3*m//2),f*Q(m,4),m//2))
        live = plus(live,scale(legs(m,3*m//2-1),f*Q(3*m,8),m//2))
    return single,live,zero


def compressed(even, odd, top, verbose=True):
    """Second evaluation by cancelling the unmarked pair edges.

    Here z records individual rows. The coefficient of z^m in L for even
    m>0 is minus the leading C_m divided by (m-1)!.
    """
    atoms = Counter({m: (-3 if m == 2 else w*(-1)**(3*m//2))
                     for m,w in even.items()})
    for m,pattern,w in odd:
        if pattern != 'total':
            for a in pattern.split('/'):
                size = len(a).bit_length()-1
                # No proper nonempty subsum vanishes identically.
                assert a == '1'+'0'*((1<<size)-2)+'1'
                w *= (-1)**(size-1)*factorial(size-1)
        atoms[m] += w

    L = [Q(1)] + [Q(0)]*top
    answer = Counter()
    for n in range(2,top+1):
        # Compute [z^(n-m)] L^(4m) from the already available L coefficients.
        def coeff(m):
            d = n-m
            if d == 0:
                return 1
            # Polynomial powers by direct truncated multiplication.
            p = [Q(1)] + [Q(0)]*d
            for _ in range(4*m):
                p = [sum(p[j]*L[k-j] for j in range(k+1)) for k in range(d+1)]
            return p[d]

        if n%2 == 0:
            L[n] = -sum(Q(atoms[m],factorial(m-1))*coeff(m) for m in range(2,n+1,2))
            answer[n] = -L[n]*factorial(n-1)
        else:
            answer[n] = sum(Q(atoms[m],factorial(m))*coeff(m)*factorial(n)
                            for m in range(3,n+1,2))
        if verbose:
            print(f"m={n} atom weight={atoms[n]} recurrence={answer[n]}")
    return answer


def evaluate(rows, field=0):
    even, odd = {}, []
    for row in rows:
        m, pattern, w = int(row['m']), row['pattern'], int(row['coefficient'])
        if pattern == 'even':
            assert m%2 == 0 and m not in even
            even[m] = w
        else:
            assert m%2 == 1
            odd.append((m,pattern,w))
    assert even[2] == 1
    top = max(max(even),max((m for m,_,_ in odd),default=0))
    assert set(even) == set(range(2,top+1,2))
    assert {m for m,_,_ in odd} == set(range(3,top+1,2))

    recurrence = compressed(even, odd, top, verbose=not field)
    incoming = ZERO,ZERO,ZERO
    for _ in range(D):
        incoming = descendants(even,incoming)
    assert incoming == descendants(even,incoming)
    one, two = kernel('11',incoming), kernel('1001',incoming)
    if not field:
        print("K1", *one)
        print("K2", *two)
        print("K3", *kernel('10000001',incoming,4)[:5])

    result = Counter()
    for m,w in even.items():
        if m == 2:
            f = plus(power(two,4),scale(mul(power(two,3),power(one,2)),4))
        else:
            f = mul(power(one,m),power(two,3*m//2))
        for n in range(m,top+1,2):
            result[n] += f[(n-m)//2]*w*Q(m*factorial(n),n*factorial(m))

    @cache
    def part(pattern):
        return kernel(pattern,incoming,4)
    for m,pattern,w in odd:
        f = ONE
        if pattern == 'total':
            assert m == 11
        else:
            assert sum(len(a).bit_length()-1 for a in pattern.split('/')) == 4*m
            for a in pattern.split('/'):
                f = mul(f,part(a))
        for n in range(m,top+1,2):
            result[n] += f[(n-m)//2]*w*Q(factorial(n),factorial(m))
    assert result == recurrence, (result, recurrence)
    known = {2:-3,3:48,4:-408,5:31680,6:-269760,7:50888880,
             8:-439387200,9:154115619840,10:-1343579892480}
    if field:
        known = {n:v for n,v in known.items() if n<9}
        if field==5:
            known.update({5:31920,7:51090480,8:-439225920})
    for n in sorted(result):
        val = result[n]
        if not field:
            print(f"m={n} leading={val} divided by m! gives {val/factorial(n)}")
        assert val.denominator == 1
        if n in known:
            assert val == known[n], (n,val,known[n])
    if top==12:
        print("Combined contribution to order five",
              result[11]/factorial(11)+result[12]/factorial(12))
    return result


def read_table(path):
    with open(path) as file:
        return list(DictReader(file))


def fields(generic, rows):
    by_field = defaultdict(list)
    for row in rows:
        by_field[int(row['p'])].append(row)
    assert set(by_field)=={5,7,11,13}
    data=Path(__file__).with_name('even.out').read_text()
    pattern=r"L_(\d+) in characteristic (\d+) = (-?\d+)"
    checks={(int(n),int(p)):int(x) for n,p,x in re.findall(pattern,data)}
    for p in sorted(by_field):
        ans=evaluate(by_field[p],p)
        for n in range(2,11,2):
            assert ans[n]==checks[n,p]
        a,b=ans[9]-generic[9],ans[10]-generic[10]
        print(f"p={p} L9={ans[9]} L10={ans[10]} shifts={a},{b}")


if __name__ == '__main__':
    if len(sys.argv)>2:
        raise SystemExit("Use lead12.py [input.csv | --fields]")
    source = Path(__file__).with_suffix('.csv')
    extra = sys.argv[1:] == ['--fields']
    if len(sys.argv)>1 and not extra:
        source = Path(sys.argv[1])
    generic = evaluate(read_table(source))
    if extra:
        fields(generic,read_table(source.with_name('lead12-fields.csv')))
