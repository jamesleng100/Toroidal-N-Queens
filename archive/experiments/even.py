#!/usr/bin/env python3
"""Evaluate L_{2h}(K) by the closed diagrams in proofs/even.md.

python3 experiments/even.py experiments/cubic.csv 10
The input table is produced by even_cubic.py. No external libraries required.
"""
from collections import Counter
from csv import DictReader
from functools import cache
from itertools import chain, combinations, combinations_with_replacement
from math import factorial, prod
import sys


def connected(labels, edges, skip=-1):
    component = list(range(labels))
    for j,(a,b) in enumerate(edges):
        if j != skip and component[a] != component[b]:
            x,y = component[a],component[b]
            component = [x if z==y else z for z in component]
    return all(x == component[0] for x in component)


@cache
def block(pairs,singles):
    """Signed counts, indexed by the set of pair legs that are bridges."""
    n = 2*pairs+singles
    out = Counter()
    parts = [0]*n
    sizes = [0]*n

    def visit(i,k,w):
        if i == n:
            if k > pairs+1:
                return
            edges = tuple(zip(parts[0:2*pairs:2],parts[1:2*pairs:2]))
            if connected(k,edges):
                bridges = sum(1<<j for j in range(pairs) if not connected(k,edges,j))
                out[bridges] += w
            return
        for a in range(k+1):
            parts[i] = a
            sizes[a] += 1
            visit(i+1, max(k,a+1), w*(1 if a == k else 1-sizes[a]))
            sizes[a] -= 1
    visit(0,0,1)
    return tuple((bits,w) for bits,w in sorted(out.items()) if w)


@cache
def trees(k):
    """All hypertrees of nontrivial joins on k ordered pieces, exactly once."""
    members = range(k)
    subsets = list(chain.from_iterable(combinations(members,d) for d in range(2,k+1)))
    out = []
    for a in range(k):
        for tree in combinations(subsets,a):
            if sum(map(len,tree)) != k-1+a:
                continue
            edges = [(e[0],y) for e in tree for y in e[1:]]
            if connected(k,edges):
                out.append(tree)
    return out


@cache
def transformed_weights(legs, singles, twos):
    """Convert bridge masks to piece indices. Only size-two pieces allow them."""
    allowed = sum(1<<j for j,v in enumerate(legs) if (twos>>v)&1)
    return tuple((sum(1<<v for j,v in enumerate(legs) if (b>>j)&1),w)
                 for b,w in block(len(legs),singles) if b & ~allowed == 0)


@cache
def evaluate(pieces):
    """All ways of joining distinct specified pieces of the given types."""
    k = len(pieces)
    twos = sum(1<<j for j,(m,_) in enumerate(pieces) if m==2)
    # Number of still free legs at each piece, by color and pair/singleton.
    counts = [[[a,m-2*a] for a in e] for m,e in pieces]

    @cache
    def finish(mask, degrees, pairs_left):
        # An unused simple-piece pair contributes -1. On each two-vertex
        # piece with t free legs the polynomial is (-1)^t (1 - t*x) modulo x^2.
        return (-1)**pairs_left * prod((degrees[i]-3) for i in range(k)
                                      if ((twos & ~mask)>>i)&1)

    def grow(i, mask, pairs_left):
        if i == len(tree):
            return finish(mask,degrees,pairs_left)
        edge = tree[i]
        total = 0
        for color in range(4):
            def take(j,legs):
                if j==len(edge):
                    return sum(w*grow(i+1,mask|bridges,pairs_left-len(legs))
                               for bridges,w in transformed_weights(
                                   legs,len(edge)-len(legs),twos)
                               if not (mask&bridges))
                v = edge[j]
                avail = counts[v][color]
                result = 0
                for q in (0,1):
                    ways = avail[q]
                    if ways:
                        avail[q] -= 1
                        result += ways*take(j+1,legs if q else legs+(v,))
                        avail[q] += 1
                return result
            total += take(0,())
        return total

    pairs = sum(sum(e) for _,e in pieces)
    value = 0
    for tree in trees(k):
        degrees = tuple(sum(v in edge for edge in tree) for v in range(k))
        value += grow(0,0,pairs)
    return value



def input_table(path, maximum):
    table = {}
    with open(path,newline='') as file:
        for row in DictReader(file):
            m = int(row['m'])
            if m>maximum:
                continue
            p = int(row['characteristic'])
            counts = table.setdefault(p, {(2,(1,1,1,1)):1})
            key = m, tuple(int(row[f'e{i}']) for i in range(1,5))
            assert key not in counts
            counts[key] = int(row['labelled'])
    for counts in table.values():
        assert {m for m,_ in counts}==set(range(2,maximum+1,2))
    return table


def compute(counts,m):
    types = sorted(counts)
    by_size = Counter()

    def visit(index, remaining, pieces):
        if remaining == 0:
            multiplicities = Counter(pieces)
            denominator = (prod(factorial(k) for k,_ in pieces)
                            * prod(factorial(q) for q in multiplicities.values()))
            assert factorial(m)%denominator == 0
            labelled = factorial(m)//denominator * prod(counts[t] for t in pieces)
            by_size[tuple(k for k,_ in pieces)] += labelled*evaluate(pieces)
            return
        for j in range(index,len(types)):
            size,_ = types[j]
            if size>remaining:
                break
            visit(j,remaining-size,pieces+(types[j],))
    visit(0,m,())
    return by_size


def main(path,maximum):
    assert block(1,0)==((0,-1),(1,1))
    assert block(0,1)==((0,1),)
    table = input_table(path,maximum)
    for m in range(2,maximum+1,2):
        print(f"m = {m}")
        for characteristic,counts in table.items():
            values = compute(counts,m)
            if characteristic==0:
                for key,x in sorted(values.items()):
                    print(f"   {key} gives {x}")
            result = sum(values.values())
            print(f"  L_{m} in characteristic {characteristic} = {result}")
            if m<=6:
                assert result == {2:-3,4:-408,6:-269760}[m]
            if m==8 and not characteristic:
                assert result == -439387200
        print(flush=True)


if __name__ == "__main__":
    main(sys.argv[1],int(sys.argv[2]))

