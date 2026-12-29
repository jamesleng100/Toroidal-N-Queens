#!/usr/bin/env python3
"""Enumerate the simple pieces in proofs/even.md by breadth-first labelling.

python3 experiments/even_cubic.py 10 > experiments/cubic.csv
Standard library only. Field 0 is characteristic zero. Columns e1,...,e4
record the numbers of edges in the four direction classes, in that order.
"""
from collections import Counter
from functools import cache
from itertools import combinations, permutations
from math import factorial, gcd
import sys

COLORS = tuple(range(4))
DIR = ((1,0), (0,1), (1,1), (1,-1))


def bfs_graphs(m):
    """All simple connected cubic graphs in at least one BFS labelling."""
    nbr = [set() for _ in range(m)]

    def visit(i, known):
        if i == m:
            yield tuple(tuple(sorted(row)) for row in nbr)
            return
        if i == known:
            return  # no more vertices reachable from the root
        need = 3-len(nbr[i])
        available = [j for j in range(i+1, known) if len(nbr[j])<3]
        for a in range(max(0,need-len(available)), min(m-known,need)+1):
            # a neighbors of i are new, assigned the next a indices
            for subset in combinations(available, need-a):
                new = subset + tuple(range(known, known+a))
                for j in new:
                    nbr[i].add(j)
                    nbr[j].add(i)
                yield from visit(i+1, known+a)
                for j in new:
                    nbr[i].remove(j)
                    nbr[j].remove(i)
    yield from visit(0,1)


def relabels(graph):
    """All permutations relabelling graph in a BFS order, with repetitions."""
    m = len(graph)

    def extend(order, i):
        if i == m:
            inv = {v:j for j,v in enumerate(order)}
            yield tuple(tuple(sorted(inv[v] for v in graph[u])) for u in order)
            return
        new = tuple(v for v in graph[order[i]] if v not in order)
        for p in permutations(new):
            yield from extend(order+p, i+1)
    for v in range(m):
        yield from extend((v,), 0)


def strong(graph):
    """Test all cuts, keeping vertex 0 outside to remove complementation."""
    m = len(graph)
    nbr = [sum(1<<v for v in row) for row in graph]
    for mask in range(2, 1<<m, 2):
        if sum((a & ~mask).bit_count() for i,a in enumerate(nbr)
               if (mask>>i)&1) < 3:
            return False
    return True


def representatives(m):
    done = set()
    for graph in bfs_graphs(m):
        if graph in done:
            continue
        relabel = Counter(relabels(graph))
        # Restricting to BFS labellings does not alter the multiplicity
        # of a given array, which is exactly the automorphism group order.
        assert len(set(relabel.values())) == 1 and graph in relabel
        done.update(relabel)
        if strong(graph):
            aut = relabel[graph]
            assert factorial(m)%aut == 0
            yield graph, factorial(m)//aut


def det(i,j):
    (x,y),(a,b) = DIR[i],DIR[j]
    return x*b-y*a


@cache
def local(previous):
    choices = []
    if len(set(previous)) < len(previous):
        return choices
    for tail in permutations([c for c in COLORS if c not in previous],3-len(previous)):
        i,j,k = previous+tail
        choices.append((tail, (det(j,k),det(k,i),det(i,j))))
    return choices


def color(graph, fields):
    """Color edges from earlier endpoint, propagating integral currents.

    The first vertex is scaled by 2**m. A tree edge divides by at most 2, so
    the current is always integral. A non-tree edge gives an exact equality
    in characteristic zero and a divisibility test otherwise.
    """
    m = len(graph)
    end_color = [[None]*m for _ in range(m)]
    currents = [[None]*m for _ in range(m)]
    earlier = [tuple(j for j in row if j<i) for i,row in enumerate(graph)]
    later = [tuple(j for j in row if j>i) for i,row in enumerate(graph)]
    freq = [0]*4
    result = Counter()

    def extend(i, discrepancy):
        if i == m:
            key = tuple(freq)
            for p in fields:
                if not discrepancy or (p and discrepancy%p == 0):
                    result[p,key] += 1
            return
        back = earlier[i]
        b = len(back)
        prev = tuple(end_color[j][i] for j in back)
        for tail, relation in local(prev):
            if i == 0:
                scale = 1<<m
            else:
                a = -currents[back[0]][i]
                assert a%relation[0]==0
                scale = a//relation[0]
            disc = discrepancy
            for k in range(1,b):
                disc = gcd(disc,currents[back[k]][i]+scale*relation[k])
            if disc and not any(p and disc%p==0 for p in fields):
                continue
            for k,j in enumerate(later[i]):
                c = tail[k]
                end_color[i][j] = c
                currents[i][j] = relation[b+k]*scale
                freq[c] += 1
            extend(i+1,disc)
            for c in tail:
                freq[c] -= 1
    extend(0,0)
    return result


def catalog(m, fields):
    stats = Counter()
    count = 0
    for graph, weight in representatives(m):
        count += 1
        for key, value in color(graph,fields).items():
            stats[key] += weight*value
    print(f"order {m}, {count} unlabelled graphs", file=sys.stderr)
    for p in fields:
        total = sum(n for (q,_),n in stats.items() if q==p)
        assert total>=sum(n for (q,_),n in stats.items() if q==0)
        print(f"  characteristic {p}, {total} labelled colorings",file=sys.stderr)
    for (p,e),n in sorted(stats.items()):
        i,j,k,l = e
        assert i+j+k+l == 3*m//2
        assert n == stats[p,(j,i,k,l)] == stats[p,(i,j,l,k)] == stats[p,(k,l,i,j)]
        print(m,p,*e,n,sep=',')
    sys.stdout.flush()


if __name__ == "__main__":
    fields = (0,5,7,11,13,17)
    print('m,characteristic,e1,e2,e3,e4,labelled')
    for size in range(4,int(sys.argv[1])+1,2):
        catalog(size,fields)

