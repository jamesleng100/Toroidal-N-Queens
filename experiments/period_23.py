"""Read period_cut.cpp output to bound the first 23 and 25 contributions at t=1."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product, permutations
from math import factorial, prod
import sys


def canonical(rows):
    """Minimize block sizes and first appearances. Count minimizing paths."""
    n = len(rows)
    sizes = [Counter(col) for col in zip(*rows)]
    profile = [tuple(sizes[c][x] for c,x in enumerate(r)) for r in rows]
    seen = [{} for c in range(4)]
    best = None
    multiplicity = 0

    def visit(ids, history):
        nonlocal best, multiplicity
        if not ids:
            if best is None or history < best:
                best, multiplicity = history, 0
            if history == best:
                multiplicity += 1
            return
        def key(i):
            return profile[i]+tuple(seen[c].get(x,0) for c,x in enumerate(rows[i]))
        least = min(map(key,ids))
        suffix = history+(least,)
        if best and best[:len(suffix)] < suffix:
            return
        for i in ids:
            if key(i) != least:
                continue
            new = [(c,x) for c,x in enumerate(rows[i]) if x not in seen[c]]
            for c,x in new:
                seen[c][x] = len(suffix)
            visit(ids-{i},suffix)
            for c,x in new:
                del seen[c][x]
    visit(set(range(n)),())
    return best, multiplicity


def weight(rows):
    return prod(factorial(a-1) for col in zip(*rows)
                for a in Counter(col).values())


def equations(rows):
    n = len(rows)
    for c,(dx,dy) in enumerate(((1,0),(1,1),(1,-1),(0,1))):
        col = [r[c] for r in rows]
        for i,x in enumerate(col):
            j = col.index(x)
            if i != j:
                a = [0]*(2*n)
                a[2*i:2*i+2] = dx,dy
                a[2*j:2*j+2] = -dx,-dy
                yield a


def carries(rows, divisor):
    """The comparison rows are independent over Q by construction.

    Work over the local ring modulo divisor. All candidate minors here
    have order prime to 6 at most 51. For 25 a drop by two mod 5 can
    therefore only give two elementary factors of order 5.
    """
    elementary = divisor == -25
    divisor = abs(divisor)
    prime = 5 if divisor == 25 else divisor
    basis = {}
    matrix = list(equations(rows))
    assert len(matrix)==len(rows)+7
    leftovers = []
    for a in matrix:
        for i in range(len(a)):
            if i in basis and a[i]%divisor:
                a = [(x-a[i]*y)%divisor for x,y in zip(a,basis[i])]
        pivot = next((i for i,x in enumerate(a) if x%prime),None)
        if pivot is None:
            leftovers.append(a)
        else:
            inverse = pow(a[pivot],-1,divisor)
            a = [x*inverse%divisor for x in a]
            for i,h in basis.items():
                if h[pivot]:
                    basis[i] = [(x-h[pivot]*y)%divisor for x,y in zip(h,a)]
            basis[pivot]=a
    if elementary:
        return len(leftovers)==2
    if len(leftovers)!=1:
        return False
    a = leftovers[0]
    for i,h in basis.items():
        if a[i]%divisor:
            a = [(x-a[i]*y)%divisor for x,y in zip(a,h)]
    return all(x%divisor==0 for x in a)


def splits(rows):
    """All inverse contractions with at least three colors per vertex."""
    for i,row in enumerate(rows):
        for col in range(4):
            spread = [(j,c) for j,r in enumerate(rows)
                      for c,x in enumerate(row) if i!=j and col!=c and r[c]==x]
            if len(spread)<4:
                continue
            for decision in product((0,1), repeat=len(spread)-1):
                newrow = list(row)
                updated = [list(r) for r in rows]
                for c in range(4):
                    if c != col:
                        newrow[c] = -1
                for (j,c),v in zip(spread,(0,)+decision):
                    if v:
                        updated[j][c] = -1
                updated.append(newrow)
                def valid(k):
                    return sum(any(j!=k and r[c]==x for j,r in enumerate(updated))
                               for c,x in enumerate(updated[k]))>=3
                if valid(i) and valid(len(rows)):
                    yield tuple(map(tuple,updated))


def contract(rows,i,j):
    combine = [dict([(rows[j][c],rows[i][c])]) for c in range(4)]
    return tuple(tuple(combine[c].get(y,y) for c,y in enumerate(r))
                 for k,r in enumerate(rows) if k!=j)


def attach(left, right, shared):
    return left+tuple(tuple(x if c==3 and x<shared else 10+x
                            for c,x in enumerate(row)) for row in right)


def load(file,divisor):
    pairs = []
    raw = defaultdict(list)
    for line in file:
        w = line.split()
        if w[0]=='pair' and int(w[1])==abs(divisor):
            pairs.append(tuple(map(int,w[2:])))
        elif w[0]=='part':
            raw[int(w[1])].append(tuple(tuple(map(int,s)) for s in w[2:]))
    assert pairs and all(raw[a] and raw[b] for _,a,b in pairs)
    return pairs,raw

def color_symmetries(rows):
    for p in permutations(range(4)):
        if p[0]+p[3] == 3:
            yield tuple(tuple(row[c] for c in p) for row in rows)


def run(file,divisor):
    print("Divisor",divisor)
    pairs,raw = load(file,divisor)
    phi = {-25:1,25:20,23:22}[divisor]
    print("Opposite profiles",len(pairs))
    nine = {}
    ten = {}
    eleven = {}
    joined = 0
    for b,i,j in pairs:
        for left in raw[i]:
            for right in raw[j]:
                joined += 1
                rows = attach(left,right,b)
                key,aut = canonical(rows)
                if key in ten:
                    continue
                if not carries(rows,divisor):
                    continue
                ten[key] = Fraction(weight(rows),aut)
                if divisor<0:
                    assert b==1
                    continue
                for h in range(len(left)):
                    for v in range(len(left),10):
                        if rows[h][3]==rows[v][3]:
                            F = contract(rows,h,v)
                            assert carries(F,divisor)
                            for G in color_symmetries(F):
                                code,order = canonical(G)
                                nine[code]=Fraction(weight(G),order)
                for E in splits(rows):
                    if carries(E,divisor):
                        code,order = canonical(E)
                        eleven[code] = Fraction(weight(E),order)
                print("size",len(left),"shared",b,"orbit",len(ten),
                      "weight",weight(rows),"aut",aut,"eleven",len(eleven))
    print("Joined records",joined)
    if divisor>0:
        print("Nine representatives",len(nine),"weight at least",phi*sum(nine.values()))
    print("Ten representatives for Y",len(ten),"weight",-4*phi*sum(ten.values()))
    assert (len(ten),4*phi*sum(ten.values()))=={
        23: (52,8800), 25: (48,10240), -25: (21,264)
    }[divisor]
    if divisor>0:
        print("Eleven inverse expansions",len(eleven))
        assert ten and not eleven and sum(nine.values())>4*sum(ten.values())
    else:
        assert 4*sum(ten.values())*factorial(10)==958003200


if __name__=="__main__":
    for d in map(int,sys.argv[2:] or [23,25,-25]):
        with open(sys.argv[1]) as f:
            run(f,d)
