from itertools import combinations
from math import gcd, prod, factorial as fac
from functools import lru_cache

@lru_cache(None)
def norm(v):
    a=gcd(*v)
    if a==0: return v
    d=1
    while a%2==0: d*=2; a//=2
    while a%3==0: d*=3; a//=3
    if next(x for x in v if x)<0: d=-d
    return tuple(x//d for x in v)
@lru_cache(None)
def can(x):
    return x and norm((x,))==(1,)
@lru_cache(None)
def elim(v,w,i):
    return norm(tuple(w[i]*x-v[i]*y for k,(x,y) in enumerate(zip(v,w)) if k!=i))
def subtract(a,b):
    return tuple(x-y for x,y in zip(a,b))
@lru_cache(None)
def nonzero(S, depth):
    if S and not any(S[0]): return ()
    if depth==0 or not S: return (((0,()),1),)
    out={(0,()):1}
    if depth==1:
        classes={}
        for v in S:
            g=gcd(*v)
            classes.setdefault(tuple(x//g for x in v),[]).append(g)
        for gs in classes.values():
            for r in range(1,len(gs)+1):
                for subset in combinations(gs,r):
                    h=gcd(*subset)
                    key=1,(() if h==1 else (h,))
                    out[key]=out.get(key,0)+(-1)**r
        return tuple(sorted((k,x) for k,x in out.items() if x))
    for k,w in enumerate(S):
        q=next((i for i,x in enumerate(w) if can(x)),None)
        assert q is not None, (depth,S[:k+1])
        T=tuple(sorted(set(elim(v,w,q) for v in S[:k])))
        tail=nonzero(T, depth-1)
        for (r,f),c in tail:
            out[r+1,f]=out.get((r+1,f),0)-c
    return tuple(sorted((k,x) for k,x in out.items() if x))
def conditioned(m,l):
    d=2*m-l
    V=[tuple(int(i==j) for j in range(d)) for i in range(d)]
    O=(0,)*d
    P=[(O,V[0]),(V[1],O),(V[2],subtract(O,V[2]))]
    if l==4: P.append((V[3],V[3]))
    P.extend((V[i],V[i+1]) for i in range(l,d,2))
    forms=set()
    for (a,b),(c,e) in combinations(P,2):
        x,y=subtract(a,c),subtract(b,e)
        forms.update(map(norm,[x,y,subtract(x,y),tuple(i+j for i,j in zip(x,y))]))
    print('input',m,l,len(forms))
    return nonzero(tuple(sorted(forms)),8-l)
for m in (3,4,5):
    for l in range(3,min(m,4)+1):
        print(m,l,conditioned(m,l),nonzero.cache_info())
