#!/usr/bin/env python3
"""A short integer certificate for the second correction using boards 11 and 13.

The wheel and minor bounds show that the constituent for gcd(n,210)=1
is the ordinary polynomial through H6. Its highest few terms are fixed by
the connected rank lemma, so only two small toroidal boards are needed.
No files or nonstandard packages are used.
"""
from fractions import Fraction as Q
from math import comb, factorial

K = 10


def labelled(n, j):
    """Number of ways to add an unordered triple or quadruple to 0 and (1,j)."""
    def attacks(a,b):
        x = (a[0]-b[0]) % n
        y = (a[1]-b[1]) % n
        return min(x,y,(x+y)%n,(x-y)%n) == 0
    pts = [(x,y) for x in range(n) for y in range(n)
           if not attacks((x,y),(0,0)) and not attacks((x,y),(1,j))]
    later = [{h for h in range(i+1,len(pts)) if not attacks(pts[i],pts[h])}
             for i in range(len(pts))]
    triangles = quads = 0
    for i, row in enumerate(later):
        for h in row:
            shared = row & later[h]
            triangles += len(shared)
            quads += sum(len(shared & later[l]) for l in shared)
    return len(pts), triangles, quads


def totals():
    table = {m:{1:0} for m in [5,6]}
    for n, orbits in [(11,{2:8}), (13,{2:8,5:2})]:
        y = [0,0]
        for a,d in orbits.items():
            r=labelled(n,a)
            print(n,a,*r)
            for i in range(2):
                y[i] += d*r[i+1]
        for i,m in enumerate((5,6)):
            table[m][n]=(n-1)*factorial(m-2)*y[i]
    return table


def product(a,b):
    return [sum(a[l]*b[r-l] for l in range(r+1)) for r in range(K+1)]


def pad(a):
    return a+[0]*(K+1-len(a))


def W(h,m):
    """Unshifted [u^a] numerator of W_m."""
    f=pad([1])
    w=pad([])
    for j in reversed(range(m+1)):
        w=[x+((-1)**(m-j))*comb(m,j)*v for x,v in zip(w,product(h[j],f))]
        for _ in range(4):
            f=product(f,pad([1,1-j]))
    return w


def recover():
    table=totals()
    one=pad([1])
    h=[one,one,pad([1,-4,3])]
    h.append(product(h[2],pad([1,-8,18])))
    h.append([x+y for x,y in zip(product(h[3],pad([1,-12,45])),
                                 pad([0,0,0,-24,216,-600,408]))])
    for m in (5,6):
        # The target W_m, evaluated by decompositions without singletons.
        w2,w3,w4=(W(h,i)[i:] for i in (2,3,4))
        c2,c3=pad(w2),pad(w3)
        c4=pad([a-3*b for a,b in zip(w4,product(c2,c2))])
        if m==5:
            target=[10*v for v in product(c2,c3)]
        else:
            target=[15*a+10*b+15*c for a,b,c in
                    zip(product(c2,c4),product(c3,c3),product(c2,product(c2,c2)))]
        h.append(pad([]))
        known=W(h,m)
        for a in range(m+2):
            h[m][a]=(target[a-m] if a>=m else 0)-known[a]
        # The unknown polynomial in n has degree m-4 after multiplying by n^(2m-2).
        data={n:t-sum(v*n**(2*m-2-i) for i,v in enumerate(h[m][:m+2]))
              for n,t in table[m].items()}
        for n,y in list(data.items())[:m-3]:
            term=pad([y])
            for b in list(data)[:m-3]:
                if b!=n:
                    term=product(term,pad([Q(-b,n-b),Q(1,n-b)]))
            for i,v in enumerate(term):
                if v:
                    assert i<=m-4
                    h[m][2*m-2-i]+=v
        assert all(v.denominator==1 for v in h[m])
        h[m] = list(map(int, h[m]))
        for n,t in table[m].items():
            assert sum(v*n**(2*m-2-i) for i,v in enumerate(h[m][:2*m-1]))==t
        print(f"ordinary H_{m}",h[m][:2*m-1])
    # Centered coefficients through degree two.
    c=[pad([])]
    for m in range(1,7):
        row=W(h,m)
        assert not any(row[:m])
        cm=pad(row[m:])
        for j in range(1,m):
            wmj=W(h,m-j)[m-j:]
            sub=product(c[j],pad(wmj))
            cm=[v-comb(m-1,j-1)*w for v,w in zip(cm,sub)]
        c.append(cm)
        print(f"C_{m}",cm[:3])
    assert c[5][:3]==[0,0,31680]
    assert c[6][:3]==[0,0,-269760]
    return c


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Use Python with assertions enabled")
    recover()
