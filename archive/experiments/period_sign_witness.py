#!/usr/bin/env python3
"""Small exact attack-basis witnesses. Run without optimization.

The starting eleven-queen assignment is from Bill Parker (2026),
'Counterexamples to the Fibonacci conjecture for vertex denominators
of nonattacking queens', https://mind37.com/papers/queens-vertex-denominators
The variants are verified directly over the integers below.
"""
from period_sign_transfer import det

forms = ((1,0), (0,1), (1,1), (1,-1))
X = (0,0,70,70,27,27,36,36,38,38,19)
Y = (82,36,34,66,55,109,34,0,36,66,55)
start = [(c,i,j) for c,(a,b) in enumerate(forms)
         for i in range(11) for j in range(i)
         if (a*(X[i]-X[j])+b*(Y[i]-Y[j])) % 109 == 0]
assert len(start) == 20


def matrix(q, comparisons):
    C = []
    for c,i,j in comparisons:
        assert 0 <= i < q and 0 <= j < q and i != j
        a,b = forms[c]
        row = [0]*(2*q)
        row[2*i:2*i+2] = [a,b]
        row[2*j:2*j+2] = [-a,-b]
        C.append(row[2:])
    assert len(C) == 2*q-2
    return C


def verify(target,q,comparisons):
    C = matrix(q,comparisons)
    assert abs(det(C)) == target
    if target in (49, 121, 125, 169):
        p = {49: 7, 121: 11, 125: 5, 169: 13}[target]
        # A nonzero maximal proper cofactor modulo the prime ensures cyclicity.
        assert any(det([row[:j]+row[j+1:] for row in C[:i]+C[i+1:]]) % p
                   for i in range(len(C)) for j in range(len(C)))
    print(f"{target:3d}  {q:2d} points   {len(C):2d} comparisons")


small = {41:(0,10,2,(0,6,4)), 43:(0,10,2,(0,4,2)),
         47:(0,14,10,(2,10,6)), 49:(0,10,2,(0,4,0)),
         53:(1,11,8,(1,9,5))}
for d,(h,i,j,w) in small.items():
    # Merge the endpoints of comparison h. Drop h,i,j and add w.
    _,x,y = start[h]
    def merge(u):
        return y if u == x else u - (u > x)
    E = [edge for t,edge in enumerate(start) if t not in (h,i,j)] + [w]
    verify(d,10,[(c,merge(i),merge(j)) for c,i,j in E])

corners = {
    59:"5-9S 1-15D 5-19D 10-17D 9-28D 17-20S 14-28S 19-24S 20-24D",
    61:"3-11D 4-17S 4-21D 8-21S 8-29D 13-28D 13-29S 18-26D 18-28S",
    89:"2-13D 2-29S 10-28D 13-36S 17-35S 16-41S 16-43D 29-35D 28-43S 36-41D",
    97:"4-13S 4-21D 11-29S 11-44D 21-34S 18-44S 29-33D 25-43D 33-40S 34-40D",
    101:"2-29S 2-37D 12-29D 9-37S 9-44D 20-27S 16-43D 16-44S 27-34D 33-43S",
    103:"4-13S 4-29D 11-21S 11-36D 18-35D 21-42D 25-36S 25-40D 29-40S 33-42S",
    157:"5-12S 5-44D 11-21D 12-27D 19-34D 21-42S 25-44S 27-49S 34-48S 37-48D 42-49D",
    163:"4-21D 4-53S 10-44D 10-53S 19-29D 19-44S 25-35S 25-53D 35-40D 32-49D 40-50S",
    167:"4-22D 4-30S 11-21D 9-37S 9-43D 21-28S 22-43S 26-37D 30-42D 32-41D 32-42S",
    169:"5-14S 5-22D 14-28D 12-45D 22-27S 18-35D 18-45S 25-35S 28-41S 32-41D 32-42S",
    173:"4-22D 4-46S 11-21D 10-27D 10-37S 22-27S 21-44S 25-34S 25-46D 33-40S 37-40D",
    179:"5-22D 5-46S 12-22S 11-28S 11-46D 18-28D 18-37S 25-34S 25-43D 33-40S 37-40D",
    181:"4-21D 4-37S 11-37D 11-45S 18-45D 18-52S 27-33S 27-40D 24-49D 33-52D 40-50S",
    191:"4-13D 4-21S 11-29D 11-44S 18-44D 21-50D 25-35S 29-49S 35-40D 32-49D 40-50S",
    199:"4-13S 4-45D 11-21S 11-52D 18-27D 18-45S 24-34S 27-48S 34-41D 33-48D 41-52S",
}
for d,edges in corners.items():
    diagonal = [(2+(e[-1]=='D'),*map(int,e[:-1].split('-'))) for e in edges.split()]
    labels = sorted({u for _,x,y in diagonal for u in (x,y)})
    assert len(labels) == (11 if d < 90 else 12 if d < 150 else 13)
    E = [(c,labels.index(i),labels.index(j)) for c,i,j in diagonal]
    for c in (0,1):
        first = {}
        for i,u in enumerate(labels):
            j = first.setdefault(divmod(u,6 if d < 89 else 8)[c],i)
            if j != i:
                E.append((c,i,j))
    verify(d,len(labels),E)

large = {67:(3,1,(0,7,3),(0,6,4)), 71:(4,2,(1,3,0),(0,8,4)),
         73:(1,0,(0,10,3),(0,1,0)), 79:(10,3,(2,6,0),(1,4,0)),
         83:(11,0,(2,3,0),(0,1,0)), 109:(1,0,(0,3,2),(0,1,0))}
for d,(i,j,w,v) in large.items():
    E = start.copy()
    E[i],E[j] = w,v
    verify(d,11,E)


# Drop one old row, append a point and three comparisons to it.
growth = {
    107:(1,0,1,2,3,4,2), 113:(0,0,1,2,0,4,6), 121:(13,2,3,0,2,3,0),
    125:(1,0,1,3,6,0,3), 131:(3,0,1,2,4,1,6), 137:(10,2,3,0,0,1,4),
    139:(2,0,1,2,4,0,2), 149:(1,0,1,3,2,0,3), 151:(12,2,3,0,1,0,6),
}
for d,(drop,a,b,c,x,y,z) in growth.items():
    E = start[:drop]+start[drop+1:]+[(a,11,x),(b,11,y),(c,11,z)]
    verify(d,12,E)
    if d == 149:
        E[14] = (2,11,1)
        verify(127,12,E)


def ratio_examples():
    """Check (19) after the auxiliary arithmetic unit pivots are eliminated."""
    from math import gcd

    C = matrix(11, start)
    S = abs(det(C))
    assert S == 109 and start[0] == (0, 1, 0)
    # Drop the first comparison. The two gaps are X_1-X_0 and X_2-X_0.
    w = [(-1)**j * det([row[:j]+row[j+1:] for row in C[1:]]) for j in range(20)]
    if w[0] < 0:
        w = [-x for x in w]
    T = w[2]
    assert w[0] == S and T == 55
    assert [sum(x*y for x, y in zip(row, w)) for row in C] == [S]+[0]*19

    for n in (5**5, 11**5, 109**2, 13**4, 5*109):
        m = 1
        while S**m < n:
            m += 1
        # Sparse digits at multiples of two, and at the endpoint.
        digit, z = [0]*(m+1), n
        for j in range(0, m, 2):
            base, q = S**(m-j), T**min(2, m-j)
            c = (z*pow(base, -1, q)) % q
            t = (2*(z-base*c)+base*q)//(2*base*q)
            digit[j] = c+t*q
            z = (z-base*digit[j])//q
        digit[m] = z
        assert sum(x*S**(m-j)*T**j for j, x in enumerate(digit)) == n
        # Artificially multiply the seed by a common factor to test h nonunit.
        for h in (1, 5):
            N = 20*m+1
            A = []
            for j in range(m):
                for i, row in enumerate(C):
                    v = [0]*N
                    if i:
                        v[20*j:20*(j+1)] = row
                    else:
                        v[20*j+2] = 1
                        if j:
                            v[20*(j-1)] = -1
                        v[-1] = -h*digit[j]
                    A.append(v)
            last = [0]*N
            last[20*(m-1)], last[-1] = 1, h*digit[-1]
            A.append(last)
            assert abs(det(A)) == h*n

            # Test the two coprime parts separately. The common coordinate a=1
            # ensures order n in the combined modular solution.
            forward = n
            while gcd(forward, T) > 1:
                forward //= gcd(forward, T)
            for mod in (forward, n//forward):
                if mod == 1:
                    continue
                param = [0]*m
                gap = 0
                if gcd(T, mod) == 1:
                    for i in range(m):
                        param[i] = (gap+digit[i])*pow(T, -1, mod) % mod
                        gap = S*param[i]
                else:
                    for i in range(m-1, -1, -1):
                        param[i] = (gap-digit[i+1])*pow(S, -1, mod) % mod
                        gap = T*param[i]
                values = [h*u*x for u in param for x in w] + [1]
                assert all(sum(x*y for x, y in zip(row, values)) % mod == 0 for row in A)
    print("Rational transfer 109/55 checked for five moduli and both common factors.")


ratio_examples()

