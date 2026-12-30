import sympy as S
from math import comb,prod,factorial
from itertools import product
from fractions import Fraction as Q
u=S.Symbol("u")
H=[1,1,(1-u)*(1-3*u)]
H.append(H[2]*(1-8*u+18*u**2))
H.append(H[3]*(1-12*u+45*u**2)-24*u**3*(1-u)*(1-8*u+17*u**2))
W=[]
C=[0]
for m,h in enumerate(H):
    W.append(S.cancel(sum((-1)**(m-j)*comb(m,j)*H[j]*prod((1-i*u)**4 for i in range(j,m)) for j in range(m+1))/u**m))
    if m>0:
        C.append(S.expand(W[m]-sum(comb(m-1,j-1)*C[j]*W[m-j] for j in range(1,m))))
    print(m,S.expand(h),W[-1],C[-1])
    assert all(S.denom(e)==1 for e in [W[-1],C[-1]])
t=S.Symbol("t")
E=sum(C[j]*t**j/factorial(j) for j in range(2,5))
g=S.exp(E.subs({u:0}))
P=S.cancel(S.diff(E,u).subs({u:0})+S.Rational(3,2)*t**2*S.diff(g,t,2)/g)
print("P",P,P.subs({t:1}))
assert P.subs({t:1})==2

def bit_test(n):
    pts=[(x,y,(x+y)%n,(x-y)%n) for x,y in product(range(n),repeat=2)]
    table=[[0]*n for _ in range(4)]
    for j,p in enumerate(pts):
        for col,a in enumerate(p): table[col][a] |= 1<<j
    allowed=[]
    for p in pts:
        blocked=0
        for col,a in enumerate(p): blocked|=table[col][a]
        allowed.append(((1<<(n*n))-1)^blocked)
    a=allowed[0]
    b=a
    n3=n4=0
    while b:
        mask=b&-b
        i=mask.bit_length()-1
        b-=mask
        c=a&allowed[i]
        n3+=c.bit_count()
        while c:
            mask=c&-c
            j=mask.bit_length()-1
            c-=mask
            n4+=(a&allowed[i]&allowed[j]).bit_count()
    ints=[1,a.bit_count(),n3,n4]
    for m,s in enumerate(ints,1):
        assert S.expand(H[m]).subs({u:S.Rational(1,n)})==S.Rational(s,n**(2*(m-1)))
    print(n,ints)
for n in [5,7,11,13,25,35,49]:
    bit_test(n)
