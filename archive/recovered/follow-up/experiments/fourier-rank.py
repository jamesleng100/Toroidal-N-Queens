from experiments.fourier_coefficients import *
from math import gcd

def unit_rank(rows):
    basis={}
    def unit(k):
        if not k:return False
        while not k%2:k//=2
        while not k%3:k//=3
        return abs(k)==1
    for row in rows:
        while True:
            col=next((k for k in basis if row[k]),None)
            if col is None:
                pivot=next((i for i,x in enumerate(row) if unit(x)),None)
                if pivot is None:
                    if any(row):return None
                    break
                basis[pivot]=row
                break
            a,b=row[col],basis[col][col]
            row=[b*u-a*v for u,v in zip(row,basis[col])]
    return len(basis)
m=4
nf=Counter()
for term in product(*(systems(m,*ab) for ab in [(1,0),(0,1),(1,1),(1,-1)])):
 rows=sum((r for _,r in term),[])
 if unit_rank(rows)==None:nf[rank(rows)]+=1
print(nf)
