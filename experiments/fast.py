"""Convert the connected active diagrams of fast.cpp to ordinary cumulants."""
import math
import sys
from collections import Counter,defaultdict
from csv import DictReader
from functools import lru_cache
from pathlib import Path


def product(a,b,q):
    c=[0]*(q+1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            if i+j<=q:
                c[i+j]+=x*y
    return c


def read_active(path):
    b=defaultdict(Counter)
    with open(path) as f:
        for row in DictReader(f):
            m,d,*vals=map(int,row.values())
            b[m][d,*vals[:-1]]+=vals[-1]
    return b


def connected(b,q=4):
    """Exponentiate marked active diagrams, restore omitted positions, and log.

    At row m only degrees through min(q, m//2) are guaranteed, since
    coefficients at higher excess were omitted from the component weights.
    """
    @lru_cache(None)
    def correction(m,a):
        p=[1]
        for r in a:
            for j in range(r,m):
                p=product(p,[1,-j],q)
        return p
    top=max(b)
    unit=[1]+[0]*q
    W=[unit]
    C=[[0]*(q+1)]
    A=[Counter({(0,0,0,0,0):1})]
    for m in range(1,top+1):
        row=Counter()
        for s in range(2,m+1):
            k=math.comb(m-1,s-1)
            for x,v in b[s].items():
                for y,w in A[m-s].items():
                    if x[0]+y[0]<=q:
                        row[tuple(i+j for i,j in zip(x,y))]+=k*v*w
        A.append(row)
        w=[0]*(q+1)
        for (d,*a),v in row.items():
            for i,coef in enumerate(correction(m,tuple(sorted(a)))[:q+1-d]):
                w[d+i]+=v*coef
        W.append(w)
        c=w[:]
        for s in range(2,m):
            k=math.comb(m-1,s-1)
            for i,v in enumerate(product(C[s],W[m-s],q)):
                c[i]-=k*v
        C.append(c)
        assert not any(c[:(m-1)//2])
    return C


def old_rows(path,top,q=4):
    """Return W,C from the known generic H_j through top <= 7."""
    H=[{} for _ in range(top+1)]
    with open(path) as f:
        for row in DictReader(f):
            k=int(row["k"])
            if k<=top:
                H[k][int(row["rank"])]=int(row["generic"])
    W=[[1]+[0]*q]
    C=[[0]*(q+1)]
    for m in range(1,top+1):
        degree=m+q
        w=[0]*(degree+1)
        for j in range(m+1):
            h=[H[j][r] for r in range(min(degree,max(0,2*j-2))+1)]
            for k in range(j,m):
                h=product(h,[math.comb(4,i)*(-k)**i for i in range(5)],degree)
            for i,x in enumerate(h):
                w[i]+=(-1)**(m-j)*math.comb(m,j)*x
        assert not any(w[:m])
        w=w[m:]
        W.append(w)
        c=w[:]
        for s in range(2,m):
            k=math.comb(m-1,s-1)
            for i,v in enumerate(product(C[s],W[m-s],q)):
                c[i]-=k*v
        C.append(c)
    return W,C


def check_and_combine(path,active):
    top=len(active)-1
    W,C=old_rows(path,min(top,7))
    for m in range(2,min(top,7)+1):
        d=1+m//2
        assert C[m][:d]==active[m][:d],(m,C[m],active[m])
    if top>=8:
        W8=active[8][:]
        for s in range(2,8):
            for i,v in enumerate(product(C[s],W[8-s],4)):
                W8[i]+=math.comb(7,s-1)*v
        # At u=1, H_7 vanishes. This supplies the last coefficient.
        H=[[0]*13 for _ in range(9)]
        with open(path) as f:
            for row in DictReader(f):
                k,r=int(row["k"]),int(row["rank"])
                if k<=8 and r<=11:
                    H[k][r]=int(row["generic"])
        H[7][12]=-sum(H[7])
        h=[0]*8+W8
        for j in range(8):
            p=H[j]
            for i in range(j,8):
                p=product(p,[math.comb(4,a)*(-i)**a for a in range(5)],12)
            for i,x in enumerate(p):
                h[i]-=(-1)**(8-j)*math.comb(8,j)*x
        assert h[:12]==H[8][:12],(h,H[8])
        print("H_7 [u^12] =",H[7][12])
        print("H_8 [u^12] =",h[12])
        C.extend(active[8:])
    return C


def arithmetic(C,root):
    """Read the two elementary-group computations and recover the shifts."""
    from sympy import Symbol
    generic=[c[:] for c in C]
    for p in (5,7):
        g=Symbol(f"g{p}")
        D=connected(read_active(root/f"fast-char{p}.csv"),3)
        assert len(D)==9
        for m in range(2,6):
            assert D[m][:2]==generic[m][:2]
        assert D[4][2]==generic[4][2]
        # C_5 has only the known wheel term in degree three.
        delta5=D[5][2]-generic[5][2]
        assert delta5==(240 if p==5 else 0)
        C[5][3]+=delta5*(g-1)
        shifts=[]
        for m in (6,7,8):
            assert D[m][:3]==generic[m][:3]
            delta=D[m][3]-generic[m][3]
            shifts.append(delta)
            C[m][4]+=delta*(g-1)
        assert shifts[0]==(90720 if p==5 else 19680)
        print(f"p={p} shifts in C5 [u^3] and C6..C8 [u^4] =",delta5,*shifts)


if __name__=='__main__':
    root=Path(__file__).parent
    path=sys.argv[1] if len(sys.argv)>1 else root/"fast.csv"
    source=sys.argv[2] if len(sys.argv)>2 else root/"generic.csv"
    C=check_and_combine(source,connected(read_active(path)))
    print("Generic connected coefficients")
    for m,c in enumerate(C[2:],2):
        print("C_"+str(m),*c)
    if len(C)>10:
        from asymptotic_coefficients import coefficients
        arithmetic(C,root)
        out=coefficients(C,4)
        for i in (3,4):
            print("Generic a_"+str(i),"=",out[i].subs({"t":1,"g5":1,"g7":1}))
