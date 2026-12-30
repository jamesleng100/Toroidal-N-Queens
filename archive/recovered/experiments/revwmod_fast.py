from math import gcd
import numpy as np
def rows(q,s):
    R=(0,3,2,6)
    constraints=[]
    phases=[[0]*(8*q) for _ in range(s)]
    for x in range(q):
        for t in range(s):
            B=[[0]*(8*q) for _ in range(5)]
            for i,r in enumerate(R):
                c,h=divmod(x+r*t,q)
                j=i*q+h
                for b,y in zip(B,(1,r,r*r,2*c,2*c*r)):
                    b[j]=y
                B[3][j+4*q]=1
                B[4][j+4*q]=r
                phases[t][j]+=c*c
                phases[t][j+4*q]+=c
            constraints+=B
    return constraints,phases
def size(C,p,a):
    N=len(C[0])
    score=0
    V=np.array(C,dtype=np.int64)
    while len(V) and a and N:
        I,J=np.nonzero(V%p)
        if len(I)==0:
            score+=N
            a-=1
            V//=p
        else:
            i,j=I[0],J[0]
            M=p**a
            row=V[i]*pow(int(V[i,j]),-1,M)%M
            V=(V-V[:,j,None]*row[None,:])%M
            V=np.delete(np.delete(V,i,axis=0),j,axis=1)
            N-=1
    return p**(score+N*a)
n=0
for q in [5,7,11,25]:
    for s in [2,3,4]:
        C,P=rows(q,s)
        for p,a in [(5,1),(5,2),(5,3),(7,2),(11,1)]:
            m=p**a
            h=size(C.copy(),p,a)
            assert h==m**3*(gcd(m,q) if s==2 else 1), (q,s,p,a,h)
            assert size(C+P,p,a)==m**3
            n+=1
print(n,'passed')
