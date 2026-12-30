from math import gcd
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
    N=len(C[0]); M=p**a
    score=0
    while C and a and N:
        r=next(((i,j) for i,row in enumerate(C) for j,x in enumerate(row) if x%p),None)
        if r is None:
            score+=N
            a-=1; M//=p
            C=[[x//p for x in row] for row in C]
        else:
            i,j=r; u=C.pop(i)
            t=pow(u[j],-1,M)
            u=[x*t%M for x in u]
            C=[[ (x-y*row[j])%M for k,(x,y) in enumerate(zip(row,u)) if k!=j] for row in C]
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
