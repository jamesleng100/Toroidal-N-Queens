import sys
sys.path.insert(0,'experiments')
from pathlib import Path
from itertools import combinations
from math import isqrt
from period_sign_transfer import det
from collections import defaultdict
bases=[]
src=Path('experiments/period_sign_witness.py').read_text().split('def ratio_examples')[0]
src=src.replace('    C = matrix(q,comparisons)','    if q==12: bases.append((target, comparisons.copy()))\n    C = matrix(q,comparisons)')
exec(src)
def prime(p):
 return p>1 and all(p%j for j in range(2,isqrt(p)+1))
targets={p**a for p in range(5,805) if prime(p) for a in range(1,6) if 193<=p**a<=804}-{199}
P=10**9+7
def adj(A):
 n=len(A); d=det(A)
 T=[row+[int(i==j) for j in range(n)] for i,row in enumerate(A)]
 for j in range(n):
  i=next(i for i in range(j,n) if T[i][j]%P!=0)
  T[i],T[j]=T[j],T[i]
  z=pow(T[j][j],-1,P)
  T[j]=[v*z%P for v in T[j]]
  for k in range(n):
   if k!=j and T[k][j]:
    T[k]=[(x-T[k][j]*y)%P for x,y in zip(T[k],T[j])]
 return [tuple([0,0]+[(x*d+P//2)%P-P//2 for x in col]) for col in zip(*(row[n:] for row in T))]
def cross(a,b):
 return a[0]*b[1]-a[1]*b[0]
got={}
def sweep(baselist):
 for D,E in baselist:
  M=matrix(12,E)
  for drop,col in enumerate(adj(M)):
   vals=[[a*x+b*y for x,y in zip(col[::2],col[1::2])] for a,b in forms]
   for l in combinations(range(4),3):
    coefs=[cross(forms[l[(j+1)%3]],forms[l[(j+2)%3]]) for j in range(3)]
    A,B,C=({y*x:i for i,x in enumerate(vals[c])} for c,y in zip(l,coefs))
    for a,i in A.items():
     for b,j in B.items():
      for c,k in C.items():
       d=abs(a+b+c)
       if d not in targets:continue
       F=E[:drop]+E[drop+1:]+[(u,12,v) for u,v in zip(l,(i,j,k))]
       R=matrix(13,F)
       assert abs(det(R))==d
       if not prime(d):
        p=next(t for t in range(5,d) if d%t==0)
        assert any(det([r[:j]+r[j+1:] for r in R[:i]+R[i+1:]])%p!=0 for i in range(24) for j in range(24))
       targets.remove(d);got[d]=(D,drop,l,(i,j,k),E,F)
sweep(list(reversed(bases)))
for d,(D,j,l,I,E,F) in sorted(got.items()):
 print('FOUND',d,D,j,l,I)
print('missing <=320',sorted(d for d in targets if d<=320))
print('new',len(got))
for d,(D,j,l,I,E,F) in sorted(got.items()):
 rows=[[i for c in range(4)] for i in range(13)]
 for c,u,v in F:
  x,y=rows[u][c],rows[v][c]
  for a in rows:
   if a[c]==x:a[c]=y
 def canon(i,c):
  return ''.join(sorted(set(hex(t[c])[2:] for t in rows))).index(hex(rows[i][c])[2:])
 print(d,' '.join(''.join(hex(canon(i,c))[2:] for c in range(4)) for i in range(13)))
