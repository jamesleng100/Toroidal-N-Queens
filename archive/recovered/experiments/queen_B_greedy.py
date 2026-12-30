from itertools import combinations
from collections import Counter
from random import Random
# For m=3 all binary patterns of attacks, including patterns with no actual labels.
m=3
q=(3*m-1)//2
attacks=[]
for a,b in combinations(range(m),2):
 for x,y in [(1,0),(0,1),(1,1),(1,-1)]:
  row=[0]*6
  row[2*a:2*a+2]=x,y
  row[2*b:2*b+2]=-x,-y
  attacks.append((a,b,row))
N=1<<len(attacks)
# All nonzero minors have abs <= 2^4 < 17 by common translation invariance.
p=17
count=Counter()
for run in range(3):
 Random(8962+run).shuffle(attacks)
 profiles=[]
 for mask in range(N):
  piv={}
  vertices=set()
  kept=0
  for i,(a,b,r) in enumerate(attacks):
   if not mask>>i&1: continue
   vertices.update([a,b])
   row=list(r)
   for c in range(len(row)):
    if row[c]%p==0: continue
    if c in piv:
     row=[(v-row[c]*w)%p for v,w in zip(row,piv[c])]
    else:
     piv[c]=[v*pow(row[c],-1,p)%p for v in row]
     kept|=1<<i
     break
  profiles.append((len(vertices)==3 and len(piv)>=q,kept))
 for present in range(N):
  totals=Counter()
  mask=present
  while mask:
   yes,kept=profiles[mask]
   if yes:
    totals[kept]+=(-1)**mask.bit_count()
   mask=(mask-1)&present
  assert all(value in (0,(-1)**key.bit_count()) for key,value in totals.items())
  count['survive']+=sum(bool(v) for v in totals.values())
  count['cancel']+=sum(not v for v in totals.values())
print(count)
