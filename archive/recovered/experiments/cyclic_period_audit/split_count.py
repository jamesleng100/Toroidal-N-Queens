import sys
sys.path.insert(0,'experiments')
from period_sign_unbalanced import full
from collections import Counter
from math import comb
all={}
for file in sys.argv[1:]:
 with open(file) as f: all.update(full(f))
for d,base in sorted(all.items()):
 sizes=Counter()
 for rows in base.values():
  for i,row in enumerate(rows):
   for c in range(4):
    ls=[sum(x[b]==row[b] for x in rows)-1 for b in range(4) if b!=c]
    sizes[tuple(sorted(ls))]+=1
 print(d,len(base),sum(v*(2**(sum(L)-1)) for L,v in sizes.items() if sum(L)>=4),max(map(sum,sizes)))
