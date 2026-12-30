from collections import Counter
from pathlib import Path
import struct,sys,math
for path in map(Path,sys.argv[1:]):
 n,d=map(int,path.name.split('-')[1:]); r=(3*n-2+d)//2
 masks=[sum(bool(k>>s&15) for s in range(0,16,4)) for k in range(65536)]
 cnt=Counter();tally=Counter();extra=Counter();groups=Counter()
 with path.open('rb') as f:
  status,size=struct.unpack('qQ',f.read(16))
  for key in struct.iter_unpack('12HI',f.read()):
   dim=sum(masks[x] for x in key[:n])-r
   cnt[dim]+=1;tally[dim]+=key[-1]
   if dim>=12:
    ids=[tuple(12-(x>>s&15) if (x>>s&15) else j for s in range(0,16,4)) for j,x in enumerate(key[:n])]
    sizes=tuple(sorted(Counter(ids).values(),reverse=True))
    groups[dim,sizes]+=1
    extra[dim,max(v for c in range(4) for v in Counter(z[c] for z in ids).values())]+=1
 print(n,d,status,size)
 print('Counts',sorted(cnt.items()))
 print('Max block',sorted(extra.items()))
 print('Twins',sorted(groups.items())[-25:])
