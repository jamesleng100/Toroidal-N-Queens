from collections import Counter
from sys import argv
def parse(line):
    n,d,count,*vals=map(int,line.split())
    blocks=[sorted([b.bit_count() for j,b in enumerate(vals[k*n:(k+1)*n]) if b&-b==1<<j],reverse=True) for k in range(4)]
    dim=4*n-sum(len(b)for b in blocks)-(3*n+d-2)//2
    return dim,d,count, ' '.join(''.join('a' if c==10 else str(c) for c in b)for b in sorted(blocks,reverse=True))
data=sorted(map(parse,open(argv[1])),key=lambda x:x[0])
print(len(data),sorted(Counter((d[0],d[1]) for d in data).items()))
for i in range(max(0,int(argv[2])) if len(argv)>2 else len(data)-12,len(data)):
    print(i,*data[i])
