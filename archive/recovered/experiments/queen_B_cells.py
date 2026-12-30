import math,time
for n in (5,7,11,25,35,49):
    start=time.monotonic()
    labels=[(x,y,(x+y)%n,(x-y)%n) for x in range(n) for y in range(n)]
    allbits=(1<<(n*n))-1
    lines=[[0]*n for _ in range(4)]
    for i,row in enumerate(labels):
        for c,v in enumerate(row):
            lines[c][v]|=1<<i
    good=[allbits^(lines[0][x]|lines[1][y]|lines[2][p]|lines[3][q]) for x,y,p,q in labels]
    bs=good[0]
    num=[1,1,bs.bit_count(),0,0]
    while bs:
        b=(bs&-bs).bit_length()-1
        bs^=1<<b
        cs=good[0]&good[b]
        num[3]+=cs.bit_count()
        temp=cs
        while temp:
            c=(temp&-temp).bit_length()-1
            temp&=temp-1
            num[4]+=(cs&good[c]).bit_count()
    assert num[2]==n*n-4*n+3
    assert num[3]==num[2]*(n*n-8*n+18)
    assert num[4]==num[3]*(n*n-12*n+45)-24*(n-1)*(n*n-8*n+17)
    print(n,num[2:],round(time.monotonic()-start,3),flush=True)
