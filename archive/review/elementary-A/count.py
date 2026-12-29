def bits(word):
    while word:
        bit=word & -word
        yield bit.bit_length()-1
        word -=bit

def counts(n):
    labels=[(x,y,(x+y)%n,(x-y)%n) for x in range(n) for y in range(n)]
    masks=[[0]*n for _ in range(4)]
    for k,cell in enumerate(labels):
        for j,L in enumerate(cell): masks[j][L] |= 1<<k
    legal=[]
    for cell in labels:
        allowed=(1<<(n*n))-1
        for j,L in enumerate(cell): allowed &= ~masks[j][L]
        legal.append(allowed)
    a=legal[0].bit_count()
    b=c=0
    for j in bits(legal[0]):
        avail=legal[0] & legal[j]
        b+=avail.bit_count()
        for k in bits(avail):
            c+=(avail & legal[k]).bit_count()
    assert a==n*n-4*n+3
    assert b==a*(n*n-8*n+18)
    assert c==b*(n*n-12*n+45)-24*(n-1)*((n-3)*(n-5)+2)
    return a,b,c
for n in [1,5,7,11,13,17,19,25,35,49,55]: print(n, counts(n),flush=True)
