import sympy as s, math
z,d=s.symbols('z d')
H=[[1],[1],[1,-4,3],[1,-12,53,-96,54],[1,-24,242,-1296,3807,-5568,2838],[1,-40,710,-7280,46911,-192720,484050,-652320,320448+240*d]]
W=[];C=[None]
for m in range(6):
 H[m]=sum(z**i*v for i,v in enumerate(H[m]))
 W.append(s.expand(z**(-m)*sum((-1)**(m-j)*s.binomial(m,j)*H[j]*s.prod((1-i*z)**4 for i in range(j,m)) for j in range(m+1))))
 print('W',m,W[m])
 if m:
  C.append(s.expand(W[m]-sum(s.binomial(m-1,j-1)*C[j]*W[m-j] for j in range(1,m))))
  print('C',m,C[m])
for n in (5,7,11,13,17,19,25,35):
 cells=[(x,y,(x+y)%n,(x-y)%n) for x in range(n) for y in range(n) if (0 not in (x,y,(x+y)%n,(x-y)%n))]
 a=[0]*len(cells)
 for i,(x,y,p,q) in enumerate(cells):
  for j,(X,Y,P,Q) in enumerate(cells):
   if j>i and x!=X and y!=Y and p!=P and q!=Q:
    a[i]|=1<<j
 h=[1,n*n,len(cells),sum(t.bit_count() for t in a),0,0]
 for i,vi in enumerate(a):
  while vi:
   ti=vi&-vi; j=ti.bit_length()-1; vi-=ti
   vj=vi&a[j]
   h[4]+=vj.bit_count()
   if n<=25:
    while vj:
     tj=vj&-vj; k=tj.bit_length()-1;vj-=tj
     h[5]+=(vj&a[k]).bit_count()
 if n>25: h.pop()
 for m in range(2,len(h)):
  h[m]*=n*n*math.factorial(m-1)
  assert h[m]==n**(2*m)*H[m].subs({z:s.Rational(1,n),d:math.gcd(n,5)}), (n,h,m)
 print(n,h)
