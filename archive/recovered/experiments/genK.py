import sympy as s
from math import comb
u,k,R,t=s.symbols('u k R t')
K=(k-1)*(k-2)/2
M=(k-2)**2-(k-3)
H=[s.S.One,s.S.One,(1-u)*(1-(k-1)*u)]
H.append(H[-1]*(1-2*k*u+(k-1)*(k+2)*u**2))
H.append(H[-1]*(1-3*k*u+3*(k-1)*(k+1)*u**2)-
  k*(k-1)*(k-2)*u**3*((1-u)*(1-(k-1)*u)*(1-(2*k-3)*u)+u**2*(M*(1-u)-R)))
def trunc(f):
 return sum(u**a*v for (a,),v in s.Poly(f,u).terms() if a<=5)
def prod(a,b):return trunc(a*b)
def U(i):return sum((-i*u)**a*s.ff(k,a)/s.factorial(a) for a in range(6))
Cs=[]
for m in range(5):
 f=0
 for j in range(m+1):
  if j: f=prod(f,U(j-1))
  f+=(-1)**(m-j)*comb(m,j)*H[j]
 assert not any(s.expand(f).coeff(u,q) for q in range(m)),m
 W=sum(s.expand(f).coeff(u,q)*u**(q-m) for q in range(m,m+2))
 if m==4: W=W-3*Cs[2]**2
 W=s.factor(s.expand(W).coeff(u,1))*u+s.factor(s.expand(W).coeff(u,0))
 print(m,W)
 Cs.append(W)
P=sum(s.expand(Cs[m]).coeff(u,1)/s.factorial(m)*t**m for m in range(2,5))+ ((k-1)/2)*(K**2*t**4-K*t**2)
print('Poly',s.collect(s.expand(P),t,func=s.factor))
print('main',s.factor(P.subs(t,1)))

