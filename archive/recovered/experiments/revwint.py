import numpy as np
R = np.array([0,3,2,6])
D = R[None,None,:]-R[None,:,None]
def logs(X):
    signs, a = np.linalg.slogdet(X)
    assert min(signs)>0
    return a.sum()
def finite(n):
    s = 3*n//5
    x = np.arange(1,n)[:,None,None]*D/n
    return logs(np.sinc(s*x)/np.sinc(x))
def limit(K):
    z = 0.
    for d in (1,2,3,4,6):
        h = np.arange(1,K+1)
        h = h[np.gcd(h,d)==1]
        z += 2*logs((D%d==0)*np.sinc((3/5)*h[:,None,None]*D/d))
    return z
print("limit estimates")
for K in (1000,10000,100000):
    print(K, limit(K))
print("finite determinants")
for n in (25,65,155,305,605,1205):
    print(n, finite(n))
