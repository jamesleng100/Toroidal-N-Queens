import numpy as np
from scipy.special import i0,i1
from scipy.optimize import brentq
for k in [1,2]:
 t=brentq(lambda t:t*i1(t)/i0(t)-k,0.,6.)
 r=i1(t)/i0(t)
 G=k*np.log(r)-k+np.log(i0(t))
 print(t,r,G,G+k,np.exp(-2*(G+k)))
