import numpy as np
from numpy.polynomial.legendre import leggauss
N=3
eps=1/4
def grid(intervals,order):
    ts,ws=leggauss(order)
    arr=np.hstack([(b-a)*ts/2+(a+b)/2 for a,b in zip(intervals,intervals[1:])])
    weights=np.hstack([(b-a)*ws/2 for a,b in zip(intervals,intervals[1:])])
    return arr,weights
def trial(mode,order):
    if mode=='box':
        x,wx=grid([-12,-.31,.31,12],order)
        u,wu=grid([-12,-.57,.57,12],order)
    else:
        x,wx=grid([-12,-2,-.3,-.1,0,.1,.3,2,12],order)
        u,wu=grid([-12,-3,0,3,12],order)
    x=x[:,None];u=u[None,:]
    if mode=='box':
        z=x+1j*u
        W=z-(1-eps)*(np.clip(x,-.31,.31)+1j*np.clip(u,-.57,.57))
        dx=np.where(np.abs(x)<.31,eps,1)
        du=np.where(np.abs(u)<.57,eps,1)
        J=(dx+du)/2
        badJ=dx*du
    elif mode=='smooth':
        q=5*np.tanh(5*np.log(4)*x)
        h=25*np.log(4)/np.cosh(5*np.log(4)*x)**2
        z=x+q+1j*u
        W=eps*(x+1j*u)+q
        J=eps+(1+eps)*h/2
        badJ=eps*(1+h)
    common=wx[:,None]*wu[None,:]*N**1.5/np.pi*W.conj()*np.exp(-N*z*W.conj())
    def residuals(jac):
        return [np.sum(z**m*common*jac)-(m==1)/N**.5 for m in range(7)]
    res=residuals(J)
    print(mode,order,'max error',float(np.max(np.abs(res))), 'bad J: m=1 err',float(abs(residuals(badJ)[1])))
for mode in ('box','smooth'):
    for order in (64,96,128):
        trial(mode,order)
