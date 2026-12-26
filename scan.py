"""Finite optimization over even rectangular cosine polynomials."""
import numpy as np
from scipy.optimize import minimize
from scipy.special import ellipk,ellipe
from scipy.fft import dctn,idctn

def search(m,ratio,n=16):
    K=ellipk(m)
    R=ellipe(m)/K
    q=2*np.sqrt(((4-2*m)*R+m-1)/3-R*R)
    c=ratio*(2-m+2*np.sqrt(1-m+m*m))
    L=2-m-2*R
    idx=np.arange(n)
    freq=(np.pi*idx[:,None]/K)**2+c*idx[None,:]**2
    N=2*n+1
    pre=1/np.sqrt(L+freq)
    def obj(p):
        t=p.reshape(n,n)*pre
        f=idctn(t,s=(N,N),norm='ortho')*N
        v=f*f
        a=v.mean()
        centered=v-a
        b=np.mean(centered**2)
        d=(t*t*freq).sum()
        r=(q*np.sqrt(b)-d)/a
        grad=2*(q/np.sqrt(b)*dctn(f*centered,norm='ortho')[:n,:n]/N-(freq+r)*t)/a
        return -r,-(grad*pre).ravel()
    guess=[np.exp(-freq/8),np.exp(-freq/2),np.exp(-freq/16)]
    starts=[np.eye(n)[0][:,None] *np.eye(n)[0][None,:] for _ in range(3)]
    for z,(a,b) in zip(starts,[(1,1),(.1,1),(1,.05)]):
        z[1,0]=q*a;z[0,1]=q*b
    result=[]; states=[]
    for g in guess+starts:
        x=(g/pre).ravel()
        x=x/np.linalg.norm(x)
        res=minimize(obj,x,jac=True,method='L-BFGS-B',options={'ftol':5.e-16,'gtol':1.e-12,'maxiter':600})
        result.append(-res.fun-L)
        states.append(res.x.reshape(n,n)*pre)
    print(f'{m:.8g} {ratio:.3f} {min(result):.8g} {max(result):.8g}',flush=True)
    return states[np.argmax(result)]
if __name__=='__main__':
    for m in [.03,.1,.2,.35,.5,.6,.7,.8,.9,.95,.99,.999,.9999,.999999]:
        for ratio in [.97,1.,1.03]:
            search(m,ratio,24)
