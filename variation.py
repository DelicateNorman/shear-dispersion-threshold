"""Independent check by direct sampling of the deficit polynomial through degree eight."""
import numpy as np
from scipy.special import ellipk,ellipe,ellipj
from algebra import check,need
from numpy.polynomial.polynomial import polyval

def verify(m,coeff):
    # Use the original functional at nine amplitudes to extract the fourth coefficient.
    K=ellipk(m)
    R=ellipe(m)/K
    lam=2-m-2*R
    x=(2*K/1024)*np.arange(1024)[:,None]
    y=2*np.pi*np.arange(20)[None,:]/20
    sn,cn,d,_=ellipj(x,m)
    ds=-m*sn*cn
    S=((4-2*m)*R+m-1)/3-R*R
    delta=np.sqrt(1-m+m*m)
    c=2-m+2*delta
    b=3/(1+m+delta)
    w=1-(1+m-delta)*sn*sn
    wx=-2*(1+m-delta)*sn*cn*d
    g=np.mean(d**4)/R
    W=d**3-g*d
    Wx=(3*d*d-g)*ds
    # A nonzero longitudinal correction, a second harmonic, and a free stable mode.
    z0=-.37*W
    z2=.13*d
    z=z0+z2*np.cos(2*y)+.017*np.sin(3*y)
    zx=-.37*Wx+.13*ds*np.cos(2*y)
    zy=-2*z2*np.sin(2*y)+.051*np.cos(3*y)
    v=w*np.cos(y)
    vx=wx*np.cos(y)
    vy=-w*np.sin(y)
    mean=np.mean
    def cost(f,fx,fy):
        return mean(fx**2+c*fy**2+lam*f*f)
    def deficit(a):
        f=d+a*v+a*a*z
        fx=ds+a*vx+a*a*zx
        fy=a*vy+a*a*zy
        return cost(f,fx,fy)**2/(8*S)-np.var(f**2)/2
    nodes=np.cos(np.arange(9)*np.pi/8)
    fit=np.linalg.solve(np.vander(nodes,9,increasing=True),np.array([deficit(a) for a in nodes]))
    A=cost(v,vx,vy)
    p=mean(v*v)
    Q=mean(zx*zx+c*zy*zy+(2-m-6*d*d)*z*z)/2+2*mean(d**3*z)**2/S
    cubic=A/S*mean(d**3*z0)-3*mean(d*w*w*(z0+z2/2))
    quartic=A*A/(8*S)-mean(v**4)/2+p*p/2
    need(max(abs(fit[:4]))<2.e-9 and abs(fit[4]-Q-cubic-quartic)<2.e-9)
    # Direct gradient evaluation of the square-completion cost.
    k=-6*(1-b)*b+(2*g-4*(2-m))*b*b
    T=mean(Wx*Wx+(2-m-6*d*d)*W*W)
    lower=quartic-(A/S+k)**2*S/8-b**4*T/8-3*mean(d*d*w**4)/(4*c)
    X=(2*b-2)/(3-2*b)
    D=5040*(1+X)**6*(2+X)**2
    P,H,U=[polyval(X,np.array(arr,dtype=float)) for arr in coeff]
    V=17/63+X*P/(D*(2+X))+(3*X+2)*(R*H+(R-(1-m)/R)*U)/(D*(3*X+4))
    need(abs(V-lower/R)<2.e-9 and fit[4]>lower>17*R/63)

if __name__=='__main__':
    coeff=check()
    for m in [.03,.10,.25,.5,.75,.9,.99,.999,.9999]:
        verify(m,coeff)
    print('nine independent fourth-variation and lower-bound checks passed')
