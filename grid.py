"""Independent tensor midpoint quadrature for the even benchmark polynomials."""
from flint import arb as A, arb_mat as Mat,ctx
import json
from pathlib import Path
from fourier import need,check

def integrate(row):
    # Complete elliptic integrals from the arithmetic-geometric mean.
    m=A(row['m'][0])/row['m'][1]
    a=A(1); b=(1-m).sqrt()
    ratio=1-m/2
    for j in range(13):
        ratio-=2**j*((a-b)*(a-b)/4)
        a,b=(a+b)/2,(a*b).sqrt()
    # Enclose K by the AGM sandwich, E/K by the remaining positive tail.
    # c_next=(a-b)/2 falls by at least a factor of two at every step.
    K=A.pi()/(2*a).union(2*b)
    R=ratio.union(ratio-2**14*((a-b)*(a-b)/4))
    S=((4-2*m)*R+m-1)/3-R*R
    c=(2-m+2*(1-m+m*m).sqrt())*row['ratio'][0]/row['ratio'][1]
    L=2-m-2*R
    data={(i,j):u for i,j,u,v in row['terms'] if not v}
    need(len(data)==len(row['terms']))
    need(all(i>=0 and (not i or data.get((i,-j))==u) for (i,j),u in data.items()))
    nx=max(i for i,j in data)+1
    ny=max(j for i,j in data)+1
    coeff=Mat(nx,ny,[data.get((i,j),0)*(2 if i else 1)*(2 if j else 1)
                    for i in range(nx) for j in range(ny)])
    def grid(n):
        k=2*n-1
        t=[A.pi()*(2*i+1)*j/(2*k) for i in range(k) for j in range(n)]
        return (Mat(k,n,[x.cos() for x in t]),
                Mat(k,n,[-(i%n)*x.sin() for i,x in enumerate(t)]))
    X,U=grid(nx);Y,V=grid(ny)
    f=(X*coeff*Y.transpose()).entries()
    dx=(U*coeff*Y.transpose()).entries()
    dy=(X*coeff*V.transpose()).entries()
    mean=lambda x:sum(x)/len(f)
    N=mean(u*u for u in f)
    B=mean((u*u-N)*(u*u-N) for u in f)
    D=(A.pi()/K)**2*mean(u*u for u in dx)+c*mean(u*u for u in dy)
    return (2*(S*B).sqrt()-D)/N-L

if __name__=='__main__':
    ctx.prec=320
    for row in json.loads(Path('examples.json').read_text()):
        a=integrate(row)
        b=check(row,False)
        need(a.overlaps(b) and abs(a-b)<A('1e-50') and a>0)
    print('15 independent grid and AGM checks within 1e-50')
