"""Strict stripe-beating tests for real trigonometric polynomials."""
import json,sys
from pathlib import Path
from flint import arb as A, acb,ctx

def need(ok):
    if not ok:raise ValueError('failed certificate')

def rational(x):
    need(type(x) is list and len(x)==2 and all(type(i) is int for i in x) and x[1]>0)
    return A(x[0])/x[1]

def data(m):
    K=acb(m).elliptic_k().real
    E=acb(m).elliptic_e().real
    R=E/K
    S=((4-2*m)*R+m-1)/3-R**2
    c=2-m+2*(1-m+m**2).sqrt()
    lam=2-m-2*R
    need(S>0 and lam>0)
    return K,2*S.sqrt(),c,lam

def moments(terms):
    need(type(terms) is list and terms)
    coeff={}
    for t in terms:
        need(type(t) is list and len(t)==4 and all(type(x) is int for x in t))
        i,j,u,v=t
        need((u or v) and (i,j) not in coeff)
        need((i,j)>(0,0) or (i==j==v==0))
        coeff[i,j]=(u,v)
        coeff[-i,-j]=(u,-v)
    n=dx=dy=0
    sq={}
    for (i,j),(a,b) in coeff.items():
        z=a*a+b*b
        n+=z
        dx+=i*i*z
        dy+=j*j*z
        for (k,l),(p,q) in coeff.items():
            key=i+k,j+l
            x,y=sq.get(key,(0,0))
            sq[key]=x+a*p-b*q,y+a*q+b*p
    need(sq[0,0]==(n,0))
    B=sum(x*x+y*y for key,(x,y) in sq.items() if key!=(0,0))
    return n,dx,dy,B

def check(d,challenge=True):
    need(type(d) is dict and set(d)=={'m','ratio','gain','terms'})
    m,r,g=(rational(d[k]) for k in ('m','ratio','gain'))
    need(0<m<1 and r>0 and g>0)
    if challenge:need(d['ratio']==[1,1])
    N,X,Y,B=moments(d['terms'])
    K,q,c,lam=data(m)
    result=(q*A(B).sqrt()-(A.pi()/K)**2*X-r*c*Y)/N-lam
    need(result>g)
    return result

if __name__=='__main__':
    ctx.prec=256
    if len(sys.argv)>1:
        d=json.loads(Path(sys.argv[1]).read_text())
        print('strict improvement at threshold',check(d).str(16))
    else:
        rows=json.loads(Path('examples.json').read_text())
        need(len(rows)==15)
        print('subcritical transverse cost examples. Columns show m, cost ratio and gain')
        for row in rows:
            need(rational(row['ratio'])<1)
            print(row['m'],row['ratio'],check(row,False).str(12))
