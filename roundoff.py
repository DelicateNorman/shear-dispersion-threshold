"""Retest rounded maximizers of the finite critical-cost searches."""
from scan import search
from fractions import Fraction as F
from fourier import moments,data,ctx,A,need
import numpy as np
from contextlib import redirect_stdout
from io import StringIO

def rounded(m):
    with redirect_stdout(StringIO()):
        c=search(float(m),1.,24)
    ts=[]
    for i in range(len(c)):
        for j in range(len(c)):
            v=round(10**15*c[i,j]/c[0,0]/np.sqrt(2.)**((i!=0)+(j!=0)))
            if v:
                ts.append([i,j,v,0])
                if i and j:ts.append([i,-j,v,0])
    N,X,Y,B=moments(ts)
    K,q,C,L=data(A(m.numerator)/m.denominator)
    return (q*A(B).sqrt()-(A.pi()/K)**2*X-C*Y)/N-L

if __name__=='__main__':
    ctx.prec=320
    for s in ['.03','.1','.2','.35','.5','.6','.7','.8','.9','.95','.99','.999','.9999','.999999']:
        diff=rounded(F(s))
        print(s,diff.str(9),flush=True)
        need(diff<0)
