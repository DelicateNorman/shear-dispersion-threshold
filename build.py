"""Numerical example generation. The integer verifier is separate."""
from scan import search
from fourier import check,ctx
from fractions import Fraction as F
import numpy as np
from scipy.special import ellipj,ellipk
import json

def pair(x):return [x.numerator,x.denominator]

def examples():
    for m in ['.03','.1','.2','.35','.5','.6','.7','.8','.9','.95','.99','.999','.9999','.999999']:
        coeff=search(float(m),.97,24)
        terms=[]
        for i in range(len(coeff)):
            for j in range(len(coeff)):
                a=round(10**10*coeff[i,j]/coeff[0,0]/np.sqrt(2.)**((i!=0)+(j!=0)))
                if a:
                    terms.append([i,j,a,0])
                    if i and j:terms.append([i,-j,a,0])
        yield dict(m=pair(F(m)),ratio=[97,100],terms=terms,gain=[1,10**6])
    # Direct analytic soft-mode perturbation at very small detuning.
    m=.5
    x=np.arange(256)*2*ellipk(m)/256
    d=ellipj(x,m)[2]
    w=1+3/(1+m+np.sqrt(1-m+m*m))*(d*d-1)
    terms=[]
    for j,profile in [(0,d),(1,1.e-7*w/2)]:
        for i,a in enumerate(np.fft.rfft(profile).real[:16]/256):
            b=round(a*10**16)
            if b:
                terms.append([i,j,b,0])
                if i and j:terms.append([i,-j,b,0])
    yield dict(m=[1,2],ratio=[10**12-1,10**12],terms=terms,gain=[1,10**28])

if __name__=='__main__':
    ctx.prec=256
    rows=list(examples())
    for row in rows:check(row,False)
    with open('generated.json','w') as f:json.dump(rows,f,separators=(',',':'))
