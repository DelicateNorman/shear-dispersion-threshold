"""Invalid inputs, challenge mode and auxiliary Fourier checks."""
from copy import deepcopy
from fourier import *

def controls(rows):
    cases=[]
    for d in rows:
        # The published examples are all below threshold.
        cases.append((d,True))
        cases.append((dict(d,ratio=[1,1]),True))
    d=rows[4]
    for k,v in [('m',[1,0]),('m',[1,1]),('m',[0,1]),('m',[True,2]),
                ('ratio',[-1,1]),('gain',[0,1]),('gain',[1,10]),
                ('terms',[]),('terms',[[0,0,1,0]]),('terms',[[0,0,1,1]]),
                ('terms',[[1,1,0,0]]),('terms',[[1,0,False,0]]),
                ('terms',[[1,0,1,0],[-1,0,1,0]]),('terms',d['terms']*2)]:
        cases.append((dict(d,**{k:v}),False))
    cases.append((dict(d,unused=0),False))
    for r,strict in cases:
        try:check(r,strict)
        except ValueError:continue
        raise AssertionError('incorrect acceptance')
    print(len(cases),'invalid or nonwinning records rejected')
    need(moments([[0,0,2,0],[1,-3,0,1]])==(6,2,18,34))
    for d in rows:
        # Translate by pi/2 in x. This introduces imaginary coefficients.
        t=deepcopy(d)
        for a in t['terms']:
            for _ in range(a[0]%4):a[2],a[3]=-a[3],a[2]
        need(moments(d['terms'])==moments(t['terms']))
    print('15 quarter-period translations and one sine test passed')

if __name__=='__main__':
    ctx.prec=256
    controls(json.loads(Path('examples.json').read_text()))
