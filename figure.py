"""Compare two shears at a common transverse cost below the threshold."""
from pathlib import Path
import json
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
from scipy.special import ellipk,ellipe,ellipj
from fourier import ctx,check

ctx.prec=192
d=next(d for d in json.loads(Path('examples.json').read_text()) if d['m']==[4,5])
gain=check(d,False)
m=.8
K=ellipk(m)
R=ellipe(m)/K
S=((4-2*m)*R+m-1)/3-R**2
x=np.linspace(-np.pi,np.pi,480,endpoint=False)
y=np.linspace(-np.pi,np.pi,300,endpoint=False)[:,None]
z=ellipj(x*K/np.pi,m)[2]
stripe=(z*z-R)/np.sqrt(S)+0*y
p=np.zeros_like(stripe)
for i,j,u,v in d['terms']:
    p+=(1 if (i,j)==(0,0) else 2)*(u*np.cos(i*x+j*y)-v*np.sin(i*x+j*y))
field=(p*p-(p*p).mean())/(p*p).std()
ink='#193651'
fig=plt.figure(figsize=(11,3.45))
colors=LinearSegmentedColormap.from_list('speed',['#005f6b','#5c9d9e','#fcf6e9','#e49a54','#913412'])
limit=max(abs(stripe).max(),abs(field).max())
for col,title,u in [(0,'Optimal stripe',stripe),(1,'Two-coordinate trial',field)]:
    ax=fig.add_axes([.025+.443*col,.175,.422,.62])
    ax.set_title(title,color=ink,fontsize=15,pad=10,weight='bold')
    h=ax.imshow(u,cmap=colors,aspect='auto',origin='lower',vmin=-limit,vmax=limit)
    ax.set_axis_off()
bar=fig.colorbar(h,cax=fig.add_axes([.922,.175,.012,.62]),ticks=[-1,0,1])
bar.outline.set_visible(False)
bar.ax.tick_params(length=0,color=ink)
bar.set_label('Axial speed',color=ink)
fig.text(.024,.047,'One period in each direction at m = 0.8 and 97% of the critical transverse cost. Both shears have unit rms speed.',color=ink,fontsize=11)
fig.savefig('flow.png',dpi=170)
