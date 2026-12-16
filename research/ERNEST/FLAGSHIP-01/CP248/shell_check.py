"""Reconstruct CP247 mass constraint in areal radius; test integral and sign routing."""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp,simpson
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
G=.1; th=.65;s=np.sin(th);c=np.cos(th);go=3*np.pi*G/2
def shapes(R,name):
    H=np.tanh(4*(R-1.5)); T=1-H*H; d=4*T; dd=-32*T*H
    return {'const':(.6+0*R,0*R,0*R),'odd':(.6*H,.6*d,.6*dd),'rise':(.3*(1+H),.3*d,.3*dd),'fall':(.3*(1-H),-.3*d,-.3*dd)}[name]
def nb(R):
    L=(R-1)*(2-R);w=np.where(L>0,L,1)
    return np.where(L>0,.75*np.exp(8-2/w),0.)
def get(nm):
    def mr(r,m):
        a,_,__=shapes(r,nm)
        return 4*np.pi*(s/c)**2/go*nb(r)*np.cos(a)
    box=solve_ivp(mr,[1,2],[0.],atol=4e-14,rtol=4e-13,dense_output=True,max_step=.004)
    assert box.success
    def arrays(r):
        y=nb(r);a2=r*s*y/(8*go*c*c);a2r=a2*(1/r+2*(3-2*r)/np.maximum((r-1)*(2-r),1.e-100)**2)
        _,da,dda=shapes(r,nm)
        m=box.sol(r)[0];f=1-2*G*m/r;fr=2*G*(m/(r*r)-mr(r,m)/r)
        B=r**4*a2*da**3*f**1.5
        Br= (4*r**3*a2+r**4*a2r)*da**3*f**1.5+r**4*a2*(3*da*da*dda*f**1.5+1.5*da**3*np.sqrt(f)*fr)
        delta=256*np.pi*G*c*s*s*np.sqrt(f)*Br/r**7
        return B,Br,delta,f
    return arrays
fig,ax=plt.subplots(2,1,figsize=(7.4,4.1),sharex=True,layout='constrained')
r=np.linspace(1,2,12001)
out=[]
for name,col in [('const','#747474'),('odd','#135d91'),('rise','#7d4400'),('fall','#5e8b45')]:
    f=get(name);B,Br,u,F=f(r)
    C=256*np.pi*G*c*s*s
    ints=[simpson(np.maximum(Br,0),x=r),simpson(np.minimum(Br,0),x=r),simpson(Br,x=r)]
    signs=np.flatnonzero(u[:-1]*u[1:]<0)
    roots=[float(brentq(lambda r:f(r)[2],r[j],r[j+1])) for j in signs]
    vals=[dict(r=float(q),U6=float(f(q)[2])) for q in [1.32,1.5,1.64]]
    out.append(dict(shape=name,min_F=float(min(F)),max_U6=float(max(u)),min_U6=float(min(u)),roots=roots,weighted_integrals=[float(C*v) for v in ints],shape_probe=vals))
    ax[0].plot(r,B,label=name,color=col)
    ax[1].plot(r,u,label=name,color=col)
for z in ax: z.grid(alpha=.2);z.axhline(0,color='#999999',lw=.65)
ax[0].set(ylabel='Weighted phase gradient');ax[1].set(xlabel='Initial areal radius (model units)',ylabel='Sixth derivative of slope')
ax[0].legend(ncol=4,fontsize=8)
fig.savefig('balance.png',dpi=155,metadata={'Software':'CP248'})
for row in json.load(open('jets.json')):
    theory=float(get(row['shape'])(row['r'])[2])
    assert abs(theory-row['U6'])<3e-9,(row,theory)
Path('shell.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
