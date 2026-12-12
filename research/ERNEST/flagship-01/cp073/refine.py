"""Cross-evaluate saved dual multipliers; avoid conflating optimizer and quadrature."""
import json
import numpy as np
from scipy.linalg import eigh
from scipy.special import logsumexp
from scipy.optimize import minimize
from inherited import dual
from interior import problem

def smooth(b,y,tau):
    t,L=y[0],y[1:]
    c=b['RHS']+np.r_[0,b['cb']]
    vals=[0.];grads=[np.zeros_like(c)]
    for Q in b['blocks']:
        z,d,s=Q['Z'],Q['D'],Q['Sh']
        h=z-t*d-np.tensordot(L,s,axes=(0,0))
        ev,V=eigh(h)
        # Values far below soft maximum have no influence at IEEE precision.
        keep=ev>=max(0.,ev[-1])-65*tau
        vals.extend(ev[keep]);V=V[:,keep]
        grads.extend(-np.array([np.einsum('ik,ij,jk->k',V,a,V,optimize=True) for a in np.r_[d[None],s]]).T)
    f=logsumexp(np.array(vals)/tau)
    weights=np.exp(np.array(vals)/tau-f)
    return float(c@y+tau*f),c+weights@np.array(grads)

def combined(rows,R,pure):
    x=rows[0];out=x['out'];ins=x['inside'];eps=x['epsilon']
    n=int(R*2.42)+120
    fine=problem(R,4.,2.,eps,out,ins,n,16,pure)
    initial=[(dual(fine,np.array(a['y']),False),np.array(a['y'])) for a in rows]
    raw=[R*a[0] for a in initial]
    z,y=min(initial,key=lambda a:a[0])
    opt=[]
    for q in (.25,.06,.013,.003):
        tau=q/R
        h=minimize(lambda v:smooth(fine,v,tau),y,method='L-BFGS-B',jac=True,
                   bounds=[(0.,None)]*len(y), options=dict(maxiter=400,ftol=7e-16,gtol=1e-11,maxls=50))
        y=h.x;d=dual(fine,y,False)
        opt.append((float(R*d),float(R*h.fun),int(h.nit)))
        if d<z:z,yy=d,y.copy()
    if not opt or min(a[0] for a in opt)>=min(raw): yy=min(initial,key=lambda a:a[0])[1]
    # Evaluate the same duals on a second quadrature, not two unrelated minimizers.
    xx=rows[0]
    coarse=problem(R,4.,2.,eps,out,ins,xx['n'],xx['nx'],pure)
    return dict(R=R,pure=pure,n=n,nx=16,cross_raw=raw,smoothed_search=opt,z_fine=float(R*dual(fine,yy,False)),
                z_cross_grid=float(R*dual(coarse,yy,False)),y=yy.tolist())

if __name__=='__main__':
    rows=list(map(json.loads,open('interior.jsonl')))
    for R,pure in [(1800.,True),(5200.,True),(5200.,False),(9600.,False)]:
        a=[v for v in rows if v['R']==R and v['pure']==pure]
        if len(a)<2:raise ValueError("run interior.py to completion before refine.py")
        print(json.dumps(combined(a,R,pure)),flush=True)
