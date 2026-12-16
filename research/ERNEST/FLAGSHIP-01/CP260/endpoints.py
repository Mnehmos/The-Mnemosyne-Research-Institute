"""Propose duals at two stopping times without moving any density/DEC constraint."""
import json,sys
from pathlib import Path
import numpy as np, cvxpy as cp
from fractions import Fraction as F
from adaptive import rho,whiten,mass,n,w,model,norm
for L in ['3','5']:
 r=json.load(open(f'dual_{L}.json'));ell=float(L);y=F(r['y'])
 B0=[tuple(q[:-1])for q in r['weights']]
 Q=[]
 for name,*s in B0:
    k=[float(F(x))for x in s]
    if name=='mass':A=mass(s[0])
    elif name=='bulk':A=-rho(np.array(k[0]),np.array(k[1]))
    else:A=-model.radial_launch(k[0],w)[name=='q0']
    Q.append(whiten(A))
 A=np.array(Q)
 N=np.maximum(norm(A),1e-40);A=A/N[:,None,None]
 C=np.array([int(x[0]=='mass') for x in B0])/N
 A=(A+A.swapaxes(-2,-1))/2
 for j in [-1,1]:
    Y=y+j*F('.001')
    V=whiten(-model.integral(ell,float(Y),w));V=(V+V.T)/2;f=norm(V)
    X=cp.Variable((n,n),PSD=True)
    k=(cp.hstack([cp.sum(cp.multiply(a,X))for a in A])<=C)
    prob=cp.Problem(cp.Maximize(cp.sum(cp.multiply(V,X))/f),[k])
    try:prob.solve(solver='CLARABEL',tol_feas=1e-10,tol_gap_abs=1e-10,tol_gap_rel=1e-10,max_iter=350)
    except cp.SolverError:prob.solve(solver='SCS',eps=1e-8,max_iters=100000)
    d=np.maximum(k.dual_value*f/N,0)
    out=dict(l=L,y=str(Y),end=r['end'],history=[dict(status=prob.status,numeric=float(prob.value*f))],
      weights=[list(a)+[format(x,'.13g')]for a,x in zip(B0,d)if x>1e-12])
    mark='low' if j<0 else 'high'
    Path(f'endpoint_{L}_{mark}.json').write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
    print(L,Y,prob.value*f,len(out['weights']),prob.status)
