"""Only proposal generation uses a solver. certify.py is independent."""
import json
from fractions import Fraction as F
import numpy as np, cvxpy as cp
from scipy.linalg import eigh
from prior import model
from mass import mass_matrix,W,P

D=json.load(open('designs.json'))
w=np.array(list(map(float,W))); T,_=model.whitening(w)
def f(i):return float(F(i))
def norm(M):return np.max(abs(M))
def transformed(M):
    N=T.T@M@T
    return (N+N.T)/2
def mat(q):return np.array(q).astype(float).mean(axis=-1)/P
r=D['radii']; src=[('mass',R,transformed(mat(mass_matrix(F(R))))) for R in r]
for R in D['launch_dec_radii']:
    for name,K in zip(('pt0','q0'),model.radial_launch(f(R),w)):
        src.append((name,R,-transformed(K)))
mix=np.array([list(map(float,r)) for r in json.load(open('prior/mixture_exact.json'))['coefficients']])
XM=mix.T@mix
xrows=json.load(open("proposals.json")) if __import__("pathlib").Path("proposals.json").exists() else []
start_count=len(xrows)
mixB=max(np.sum(mat(mass_matrix(F(R)))*XM)for R in r)
for l,ys in D['rays'].items():
 for y in ys:
    V=transformed(-model.integral(f(l),f(y),w))
    for mode in ['mass','DEC','onray']:
        if any((z['l'],z['y'],z['mode'])==(l,y,mode) for z in xrows): continue
        p=len(r); cases=list(src if mode!='mass' else src[:p])
        if mode=='onray':
            yy=np.linspace(f(y)/20,float(y),20)
            for Y in yy:
                s=format(Y,'.10g')
                K=model.tensor(f(l)*(1-f(s)),f(l)*f(s),w)[0]
                cases.append(('rho',s,-transformed(K)))
        N=np.array([max(norm(K),1e-40)for _,_,K in cases])
        X=cp.Variable((len(w),len(w)),PSD=True)
        C=[cp.sum(cp.multiply(K/n,X))<=int(k=='mass')/n for (k,s,K),n in zip(cases,N)]
        nv=norm(V)
        target=cp.sum(cp.multiply(V/nv,X));problem=cp.Problem(cp.Maximize(target),C)
        try:
            problem.solve(solver='CLARABEL', max_iter=350, tol_gap_abs=1e-10,tol_gap_rel=1e-10,tol_feas=1e-10)
        except cp.SolverError:
            problem.solve(solver='SCS',eps=3e-7,max_iters=15000)
        if X.value is None: raise Exception((l,y,mode,problem.status))
        gram=T@X.value@T.T
        weights=[]
        for (kind,s,M),n,c in zip(cases,N,C):
            lam=max(float(c.dual_value)*nv/n,0)
            if lam>1e-11:
                weights.append([kind,s,format(lam,'.12g')])
        mixF=-np.sum(model.integral(f(l),f(y),w)*XM)/mixB
        z=dict(l=l,y=y,mode=mode,numeric=float(problem.value*nv),weights=weights,numeric_gram=gram.tolist(),mix_at_sampled_cap=float(mixF))
        print(l,y,mode,'upper approx',z['numeric'],'CP256',mixF,flush=True)
        xrows.append(z)
        json.dump(xrows,open('proposals.json','w'),sort_keys=True,indent=2)
        limit=int(__import__('os').environ.get('CP259_LIMIT','10000'))
        if len(xrows)-start_count>=limit:raise SystemExit(0)
    json.dump(xrows,open('proposals.json','w'),sort_keys=True,indent=2)
