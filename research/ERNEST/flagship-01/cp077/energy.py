"""Energy-constrained positive-frequency Pauli dual via shorted operator."""
import json
import numpy as np
from scipy.optimize import minimize
from angular import summary, choose, tr

def case(op,zeta,costtype,cap=2.):
    Z,D=[op[x]*zeta for x in ("Z","D")]
    Q,E=op['Q'],op['E']
    if costtype=='shorted':
        V=Q.transpose(0,2,1)@(Q/E[:,None])
        C=(4*zeta/op['R'])*op['Ks'][:,None,None]*np.linalg.inv(V)
    elif costtype=='embedded':
        C=(2*zeta/op['R'])*op['H']
    else:
        raise ValueError(costtype)
    def test(x,eps=None):
        H=Z-x[0]*D-x[1]*C
        e,V=np.linalg.eigh(H)
        if eps is None:
            f=e>0.;ph=np.maximum(e,0.)
        else:
            # Optimization-only smoothing; exact proof coefficient evaluated again.
            u=e/eps
            ph=eps*np.logaddexp(0,u)
            f=np.exp(-np.logaddexp(0.,-u))
        W=(V*f[:,None,:])@V.transpose(0,2,1)
        G=ph.sum()+x[0]+cap*x[1]
        return float(G),np.array([1-tr(D,W),cap-tr(C,W)]),W
    candidates=[]
    for x in ([.4,.1],[.25,0.],[.4,1.]):
        v=minimize(lambda t:test(t)[:2],x,jac=True,bounds=[(0,None),(0,None)],method='L-BFGS-B',
                   options=dict(maxiter=140,ftol=1e-14,gtol=1e-12))
        candidates.append((v.fun,v.x))
    val,x=min(candidates,key=lambda a:a[0])
    Ws=[test(x)[2]]
    for eps in (5e-5,3e-6,2e-7,1e-8):
        v=minimize(lambda t:test(t,eps)[:2],x,jac=True,bounds=[(0,None),(0,None)],method='L-BFGS-B',
                   options=dict(maxiter=160,ftol=1e-14,gtol=1e-11))
        x=v.x
        ws=test(x,eps)[2]
        Ws.append(ws)
        candidates.append((test(x)[0],x.copy()))
    upper,coeff=min(candidates,key=lambda a:a[0])
    lower=[]
    for w in Ws:
        s=1/max(1.,tr(D,w),tr(C,w)/cap)
        w=w*s
        lower.append((tr(Z,w),w))
    obj,W=max(lower,key=lambda a:a[0])
    assert float(obj)<=upper+1e-10
    return W,dict(costtype=costtype,dual_upper=float(upper),feasible_objective=float(obj),d=float(tr(D,W)),
                  model_u_far=float(tr(C,W)),actual_u_far=float((2*zeta/op['R'])*tr(op['H'],W)),
                  t=float(coeff[0]),eta=float(coeff[1]))

if __name__=='__main__':
 for R,zeta in [(48.,.1),(160.,.01),(320.,.01),(480.,.01),(320.,.003),(640.,.003),(640.,.01)]:
    for k in (0,1):
        n=int(max(120,.73*R))+40*k
        op,_,basic=summary(R,.25,n,zeta,8*k)
        short=case(op,zeta,'shorted')[1]
        embed=case(op,zeta,'embedded')[1]
        assert short['dual_upper']+1e-7>=embed['feasible_objective']
        print(json.dumps(dict(basic=basic,short=short,embed=embed)),flush=True)
