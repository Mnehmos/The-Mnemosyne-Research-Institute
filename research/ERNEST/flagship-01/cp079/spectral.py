"""Normalized Cesaro mean and exact finite-window roots for the resonant box."""
import json
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import brentq
from box import synth,spectral,leading,observables,add,scale

def mean(B,H,psi,tol=1e-11):
    vals=[]
    for n in (2,4):
        _,e,W=H[n]
        _,f,V=H[n-1]
        p=W.conj().T@psi[n]
        cut=[0,*np.where(np.diff(e)>tol)[0].astype(int).__add__(1).tolist(),len(e)]
        total=0.;unweighted=0.
        for l,u in zip(cut[:-1],cut[1:]):
            if np.linalg.norm(p[l:u])<1e-15:continue
            X=W[:,l:u]@p[l:u]
            w=(V.conj().T@(B['A'][n]@X).T).T
            prob=np.sum(abs(w)**2,axis=0)
            total+=np.dot(e[l]-f,prob);unweighted+=prob.sum()
        vals.append(dict(n=n,mean=float(total),good_density_mean=float(unweighted),groups=len(cut)-1,gap_lower_bound=float(e[0]-f[-1])))
    return vals
def cases():
    B=synth('resonant');E=leading(B)['energy']
    p=B['d'];b= B['b'];res=[];x,w=roots_legendre(100);w/=2
    for zg in (.003,.01,.05):
        g=3*np.pi*zg/2;H=spectral(B,g)
        d=[h@u for (e,h),u in zip(B['H'],p)]
        q=add(p,scale(d,-g/(2*E)))
        q=scale(q,1/np.sqrt(sum(np.vdot(a,a).real for a in q)))
        observed=lambda T: float(w@np.array([observables(B,H,q,T*s)[1] for s in x]))
        lo=observed(1.);hi=observed(1.6)
        assert lo<0<hi
        thr=brentq(observed,1.,1.6,xtol=1e-10)
        base=mean(B,H,q)
        assert all(c['mean']>=0 and c['gap_lower_bound']>0 for c in base) and sum(c['mean'] for c in base)>0
        res.append(dict(zeta=zg,matched_halfwidth_first_zero_in_bracket=thr,
                        analytical_leading_halfwidth=np.sqrt(3)/(2*E),
                        sampled_avg_at_1=lo,sampled_avg_at_1p6=hi,exact_dephased=base,
                        total_long_mean=sum(t['mean'] for t in base)))
    return res
if __name__=='__main__':print(json.dumps(cases(),indent=2))
