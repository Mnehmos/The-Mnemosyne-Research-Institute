"""Dark-only retarded order-g² coefficient as the transverse evolution cutoff grows."""
import json
import numpy as np
from scipy.special import roots_legendre
from regulator import response,base
def main():
    T=np.array([.1,.5,1.,2.])
    x,w=roots_legendre(100)
    ts=(T[:,None]*x).ravel()
    def compact(out):
        f=out.pop('retarded_free').reshape(len(T),-1)@(w/2)
        c=out.pop('retarded_corr').reshape(len(T),-1)@(w/2)
        return [dict(T=float(t),free=float(a),contact=float(b),total=float(a+b)) for t,a,b in zip(T,f,c)]
    o=response([],ts);ref=compact(o)
    for v in ref:
        e=.65*o['kinetic_response_metric']*v['T']**2/3
        assert abs(v['total']-e)<1e-20
    ans=[]
    for n in (2,4,8,16,24,32):
        add=[(i,j) for i in range(-n,n+1) for j in range(-n,n+1) if i*i+j*j<=n*n and (i,j) not in base]
        p=response(add,ts);ans.append(dict(K=n,pmax=p['p_max'],mode_count=p['retained_modes'],averages=compact(p)))
    return dict(degenerate_control=ref,expanding_cutoff=ans)
if __name__=='__main__':print(json.dumps(main(),indent=2))
