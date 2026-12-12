"""Adversarial refinement near the band edge and low-frequency limits."""
import json
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize_scalar
from audit import kg,mat,score

def q(R,K,T,k,w):
    return float(eigh(mat(R,K,T,k,w,36),eigvals_only=True,subset_by_index=[len(k)-1,len(k)-1])[0])
def main():
    out=[]
    R=96.
    for a in [.025,.05,.075,.10,.15,.20,.30,.45]:
        k,w=kg(230,(a,1.2));ctr=int(R*a+.5)
        ks=sorted(set([1,2]+list(range(max(1,ctr-4),ctr+7))))
        rows=[[j,t,q(R,j,t,k,w)] for j in ks for t in [.24,.45,.65,.9,1.3,2.,4.]]
        j,t,s=max(rows,key=lambda z:z[2])
        r=minimize_scalar(lambda t:-q(R,j,t,k,w),bounds=(t*.7,t*1.6),method='bounded')
        check=q(R,j,r.x,*kg(330,(a,1.2)))
        assert abs(check+r.fun)<2e-7
        out.append(dict(a=a,best_K=j,best_T=r.x,r_scaled=R*check,sampled=len(rows),
                        grid1_scaled=R*max(z[2] for z in rows if z[0]==1),coarse_fine=abs(check+r.fun)))
    R=384.;k,w=kg(337)
    near=[]
    for j in range(30,52):
        c=max([(q(R,j,t,k,w),t) for t in [.5,.58,.65]])
        near.append([j,c[1],R*c[0]])
    return dict(lower=out,refined_high_R=near)
if __name__=='__main__':print(json.dumps(main(),indent=2))
