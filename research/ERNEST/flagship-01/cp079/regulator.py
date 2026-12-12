"""Sparse first-order leakage as additional momentum channels are retained.
Initial two-particle amplitude never changes; no large Fock basis required.
"""
import json
from collections import defaultdict
import numpy as np
from source_cp065 import alpha,beta
from box import Q,ETA,v,PB,synth,leading
base=[(1,0),(-1,0),(0,1),(0,-1)]
def response(add,ret_times=None):
    P=base+list(add);d=len(P)*2
    ks=np.repeat(np.asarray(P),2,axis=0)
    p=ks*.6;vol=(2*np.pi/.6)**3;m=.25
    E=np.sqrt(m*m+np.sum(p*p,axis=1))
    U=np.array([(v[:,j%2]+(m*beta+x*alpha[0]+y*alpha[1])@v[:,j%2]/E[j])/np.sqrt(2.)
                 for j,(x,y) in enumerate(p)]).T
    perm=defaultdict(list)
    for i,z in enumerate(ks):perm[tuple(z)].append(i)
    a0=np.zeros(8);a1=np.zeros(8)
    a0[[0,2]]=[1,-1];a1[[1,3]]=[1,-1]
    a0/=np.sqrt(2.);a1/=np.sqrt(2.)
    M=defaultdict(list)
    for a in range(8):
        for b in range(a+1,8):
            w=(a0[a]*a1[b]-a0[b]*a1[a])/np.sqrt(2.)
            if w!=0:M[tuple(ks[a]+ks[b])].append((a,b,w))
    A=np.array([U.conj().T@q@U[:,:8] for q in Q])
    phi=np.sqrt(2/vol)*PB@U
    output=np.zeros_like(phi);norm_Vd=0.;npairs=0
    if ret_times is not None:
        ret_times=np.asarray(ret_times); ar=np.zeros((len(ret_times),*phi.shape),complex);arE=np.zeros_like(ar)
    for S,seed in M.items():
        for i,p1 in enumerate(ks):
            target=tuple(np.array(S)-p1)
            for j in perm[target]:
                if j<=i:continue
                amp=-2/vol*sum(w*np.dot(ETA,A[:,i,a]*A[:,j,b]-A[:,i,b]*A[:,j,a]) for a,b,w in seed)
                norm_Vd+=abs(amp)**2;npairs+=1
                output[:,i]-=amp*phi[:,j]
                output[:,j]+=amp*phi[:,i]
                if ret_times is not None:
                    delta=E[i]+E[j]-2*E[0]
                    integ=amp*(np.expm1(-1j*delta*ret_times)/delta if abs(delta)>1e-13 else -1j*ret_times)
                    ar[:,:,i]-=integ[:,None]*phi[:,j];ar[:,:,j]+=integ[:,None]*phi[:,i]
                    arE[:,:,i]-=integ[:,None]*phi[:,j]*E[j];arE[:,:,j]+=integ[:,None]*phi[:,i]*E[i]
    q=np.linalg.norm(output)**2
    dct=dict(retained_modes=d,p_max=float(np.max(np.hypot(p[:,0],p[:,1]))),pair_channels=npairs,
                kinetic_response_metric=q,H_response_norm_squared=norm_Vd)
    if ret_times is not None:
        free=np.einsum('tab,tab->t',ar.conj(),arE).real
        corr=np.einsum('tab,ab->t',ar.conj(),output).real
        dct['retarded_free']=free;dct['retarded_corr']=corr
    return dct

def main():
    u=response([]);v=response([(1,1),(-1,-1)])
    assert abs(u['kinetic_response_metric']-leading(synth('resonant'))['response_metric'])<1e-20
    assert abs(v['kinetic_response_metric']-leading(synth('enlarged'))['response_metric'])<1e-20
    results=[]
    for K in (1,2,3,4,6,8,12,16,24,32):
        add=[(a,b) for a in range(-K,K+1) for b in range(-K,K+1) if a*a+b*b<=K*K and (a,b) not in base]
        q=response(add);q['lattice_radius']=K;q['relative_to_eight_modes']=q['kinetic_response_metric']/u['kinetic_response_metric']
        results.append(q)
    return dict(eight_mode=u,twelve_mode=v,expanding_planar_modes=results)
if __name__=='__main__':print(json.dumps(main(),indent=2))
