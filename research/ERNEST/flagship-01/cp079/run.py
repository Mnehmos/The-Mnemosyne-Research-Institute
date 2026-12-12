import json
import numpy as np
from scipy.special import roots_legendre
from box import synth,leading,spectral,observables,add,scale,validate_contact

def spectra_bound(H):
    result=[]
    for i in (2,4):
        lo=H[i][1][0]
        high=H[i-1][1][-1]
        result.append(lo-high)
    return float(min(result))

def data(mode):
    B=synth(mode);L=leading(B);err=validate_contact(B)
    lp=np.ravel(L['projected_amp_per_g']);lf=np.ravel(L['proxy_amp_per_g'])
    rows=[]
    wq,wg=roots_legendre(96);wg=wg/2.
    for zeta in (.003,.01,.05):
        g=3*np.pi*zeta/2
        H=spectral(B,g)
        seeds=[]
        cases=[('proxy_seed',lf),('projected_seed',lp),('dark_seed',np.zeros(2))]
        if mode=='resonant':cases.append(('matched_response_seed',None))
        for k,amp in cases:
            if amp is not None:
                a=g*complex(*amp); q=abs(a)**2
                p=add(scale(B['d'],np.sqrt(1-q)),scale(B['b'],a))
            else:
                q=None
                vd=[H@x for (e,H),x in zip(B['H'],B['d'])]
                p=add(B['d'],scale(vd,-g/(2*L['energy'])))
                p=scale(p,1/np.sqrt(sum(np.vdot(x,x).real for x in p)))
            J=[]
            T0=observables(B,H,p,0)
            for T in (.2,.5,1.,1.25,1.4,2.,4.,8.,16.):
                obs=np.array([observables(B,H,p,T*t) for t in wq]);res=wg@obs
                diff=np.max(abs(obs[:,3:]-T0[None,3:]),axis=0)
                assert max(diff)<1e-11,diff
                z=dict(T=T,free_avg=res[0],projected_avg=res[1],proxy_avg=res[0]-2*g*res[2],
                          conservation_max=diff.tolist())
                if mode=='resonant':
                    E=L['energy'];vv=L['response_metric']
                    if amp is None:
                        pred=vv*(E*T*T/3-1/(4*E))
                    else:
                        b=complex(*amp);D=complex(L['D'],L['D_imag'])
                        pred=E*(abs(b)**2*L['free_metric']+T*T/3*vv)+(b*D).real
                    z['leading_projected_avg']=float(g*g*pred)
                J.append(z)
            seeds.append(dict(seed=k,q=q,at0=dict(free=T0[0],proj=T0[1],proxy=T0[0]-2*g*T0[2]),windows=J))
        rows.append(dict(zeta=zeta,min_all_relevant_lowering_frequency=spectra_bound(H),seeds=seeds))
    return dict(mode=mode,volume=B['volume'],num_modes=B['modes'],mom=B['plet'],energies=B['ee'].tolist(),
        charge_check=err,leading=L,runs=rows)

if __name__=='__main__':
 for mode in ('resonant','detuned','enlarged'):
    print(json.dumps(data(mode)),flush=True)
