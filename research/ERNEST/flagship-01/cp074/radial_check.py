import json
import numpy as np
from scipy.special import spherical_jn as j
from scipy.integrate import cumulative_simpson
from angular import inp
from reconstruct import allj
def run():
    rng=np.random.default_rng(740641)
    rec={x:0. for x in ('eom','rho_minus_P','flux')}
    NN=480
    m=.25
    for _ in range(NN):
        K=int(rng.integers(1,220));sg=int(rng.choice([-1,1]));k=sg*K
        lu=K-int(sg<0);lv=K-int(sg>0)
        r=np.exp(rng.uniform(-1.,6.));p=rng.uniform(.025,1.);E=np.hypot(m,p)
        a=np.sqrt((1+m/E)/2);b=p/np.sqrt(2*E*(E+m))
        y=p*r
        U=a*y*j(lu,y);V=-sg*b*y*j(lv,y)
        Up=a*p*(j(lu,y)+y*j(lu,y,True));Vp=-sg*b*p*(j(lv,y)+y*j(lv,y,True))
        Hu=m*U+Vp-k*V/r
        Hv=-Up-k*U/r-m*V
        rec['eom']=max(rec['eom'],abs(Hu-E*U),abs(Hv-E*V))
        geom=m*(U*U-V*V)-2*k/r*U*V
        rec['rho_minus_P']=max(rec['rho_minus_P'],abs(U*Hu+V*Hv-(U*Vp-V*Up)-geom))
        rec['flux']=max(rec['flux'],abs(np.imag(np.conj(U)*Up+np.conj(-1j*V)*(-1j*Vp))))
    assert max(rec.values())<1e-12, rec
    p,w,E,a,b=inp(720,m)
    f=np.exp(-1.2/p-.6/(1-p))*np.cos(4*p)
    f/=np.sqrt(np.dot(w,f*f))
    D=np.sqrt(2/np.pi)*w*f
    pack=[]
    r=np.linspace(0,820,6561)
    E0=np.dot(w*f*f,E)
    for k in [-1,12,-64]:
        K=abs(k);sg=int(np.sign(k));u=[];v=[];ue=[];ve=[]
        for l in range(0,len(r),12):
            x=np.outer(r[l:l+12],p)
            JJ=allj(x,K)*x
            uu=JJ[K-int(sg<0)]
            vv=JJ[K-int(sg>0)]
            u.extend(uu@(D*a));ue.extend(uu@(D*a*E))
            v.extend(vv@(-sg*D*b));ve.extend(vv@(-sg*D*b*E))
        u,v,ue,ve=map(np.asarray,(u,v,ue,ve))
        n=cumulative_simpson(u*u+v*v,x=r,initial=0);ee=cumulative_simpson(u*ue+v*ve,x=r,initial=0)
        assert abs(n[-1]-1)+abs(ee[-1]-E0)<2e-7,(k,n[-1],ee[-1],E0)
        pack.append(dict(kappa=k,norm=n[-1],energy=ee[-1],spectral_energy=E0,
                         convergence=[[rr,n[np.searchsorted(r,rr)],ee[np.searchsorted(r,rr)]] for rr in (280.,520.,820.)]))
    return dict(modes=NN,residuals=rec,packets=pack)
if __name__=='__main__':print(json.dumps(run(),indent=2))
