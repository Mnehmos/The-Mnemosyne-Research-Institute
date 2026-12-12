"""Reconstruct actual cumulative signed mass of energy-budget candidates."""
import json
import numpy as np
from scipy.special import spherical_jn
from scipy.integrate import cumulative_simpson
from angular import summary, tr
from energy import case

def allj(x,L):
    shape=x.shape;x=x.ravel()
    Rat=np.empty((L+1,x.size));r=np.zeros_like(x)
    for l in range(L+70,0,-1):
        with np.errstate(divide='ignore',invalid='ignore'):
            r=x/((2*l+1)-x*r)
        if l<=L:Rat[l]=r
    J=np.empty_like(Rat);J[0]=np.sinc(x/np.pi)
    if L>=1:
        choose=x>=1.;p=x[choose]
        J[1,choose]=(J[0,choose]-np.cos(p))/p
        J[1,~choose]=J[0,~choose]*Rat[1,~choose]
    for l in range(2,L+1):
        q=x>=l
        J[l,q]=((2*l-1)/x[q])*J[l-1,q]-J[l-2,q]
        J[l,~q]=Rat[l,~q]*J[l-1,~q]
    return J.reshape((L+1,*shape))

def density(op,W,r):
    p,w,E,a,b,K,sg,la,lb,Q,L=[op[k] for k in ('p','w','E','a','b','Ks','signs','la','lb','Q','Kmax')]
    active=np.linalg.norm(W,axis=(1,2))>2e-12
    W,Q,la,lb,K,sg=[x[active] for x in (W,Q,la,lb,K,sg)]
    out=[]
    for start in range(0,len(r),12):
        x=np.outer(r[start:start+12],p)
        bessel=allj(x,L)*x[None,:,:]
        U=bessel[la]*np.sqrt(2*w/np.pi)*a
        V=bessel[lb]*np.sqrt(2*w/np.pi)*b*(-sg[:,None,None])
        ur=U@Q;vr=V@Q
        ue=(U*E)@Q;ve=(V*E)@Q
        val=np.einsum('k,kri,kij,krj->r',2*K,ur,W,ue,optimize=True)
        val+=np.einsum('k,kri,kij,krj->r',2*K,vr,W,ve,optimize=True)
        out.extend(val)
    return np.array(out)

def verify():
    rng=np.random.default_rng(740001);x=np.r_[0.,1e-5,np.exp(rng.uniform(-5,6.8,400))]
    L=720
    yy=allj(x,L)
    err=np.max(abs(yy-spherical_jn(np.arange(L+1)[:,None],x)))
    assert err<2e-14,err
    return err

def run(R,zeta,n):
    op,_,s=summary(R,.25,n,zeta,0)
    W,res=case(op,zeta,'embedded')
    ctrl=[]
    for dr in (.25,.125):
        nr=int(round((R+64)/dr))
        rs=np.linspace(0,R+64,nr+1);Rindex=np.searchsorted(rs,R)
        h=density(op,W,rs)
        assert abs(2*zeta*h[Rindex]-res['d'])<5e-10
        e=zeta*cumulative_simpson(h,x=rs,initial=0)*2
        i=Rindex;q=np.divide(e,rs,out=np.zeros_like(e),where=rs>0)
        x=rs[i+1:]-R
        inc=(e[i+1:]-e[i])/x
        j=i+1+int(np.argmax(inc))
        gate=max(1.,q[i],inc.max())
        ctrl.append(dict(dr=dr,spinor_qR=q[i],qmax=q.max(),qmin=q.min(),
                         free_density_derivative_at_R=2*zeta*(h[i+1]-h[i-1])/(2*dr),
                         max_outward_mass_ratio=inc.max(),at_outward_offset=rs[j]-R,
                         ceiling_frozen_shape_after_scalar_reserve=res['feasible_objective']/gate,
                         inside_energy_fraction_at_Rplus64=float(e[-1]/(res['actual_u_far']*R))))
    return dict(R=R,n=n,zeta=zeta,Kmax=op['Kmax'],res=res,profile=ctrl)

if __name__=='__main__':
 print(json.dumps(dict(recurrence_abs_max=verify())),flush=True)
 for R,zeta in [(480.,.01),(640.,.003)]:
    print(json.dumps(run(R,zeta,int(max(120,.73*R))+40)),flush=True)
