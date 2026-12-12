import json
import numpy as np
from scipy.linalg import eigh
from scipy.special import roots_legendre,spherical_jn
from scipy.optimize import brentq,minimize_scalar
from scipy.integrate import cumulative_simpson
C=1/(2*np.pi**2)
BINS=[(.17,.27),(.87,.97)]
def make(R,n=120,controls='full',amp=.45):
    x,w=roots_legendre(n)
    k=np.concatenate([(hi+lo+(hi-lo)*x)/2 for lo,hi in BINS])
    wq=np.concatenate([(hi-lo)*w/2 for lo,hi in BINS])
    bump=np.exp(1-1/(1-x*x))
    vecs=[]
    for j in range(2):
        z=np.zeros(2*n)
        z[j*n:(j+1)*n]=bump
        z/=np.sqrt(np.dot(wq,z*z))
        vecs.append(z)
    base=np.stack(vecs,axis=1)
    g=(base[:,0]-amp*base[:,1])/np.sqrt(1+amp*amp)
    mix=np.stack([g*np.exp(s*1j*k*R) for s in [-1,1]],axis=1)
    def orth(M):
        B=M.conj().T@(wq[:,None]*M)
        x,V=eigh(B);assert min(x)>1e-4
        return M@((V/np.sqrt(x))@V.conj().T)
    ov=abs(np.dot(wq,mix[:,0].conj()*mix[:,1]))
    if controls=='full':O=orth(mix)
    elif controls=='one':O=orth(mix[:,:1])
    elif controls=='dephased':
        O=np.column_stack([orth(np.stack([base[:,i]*np.exp(s*1j*k*R) for s in [-1,1]],axis=1))
                            *([1,amp][i]/np.sqrt(1+amp*amp)) for i in range(2)])
    else:raise ValueError(controls)
    energy=2*np.sum((wq*k)[:,None]*abs(O)**2)
    density=(np.sqrt(wq)[:,None]*O)
    assert np.linalg.norm(density.conj().T@density,2)<=1+1e-12
    return (k,wq,O,float(energy),float(ov))

def tensors(model,t,r,blocks=200):
    k,w,g,_,_=model
    t,r=np.broadcast_arrays(t,r)
    shape=t.shape; t,r=t.ravel(),r.ravel()
    parts=[]
    common=(w*k)[:,None]*g
    for i in range(0,t.size,blocks):
        T=t[i:i+blocks,None]; R=r[i:i+blocks,None]
        z=k[None,:]*R
        p=np.exp(-1j*T*k)
        j0=spherical_jn(0,z);j1=spherical_jn(1,z)
        a,b=(p*j0)@common,(p*j1)@common
        at,bt=(p*j0*(-1j*k))@common,(p*j1*(-1j*k))@common
        ar,br=(p*(-j1*k))@common,(p*spherical_jn(1,z,derivative=True)*k)@common
        c=lambda x,y:np.sum(x.conj()*y,axis=1)
        rho=C*np.real(1j*(c(a,at)+c(b,bt)))
        pr=C*np.real(c(a,br)-c(b,ar))
        J0=C/2*np.real(-1j*(c(a,ar)+c(b,br))-c(a,bt)+c(b,at))
        pt=(rho-pr)/2
        Tk0=rho+pr-2*J0;Tk1=rho+pr+2*J0
        # Independent forms in the eigenspaces of alpha_r (already both spins).
        fp=a+1j*b;fm=a-1j*b
        t0=C*np.real(1j*c(fm,at+ar-1j*(bt+br)))
        t1=C*np.real(1j*c(fp,at-ar+1j*(bt-br)))
        assert max(np.max(abs(Tk0-t0)),np.max(abs(Tk1-t1)))<2e-16
        parts.append(np.array([rho,pr,J0,pt,Tk0,Tk1]))
    return np.concatenate(parts,axis=1).reshape((6,)+shape)

def ward(model,R):
    # Fourth-order centered differences in t and r.
    ts=np.linspace(-3,3,21);rs=R+np.linspace(-6,6,21)
    h=.002
    dd=lambda f:(-f(2*h)+8*f(h)-8*f(-h)+f(-2*h))/(12*h)
    T=tensors(model,ts,rs);dt=dd(lambda h:tensors(model,ts+h,rs));dr=dd(lambda h:tensors(model,ts,rs+h))
    energy=dt[0]+dr[2]+2*T[2]/rs
    mom=dt[2]+dr[1]+2*(T[1]-T[3])/rs
    return [float(np.max(abs(i)*rs**2)) for i in [energy,mom]]

def optical(model,R,T,N=145):
    x,w=roots_legendre(N)
    t=x*T
    Q0=tensors(model,t,R+t)[4];Q1=tensors(model,t,R-t)[5]
    val=[-4*np.pi*T*np.dot(w,(R+s*t)*q) for s,q in [(1,Q0),(-1,Q1)]]
    return val

def initial(model,R,dr=.08):
    end=max(1200,2*R+550)
    r=np.linspace(0,end,int(end/dr)+1)
    A=tensors(model,0.,r)
    M=cumulative_simpson(4*np.pi*r*r*A[0],x=r,initial=0)
    C=np.divide(2*M,r,out=np.zeros_like(r),where=r>0)
    return dict(E_integrated=float(M[-1]),mass_at_R=float(np.interp(R,r,M)),max_compact=float(max(C)),
                peak_r=float(r[np.argmax(C)]),flux_at_t0_max_scaled=float(max(abs(A[2])*r*r)),
                min_local_rho=float(np.min(A[0])),minimum_mass=float(min(M)))

def physical_case(R,ctrl='full',n=120,with_slice=False):
    m=make(R,n,controls=ctrl)
    t=tensors(m,0,R)
    I=lambda h:optical(m,R,h)[1]
    lens=[.15,.3,.5,.8,1.2,2.,4.]
    vals=[optical(m,R,h) for h in lens]
    out=dict(R=R,control=ctrl,energy=m[3],radial_overlap=m[4],point=t.tolist(),
             samples=list(zip(lens,vals)),ward=ward(m,R))
    if ctrl=='full':
        # The near pulse has one negative window; confirm the tested first crossing.
        x=brentq(I,.8,4.)
        mx=minimize_scalar(lambda h:-I(h),bounds=(.05,x),method='bounded',options={'xatol':1e-9})
        out.update(first_box_end=float(x),optimal_T=float(mx.x),max_ingoing_gain_per_G=float(-mx.fun))
    if with_slice:
        sl=initial(m,R);out['initial']=sl
        if ctrl=='full':
            out['weak_cap_pulse_gain_at_compactness_point_one']=out['max_ingoing_gain_per_G']*.1/sl['max_compact']
            out['weak_cap_margin_fraction']=out['weak_cap_pulse_gain_at_compactness_point_one']/np.sqrt(.9)
    return out

def gap_controls():
    R=200.
    k,w,_,_,_=make(R,180)
    roots,_=roots_legendre(180)
    b=np.exp(1-1/(1-roots*roots))
    z=np.r_[b,-.45*b]
    z/=np.sqrt(np.dot(w,z*z))
    def flat(T):
        x,ww=roots_legendre(120);u=2*T*x
        wave=np.exp(-1j*u[:,None]*k[None,:])
        v=wave@(w*z);v1=wave@(w*k*z)
        return -8*np.pi*C*T*np.dot(ww,np.real(v.conj()*v1))
    g=minimize_scalar(lambda T:-flat(T),bounds=(.05,.83),method='bounded')
    values=[]
    for R in [50.,100.,200.,400.,800.]:
        for L in [.35,.8,1.5]:
            x,ww=roots_legendre(140);t=L*x; rr=R-t
            W=(1-x*x)**4;Wp=-8*x*(1-x*x)**3/L
            H2=W/rr
            Hd=np.where(H2>0,(Wp/rr+W/rr**2)**2/(4*H2),0.)
            K0=.2;K1=sum((b**3-a**3)/3 for a,b in BINS);Km=sum(1/a-1/b for a,b in BINS)
            a0=np.sqrt(K0);ap=2*np.sqrt(K1)
            bb=np.sqrt(Km)/rr;bp=a0/rr+np.sqrt(Km)/rr**2
            lower=-C*L*(np.dot(ww,Hd)/8 + np.dot(ww,H2*(a0*bp+ap*bb+bb*bp)))
            stress=tensors(make(R,180),t,rr)[5]
            val=L*np.dot(ww,W*rr*stress)
            assert val>=lower-1e-12
            values.append([R,L,float(val),float(lower)])
    return dict(r_times_gain_asymptote=float(-g.fun),T_asymptote=float(g.x),band_bounds=values)

def main():
    seq=[physical_case(R,n=180,with_slice=True) for R in [50.,100.,200.,400.]]
    ctr=[physical_case(100.,c,n=180) for c in ['dephased','one']]
    ref=seq[1];conv=physical_case(100.,n=100,with_slice=True)
    errors=[abs(ref[key]-conv[key]) for key in ['energy','optimal_T','max_ingoing_gain_per_G']]
    for o in seq:
        assert max(o['point'][4:])<0
        assert max(o['ward'])<2e-12
        assert abs(o['energy']-o['initial']['E_integrated'])<5e-7
        assert abs(o['samples'][2][1][0]-o['samples'][2][1][1])<1e-12
    assert all(z<1e-6 for z in errors)
    return dict(series=seq,controls=ctr,convergence=errors,large_radius=gap_controls())
if __name__=='__main__':print(json.dumps(main(),indent=2))
