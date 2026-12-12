"""First-Born shape matrices and finite-window positivity envelope."""
import os,sys,csv
import numpy as np
from scipy.integrate import cumulative_simpson,simpson
from scipy.special import eval_legendre,roots_legendre
from scipy.linalg import eigh
from scipy.optimize import minimize
from cp052_wave import modes,bump
pi=np.pi
def grid(T,step,lo=0):
    x=np.linspace(lo,T,2*int(np.ceil((T-lo)/(2*step)))+1)
    w=np.ones(x.size);w[1:-1:2]=4;w[2:-1:2]=2;w*=((x[1]-x[0])/3)
    return x,w
def shape(a,W,n):
    x=np.asarray(a)/W
    mask=(abs(x)<1); v=x[mask]; b,d=bump(v)
    z=np.zeros((*x.shape,n)); dz=z.copy()
    for j in range(n):
        p=eval_legendre(j,v)
        q=np.zeros_like(v) if j==0 else j*(eval_legendre(j-1,v)-v*p)/(1-v*v)
        z[mask,j]=b*p;dz[mask,j]=(d*p+b*q)/W
    return z,dz
def fields(t,r,W,n):
    fp,dp=shape(t+r,W,n);fm,dm=shape(t-r,W,n);r=np.asarray(r)[...,None]
    u=(fp-fm)/r
    return (dp-dm)/r,(dp+dm-u)/r
def kernel_setup(r,R,o):
    EL,l,g,h,gp,hp=modes(r,R,.22,.85)
    EH,u,j,k,jp,kp=modes(r,R,1.03,1.7)
    def kernel(t):
        zl=l*np.exp(-1j*EL*(t-o));zu=u*np.exp(1j*EH*(t-o))
        G,H,Gp,Hp=[a@zl for a in [g,h,gp,hp]]
        J,K,Jp,Kp=[a@zu for a in [j,k,jp,kp]]
        LA=.5*(J*(g@(EL*zl))+K*(h@(EL*zl))+(j@(EH*zu))*G+(k@(EH*zu))*H)
        LB=.5*(J*Hp-K*Gp+Kp*G-Jp*H)
        ia=cumulative_simpson(LA.real,x=r,initial=0)+1j*cumulative_simpson(LA.imag,x=r,initial=0)
        z=(LB-LA)/r
        ir=cumulative_simpson(z.real[::-1],x=-r[::-1],initial=0)[::-1]+1j*cumulative_simpson(z.imag[::-1],x=-r[::-1],initial=0)[::-1]
        return -1j*(r*ir/2-ia),LA,LB
    return kernel
def compute(W,N,T,R,dr,dt,o=0.,phases=72):
    r,wr=grid(R,dr,1e-5); t,wt=grid(T,dt,-T)
    kh=kernel_setup(r,R,o)
    M=np.zeros((N,N),complex); C=[]; posabs=0.; posphase=np.zeros(phases); contro=0.
    ph=np.exp(-2j*pi*np.arange(phases)/phases)
    for tt,ww in zip(t,wt):
        if ww==0: continue
        K,LA,LB=kh(tt); m=(abs(tt)+W+2*dr>=r)
        # Shape fields vanish beyond m. The kernel positivity comparison keeps all radii.
        p,q=fields(tt,r[m],W,N)
        w=wr[m]*4*pi*r[m]
        C.append(p.T@(w[:,None]*p)+q.T@(w[:,None]*q))
        z=w*K[m]
        M+=ww*(p.T@(z[:,None]*p)+q.T@(z[:,None]*q))
        posabs+=ww*max(abs(K))
        posphase+=ww*np.maximum(0,np.max((ph[:,None]*K).real,axis=1))
        contro=max(contro,abs(wr@LA))
    M=(M+M.T)/2;C=np.array(C); C=(C+C.transpose(0,2,1))/2
    xx,ww=roots_legendre(230); d=shape(xx*W,W,N)[1]
    E=d.T@((4*pi*W*ww)[:,None]*d)
    ca=[]
    for te,re in [(0.,.1),(1.,.1),(2.,.3)]:
        wvx,wvw=roots_legendre(300)
        for wing in [-1,1]:
            duration=te+T if wing==-1 else re
            lag=(wvx+1)*duration/2; rr=re-wing*lag
            ft,fr=fields(te-lag,rr,W,N); F=ft+wing*fr
            ca.append(F.T@((4*pi*rr*wvw*duration/2)[:,None]*F))
    O=np.array(ca)
    return dict(M=M,C=C,E=E,O=O,t=t,positive_any_sampled=float(posabs),positive_phase_sampled=float(max(posphase)/np.cos(pi/phases)),const=contro)
def optimize(data,N,nang=144):
    M=data['M'][:N,:N];C=data['C'][:,:N,:N]; E=data['E'][:N,:N]
    ts=data['t']
    # Independent finite-slice dual candidates. Each has nonnegative weights summing to one.
    radii=np.unique([int(np.argmin(abs(ts-x))) for x in np.linspace(-6,6,25)])
    pairs=[[int(len(ts)//2)]]+[[i] for i in radii]
    pairs += [[i,len(ts)-i-1] for i in radii]
    pairs += [[int(np.argmin(abs(ts-x))) for x in np.linspace(-h,h,13)] for h in [.5,1.,2.,4.,6.]]
    Ds=np.array([np.mean(C[p],axis=0) for p in pairs])
    Ds=Ds[np.linalg.eigvalsh(Ds)[:,0]>1e-9]; assert len(Ds)>0
    ls=[]; slack=1e9; witness=None; best=-1; sol=[]
    for i in range(nang):
        theta=2*pi*i/nang; Q=(M*np.exp(-1j*theta)).real
        for D in Ds:
            l,v=eigh(Q,D,subset_by_index=[N-1,N-1])
            a=v[:,0]; c= a@M@a; peak=np.max(np.einsum('i,tij,j->t',a,C,a)); 
            if abs(c)/peak>best:
                best=abs(c)/peak;witness=a/np.sqrt(peak)
            sol.append((float(l[0]),D))
        lb,Db=min(sol,key=lambda x:x[0]);sol.clear()
        ls.append(lb)
        slack=min(slack,np.linalg.eigvalsh((lb+1e-9)*Db-Q)[0])
    # A grid maximizer of a projection is within half a phase step.
    phase_bound=max(ls)/np.cos(pi/nang)
    assert slack>=-1e-9 and phase_bound>=best
    theta=np.angle(witness@M@witness); Q=(M*np.exp(-1j*theta)).real
    cm=C[np.unique(np.r_[np.arange(0,len(C),max(1,len(C)//241)),np.argmax(np.einsum('i,tij,j->t',witness,C,witness)),len(C)-1])]
    def ff(a):return -a@Q@a
    def cc(a):return 1-np.einsum('i,tij,j->t',a,cm,a)
    v=minimize(ff,witness,jac=lambda a:-2*Q@a,constraints=[dict(type='ineq',fun=cc,jac=lambda a:-2*(cm@a))],method='SLSQP',options={'maxiter':160,'ftol':1e-11})
    if np.all(np.isfinite(v.x)):
        a=v.x
        peak=np.max(np.einsum('i,tij,j->t',a,C,a))
        if peak>0 and abs(a@M@a)/peak>best:
            witness=a/np.sqrt(peak);best=abs(witness@M@witness)
    assert best <= phase_bound+5e-8
    w0=np.zeros(N);w0[0]=1/np.sqrt(E[0,0]);z0=w0@M@w0
    K0=np.max(np.einsum('i,tij,j->t',w0,C,w0))
    O=data['O'][:,:N,:N];los=np.einsum('i,tij,j->t',witness,O,witness)
    return [N,phase_bound,best,float(slack),float(abs(z0)),float(K0),float(witness@E@witness),*[float(c) for c in los],*[float(c) for c in witness]]
if __name__=='__main__':
    stage=sys.argv[1] if len(sys.argv)>1 else 'scan'
    cfg = [(w,27,100,.04,.04) for w in (1.,2.,4.,6.)] if stage=='scan' else [(w,T,R,d,d) for w in (2.,4.,6.) for T,R,d in [(32,128,.025),(40,152,.0175)]]
    with open(stage+'.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow('W T R dr dt positive_any_sampled positive_phase_sampled lapse_control N phase_upper witness psd_slack cp052_raw cp052_K witness_E optical_in0 optical_out0 optical_in1 optical_out1 optical_in2 optical_out2'.split()+['coef'+str(i) for i in range(13)])
        for pars in cfg:
            W,T,R,dr,dt=pars; N=13
            s=compute(W,N,T,R,dr,dt)
            np.savez_compressed(f'{stage}_{W:g}_{T}.npz',**s)
            for n in [5,9,13]:
                a=list(pars)+[s['positive_any_sampled'],s['positive_phase_sampled'],s['const']]+optimize(s,n)
                w.writerow(a+['']*(13-n));f.flush();print(a[:16],flush=True)
