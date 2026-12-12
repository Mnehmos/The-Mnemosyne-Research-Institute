"""Fixed-scale-cycle, comoving positive-initial particle HF Bloch dynamics."""
import sys,json,itertools
from math import pi
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import root,minimize
from scipy.integrate import solve_ivp

class Gas:
    def __init__(self,C,m,zeta,nq=64,N=2,cut=.15,ff=.20):
        self.m=m;self.C=C;self.g=1.5*pi*zeta/N;self.N=N;self.zeta=zeta
        self.h=np.array([1.,-1.])[:,None]
        x,qw=roots_legendre(nq)
        self.k=(cut+(1-cut)*(1+x)/2)/C
        self.cut=cut
        wf=qw*(1-cut)/(2*C)*self.k**2/(2*pi*pi)
        self.occ=np.array([1.,ff])[:,None]
        self.w=self.occ*wf
        self.w0=np.stack([wf,wf])
        self.n0=self.w.sum()
        self.tcount=2*nq*3
    def phys(self,a):
        return self.k/a,self.w/a**3,self.n0/a**3
    def hamilton(self,a,s):
        p,w,n=self.phys(a)
        D,Y,Z=np.einsum('hj,hjk->k',w,s)
        g=self.g;M=self.m-2*g*Z;B=g*(2*self.N+1)*D;Yf=-2*g*Y
        U=np.stack([self.h*p-B,np.full(s.shape[:2],Yf),np.full(s.shape[:2],M)],axis=-1)
        return U,(p,w,n,D,Y,Z,M,B)
    def stress(self,a,s):
        U,(p,w,n,D,Y,Z,M,B)=self.hamilton(a,s)
        K=np.einsum('hj,hj,hj->',w,self.h*p,s[...,0])*self.N
        C=self.N*(Z**2+Y**2+(n*n+D*D)/2)+self.N**2*D*D
        ct=self.g*C
        rho=K+self.N*self.m*Z-ct
        P=K/3-ct
        E=np.linalg.norm(U,axis=-1)
        fade=1-np.divide(np.einsum('hjk,hjk->hj',U,s),E,
                        out=np.ones_like(E),where=E>1e-14)
        negf=np.einsum('hj,hj->',w,fade)/(2*n)
        cross_neg=np.einsum('hj,hj->',w,E-self.g*n<0)/n
        emin=float(min(np.min(E-self.g*n),self.continuum_emin(a,M,B,Y)))
        return dict(rho=rho,P=P,K=K,C=C,b=B,m=M,Y=Y,D=D,
                    neg_projection=negf,negative_frequency_volume=cross_neg,emin=emin)
    def continuum_emin(self,a,M,B,Y=0.):
        pmin,pmax=self.cut/(self.C*a),1./(self.C*a)
        ds=[]
        for h in [1.,-1.]:
            p_closest=np.clip(h*B,pmin,pmax)
            ds.append(np.hypot(np.hypot(M,Y),h*p_closest-B)-self.g*self.n0/a**3)
        return min(ds)
    def stationary(self,a,x0=None):
        p,w,n=self.phys(a)
        Bfac=self.g*(2*self.N+1)
        if self.g==0 or self.m==0:
            M=self.m
            B=Bfac*np.sum(w*self.h)
        else:
            def v(x):
                M,B=x;y=self.h*p-B;E=np.hypot(M,y);End=E**3
                Z=np.sum(w*M/E);D=np.sum(w*y/E)
                F=np.array([M-self.m+2*self.g*Z,B-Bfac*D])
                j=np.array([[1+2*self.g*np.sum(w*y*y/End),2*self.g*np.sum(w*M*y/End)],
                            [Bfac*np.sum(w*M*y/End),1+Bfac*np.sum(w*M*M/End)]])
                return F,j
            if x0 is None:x0=(self.m,0.)
            opt=root(lambda x:v(x)[0],x0,jac=lambda x:v(x)[1],tol=1e-11)
            if np.max(abs(v(opt.x)[0]))>1e-9:
                opt=root(lambda x:v(x)[0],(self.m,0.),jac=lambda x:v(x)[1],tol=1e-11)
            assert np.max(abs(v(opt.x)[0]))<1e-9
            M,B=opt.x
        U=np.stack([self.h*p-B,np.zeros((2,len(p))),np.full((2,len(p)),M)],axis=-1)
        S=U/np.linalg.norm(U,axis=-1)[...,None]
        return S,(M,B),self.continuum_emin(a,M,B)

def scale(t,T,C):
    if t>=T:return 1.,0.
    x=pi*t/T
    log=-np.log(C)*np.sin(x)**4
    return np.exp(log),-4*np.log(C)*np.sin(x)**3*np.cos(x)*pi/T

def run(C,m,zeta,T,nq=64,tol=2e-9,adiab=False,fm=.20):
    G=Gas(C,m,zeta,nq=nq,ff=fm)
    s0,_,Einit=G.stationary(1.)
    if Einit<0:return dict(C=C,m=m,zeta=zeta,T=T,nq=nq,init_full_energy=Einit,valid_initial=False)
    rho0=G.stress(1.,s0)['rho']
    yp=np.r_[s0.ravel(),[0.]*4]
    def rhs(t,y):
        a,H=scale(t,T,C)
        s=y[:G.tcount].reshape(s0.shape)
        U,_=G.hamilton(a,s)
        v=G.stress(a,s)
        ne=v['rho']+v['P']
        return np.r_[(2*np.cross(U,s,axis=-1)).ravel(),
                     [-3*H*ne,ne/a,max(ne,0)/a,max(-ne,0)/a]]
    end=T+max(2.,T/5)
    ivp=solve_ivp(rhs,(0,end),yp,method='DOP853',rtol=tol,atol=tol*.025,
                  dense_output=True,max_step=min(.75,T/60))
    assert ivp.success
    ts=np.unique(np.r_[np.linspace(0,T/2,281),np.linspace(T/2,T,281),np.linspace(T,end,121)])
    Y=ivp.sol(ts).T
    S=Y[:,:G.tcount].reshape(-1,*s0.shape)
    r=[G.stress(scale(t,T,C)[0],s) for t,s in zip(ts,S)]
    rho=np.array([z['rho'] for z in r]); nec=np.array([z['rho']+z['P'] for z in r])
    base=np.array([max(abs(v['rho']),abs(v['P']),1e-30) for v in r])
    pre=ts<=T/2+1e-12
    cyc=ivp.sol(T)[G.tcount:len(yp)]
    allx=Y[-1,G.tcount:len(yp)]
    initial_bare=np.stack([G.h*G.k,np.zeros(s0.shape[:2]),np.full(s0.shape[:2],m)],axis=-1)
    beta0=np.max(np.arccos(np.clip(np.einsum('ijk,ijk->ij',s0,initial_bare)/np.linalg.norm(initial_bare,axis=-1),-1,1)))
    delta=beta0+4*G.g*(G.N+1)*G.n0*T/2*sum(1/scale(t,T,C)[0]**3 for t in []) # exact upper computed below
    # Integral n <= n(max)*(T/2) is deliberately conservative.
    delta=beta0+4*G.g*(G.N+1)*G.n0*T*C**3/2
    turn=np.arcsin((C-1)/(C+1))
    analytic_bound=np.cos(turn+delta)-np.sin(delta)/3-4/(3*pi)*(1+1/G.N)*zeta if delta<=pi/2 else None
    if m==0:
        r_mass=max(np.max(abs(S-s0[None])),0)
        k0=G.stress(1.,s0)['K'];c0=G.stress(1.,s0)['C']
        er0=max(abs(z['rho']-(k0/scale(t,T,C)[0]**4-G.g*c0/scale(t,T,C)[0]**6)) for t,z in zip(ts,r))
        assert max(r_mass,er0)<1e-10
    else:r_mass=None;er0=None
    rows=dict(C=C,m=m,zeta=zeta,T=T,nq=nq,fminus=fm,valid_initial=True,init_full_energy=Einit,
              max_norm_error=float(np.max(abs(np.sum(S*S,axis=-1)-1))),
              work_error_relative=float(np.max(abs(rho-rho0-Y[:,G.tcount]))/max(abs(rho0),max(abs(rho)))),
              min_nec=float(nec.min()),min_nec_rel=float(np.min(nec/base)),t_min_nec=float(ts[np.argmin(nec)]),
              min_contraction_nec=float(nec[pre].min()),min_contraction_nec_rel=float(np.min((nec/base)[pre])),
              min_full_energy=float(min(a['emin'] for a in r)),frequency_at_nec_min=float(r[int(np.argmin(nec))]['emin']),peak_neg_projection=float(max(a['neg_projection'] for a in r)),
              peak_negative_frequency_volume=float(max(a['negative_frequency_volume'] for a in r)),
              cycle_null_total=float(cyc[1]),cycle_null_positive=float(cyc[2]),cycle_null_negative=float(cyc[3]),
              with_hold_null_total=float(allx[1]),with_hold_null_positive=float(allx[2]),with_hold_null_negative=float(allx[3]),
              turn_budget_delta=float(delta),analytic_contraction_nec_over_K_floor=analytic_bound,
              massless_mode_error=r_mass,massless_closed_rho_error=er0)
    if zeta==0:
        # Same free unitary, two initial occupation conventions, at a=1 outside cycle.
        # This does not use instantaneous vacuum subtraction during contraction.
        E0=np.hypot(G.k,m)
        pf=(1-np.sum(S[-1]*s0,axis=-1))/2
        particle_only=-2*G.N*np.sum(G.w0*G.occ*E0*pf)
        filled_sea_vac_subtracted=2*G.N*np.sum(G.w0*(1-G.occ)*E0*pf)
        assert abs(rho[-1]-rho[0]-particle_only)<1e-8
        assert particle_only<=1e-11 and filled_sea_vac_subtracted>=-1e-11
        rows.update(free_endpoint_particle_only_delta=float(particle_only),
                    free_endpoint_vacuum_plus_particles_delta=float(filled_sea_vac_subtracted))
    if adiab and m>0:
        mins=[];mE=[];phase_s=[]
        for t in np.linspace(0,T,65):
            a=scale(t,T,C)[0]
            s,_,em=G.stationary(a)
            st=G.stress(a,s);mins.append(st['rho']+st['P']);mE.append(em)
            y=ivp.sol(t)[:G.tcount].reshape(s0.shape)
            # Frozen-field diagnostic only, not time evolution or a conserved intervention.
            U,_=G.hamilton(a,y)
            V=U/np.linalg.norm(U,axis=-1)[...,None]
            cd=np.sum(y*V,axis=-1)[...,None]*V
            ss=G.stress(a,cd)
            phase_s.append((ss['rho']+ss['P'],ss['rho']-G.stress(a,y)['rho']))
        rows.update(adiabatic_min_nec=float(min(mins)),adiabatic_min_full_energy=float(min(mE)),
                    projection_diagnostic_max_work=float(max(abs(x[1]) for x in phase_s)))
    assert rows['max_norm_error']<1.e-6 and rows['work_error_relative']<1.e-6,rows
    return rows

if __name__=='__main__':
    kind=sys.argv[1]
    if kind=='weak':
        for z,m,T,C in itertools.product([0.,.04,.2,.8],[.025,.12,.5],[.6,4.,28.,110.],[2.,6.]):
            print(json.dumps(run(C,m,z,T)),flush=True)
    elif kind=='strong':
        for C,m,z,T in itertools.product([6.],[0.,.025,.12,.5],[2.,5.,9.,15.],[.8,5.,35.]):
            print(json.dumps(run(C,m,z,T)),flush=True)
    elif kind=='refine':
        cases=json.load(open(sys.argv[2]))
        for C,m,z,T in cases:
            for n,rt in [(96,4e-10),(144,3e-11)]:
                print(json.dumps(run(C,m,z,T,n,rt,adiab=True)),flush=True)
    else:raise ValueError(kind)
