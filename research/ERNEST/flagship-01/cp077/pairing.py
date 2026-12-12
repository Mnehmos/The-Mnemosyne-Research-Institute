import json
import numpy as np
from scipy.linalg import eigh
from wick import ETA,ops,wick,fock
from pauli import moments
from source_cp065 import beta

def pterm(K,Q):
    return sum(e*np.vdot(K,a@K@a.T).real for e,a in zip(ETA,Q))
def cstate(F,K,Q):
    C=wick(F,Q)[0]
    return C+pterm(K,Q)
def fock_checks():
    rng=np.random.default_rng(77102);out=[]
    for N in (1,2):
        D=4*N;Q,al,B,Kax=ops(N)
        V=-fock(N)
        n=2**D;o=np.arange(n)
        c=[]
        for j in range(D):
            A=np.zeros((n,n));sel=o[(o&(1<<j))!=0]
            row=sel^(1<<j)
            A[row,sel]=np.array([(-1)**int(v&(2**j-1)).bit_count() for v in sel]);c.append(A)
        c=np.array(c);cd=c.transpose(0,2,1)
        errs={k:0. for k in ('C','anomalous_antisym','boost_flux','kinetic_euler','vector_Ward','axial_Ward','HFB_normal_contraction','HFB_anomalous_contraction')}
        delta=[]
        for _ in range(20):
            V0=rng.normal(size=(D,D))+1j*rng.normal(size=(D,D))
            U,_=np.linalg.qr(V0)
            op=np.einsum('ia,ijk->ajk',U,cd,optimize=True)
            psi=np.zeros(n,complex);psi[0]=1
            for k in range(0,D,2):
                t=rng.uniform(.015,1.44);z=rng.uniform(-np.pi,np.pi)
                psi=np.cos(t)*psi+np.exp(1j*z)*np.sin(t)*(op[k]@(op[k+1]@psi))
            assert abs(np.vdot(psi,psi)-1)<1e-12
            pc=c@psi;pd=cd@psi
            F=(pc.conj()@pc.T).T
            K=pd.conj()@pc.T
            E=-np.vdot(psi,V@psi).real
            A=pterm(K,Q)
            d=c@(V@psi)-(V@pc.T).T
            WC,S,*_=wick(F,Q)
            pairmat=sum(e*a@K@a.T for e,a in zip(ETA,Q))
            h=-S@pc+2*pairmat@pd
            ov=lambda a,b:np.vdot(a,b)
            def ck(k,v):errs[k]=max(errs[k],float(np.max(np.abs(v))))
            ck('C',E-(WC+A))
            ck('anomalous_antisym',K+K.T)
            ck('kinetic_euler',ov(pc,d)+2*E)
            ck('vector_Ward',ov(pc,d).imag)
            ck('axial_Ward',ov(pc,Kax@d).imag)
            ck('boost_flux',[ov(pc,q@d).real for q in al])
            ck('HFB_normal_contraction',pc.conj()@(d-h).T)
            ck('HFB_anomalous_contraction',pd.conj()@(d-h).T)
            delta.append(A)
        assert max(errs.values())<7e-13,errs
        out.append(dict(N=N,cases=20,residuals=errs,pair_correction_range=[min(delta),max(delta)]))
    return out

def coeff(m):
    e=moments(m)
    return float(3+np.sqrt(1+8*e*e)),e

def caps(m,N,zeta):
    sc,e=coeff(m);s=np.sqrt(1-e*e)
    # Exact one flavor; safe N>=2 coherent cap with sum W count nmax.
    f1=sc/4
    coherent=sc/(4*N)+s*s/(1+s)
    per=f1 if N==1 else coherent
    u=max(f1,sc/8+s*s/(1+s))
    return dict(N=N,m=m,eta=e,ell_over_c=sc,frac_1=f1,frac_N=per,universal_frac=u,
                mu_universal=u*zeta/(2*np.pi))

def analytic_audit():
    rng=np.random.default_rng(77218);out=[]
    for m in (0.,.01,.25,1.,4.,40.):
        for N in (1,2,4):
            Q,*_=ops(N);eta=moments(m);c=1/(12*np.pi*np.pi)
            Ws=c*(np.eye(4)+eta*beta)
            WW=np.tile(Ws.diagonal().real,N);root=np.sqrt(WW);D=4*N
            A=sum(e*np.kron(q,q) for e,q in zip(ETA,Q))
            v=np.kron(root,root); num=(v[:,None]*A)*v[None,:]
            metric=((WW[:,None]+WW[None,:])/2).ravel()
            idx=np.array(np.triu_indices(D,1)).T
            S=np.zeros((D*D,len(idx)))
            for j,(k,l) in enumerate(idx):
                S[k*D+l,j]=1/np.sqrt(2);S[l*D+k,j]=-1/np.sqrt(2)
            Ev=eigh(S.T@num@S,S.T@(metric[:,None]*S),eigvals_only=True)[-1]
            sc,eta=coeff(m)
            assert abs(Ev-c*sc)<2e-14, (m,N,Ev,c*sc)
            cap=caps(m,N,.01);worst=-1.;err=0.;tw=0.
            for _ in range(150):
                a=rng.normal(size=(D,D))+1j*rng.normal(size=(D,D));U,_=np.linalg.qr(a)
                q=np.repeat(rng.beta(.7,1.5,D//2),2)
                b=np.sqrt(q[0::2]*(1-q[0::2]))*np.exp(1j*rng.uniform(0,2*np.pi,D//2))
                Y=np.zeros((D,D),complex)
                for j,w in enumerate(b):Y[2*j,2*j+1]=w;Y[2*j+1,2*j]=-w
                X=(U*q)@U.conj().T;Y=U@Y@U.T
                er=(np.r_[np.c_[X,Y],np.c_[Y.conj().T,np.eye(D)-X.T]])
                err=max(err,np.max(abs(er@er-er)))
                F=(root[:,None]*X)*root;K=(root[:,None]*Y)*root
                C=cstate(F,K,Q);n=np.trace(F).real
                worst=max(worst,C/(n*(4*N*c)))
                assert C<=cap['frac_N']*4*N*c*n+1e-13
                assert pterm(K,Q)<=Ev*np.dot(WW,np.sum(abs(Y)**2,axis=1))+1e-13
            assert err<3e-14
            out.append(dict(**cap,pair_spectral_eigen_over_c=Ev/c,observed_max_fraction=worst,generalized_projector_error=err))
    return out
def dilute():
    out=[]
    for m in (0.,.25,1.,4.):
        sc,e=coeff(m);c=1/(12*np.pi*np.pi);W=c*np.array([1+e,1-e])
        J=np.array([[3*W[0],np.sqrt(W.prod())],[np.sqrt(W.prod()),3*W[1]]])
        E,V=np.linalg.eigh(J)
        f=V[:,-1]/np.sqrt(W)
        f/=np.linalg.norm(f)
        Q=ops(1)[0];vals=[]
        for eps in (.1,.025,.005,.001):
            y=eps*f
            x=2*y*y/(1+np.sqrt(1-4*y*y))
            F=np.diag(np.repeat(W*x,2))
            K=np.kron(np.diag(W*y),np.array([[0.,1.],[-1.,0.]]))
            cn=cstate(F,K,Q)/np.trace(F).real
            vals.append([eps,cn/(4*c),np.trace(F).real/(4*c)])
            assert cn<=c*sc+2e-13
        assert abs(vals[-1][1]-sc/4)<2e-6
        out.append(dict(m=m,exact_fraction=sc/4,approx=vals))
    return out
if __name__=='__main__':
 print(json.dumps(dict(fock=fock_checks(),normalization=analytic_audit(),dilute=dilute()),indent=2))
