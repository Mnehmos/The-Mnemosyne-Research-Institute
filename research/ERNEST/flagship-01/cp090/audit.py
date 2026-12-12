import json
import numpy as np
from scipy.special import spherical_jn, roots_legendre
from scipy.linalg import eigh
from scipy.integrate import cumulative_simpson, quad
from scipy.fft import ifft, next_fast_len

LAMBDA=1.2
T=.58
A0=np.sqrt(quad(lambda k:np.sin(2*k*T)**2/k,0,LAMBDA)[0])/(2*np.pi)

def time_rows(R,k,w,nt=32):
    u,wt=roots_legendre(nt)
    t=T*u;r=R+t
    z=r[:,None]*k;ph=np.exp(-1j*t[:,None]*k)
    f=spherical_jn(0,z)-1j*spherical_jn(1,z)
    df=spherical_jn(0,z,derivative=True)-1j*spherical_jn(1,z,derivative=True)
    X=np.sqrt(R*T*wt*r)[:,None]*np.sqrt(w*k)[None,:]*ph*f
    Y=np.sqrt(R*T*wt*r)[:,None]*np.sqrt(w*k)[None,:]*ph*1j*k*(df-1j*f)
    return X,Y

def eig(X,Y):
    # Re(X^*Y) bilinear as a real concatenated Gram operator.
    U=np.r_[X.real,X.imag].T
    V=np.r_[Y.real,Y.imag].T
    P=np.c_[U,V];K=P.shape[1]//2
    G=P.T@P
    v,W=eigh(G)
    f=v>max(v)*8e-16
    Q=W[:,f]*np.sqrt(v[f])
    R=-(Q[:K].T@Q[K:]+Q[K:].T@Q[:K])/(2*np.pi)
    eig,VV=eigh(R,subset_by_index=[R.shape[0]-1,R.shape[0]-1])
    fvec=P@((W[:,f]/np.sqrt(v[f]))@VV[:,0])
    assert abs(np.linalg.norm(fvec)-1)<2e-7
    return float(eig[0]),fvec,np.sum(f)

def reduced(R,k,w):
    a=np.where(k*R>=1,1/np.sqrt(k),0.)
    b=np.sin(2*k*T)/np.sqrt(k)
    S=np.c_[a*np.cos(k*R),a*np.sin(k*R),b*np.cos(k*R),b*np.sin(k*R)]*np.sqrt(np.broadcast_to(w,k.shape))[:,None]
    G=S.T@S
    l,W=eigh(G);Q=W*np.sqrt(l)
    H=-(Q[:2].T@Q[2:]+Q[2:].T@Q[:2])/np.pi
    eigv,V=eigh(H)
    vec=S@((W/np.sqrt(l))@V[:,-1])
    return float(eigv[-1]),vec

def action(X,Y,v):
    return float(-np.real(np.vdot(X@v,Y@v))/np.pi)

def mass(R,k,w,v):
    g=v/np.sqrt(w*k)
    n=next_fast_len(len(k)*22)
    r=2*np.pi*np.arange(n//2)/(n*w)
    keep=r<=min(4.5*R,0.96*np.pi/w)
    r=r[keep]
    def st(a):
        return ifft(np.pad(a,(0,n-len(a))))[:len(r)]*n*w*np.exp(.5j*w*r)
    z,zm,zp=st(g),st(g/k),st(k*g)
    A=np.divide(z.imag,r,out=np.zeros_like(r),where=r>0)
    B=np.divide(zm.imag,r*r,out=np.zeros_like(r),where=r>0)-np.divide(z.real,r,out=np.zeros_like(r),where=r>0)
    Ae=np.divide(zp.imag,r,out=np.zeros_like(r),where=r>0)
    Be=np.divide(z.imag,r*r,out=np.zeros_like(r),where=r>0)-np.divide(zp.real,r,out=np.zeros_like(r),where=r>0)
    rho=(A*Ae+B*Be)/(2*np.pi**2)
    M=cumulative_simpson(4*np.pi*r*r*rho,x=r,initial=0)/2
    m=np.divide(2*M,r,out=np.zeros_like(r),where=r>0)
    # Exact free energy is 2; this is a positive-energy-proportional mass ledger
    # in the prescribed-density comparator, not the normalization to particle number.
    return dict(at_R=float(np.interp(R,r,M)),at_2R=float(np.interp(2*R,r,M)),
                tail_sampled=float(M[-1]),r_end=float(r[-1]),maxcomp=float(max(m)),
                min_mass=float(min(M)),abscomp=float(max(abs(m))),shell_drop=float(np.interp(R-2*T,r,M)-np.interp(R+2*T,r,M)),r_peak=float(r[np.argmax(m)]),g_norm=float(w*np.dot(g,g)))

def local_shell(R,k,w,v):
    x,wx=roots_legendre(44); rr=R+2*T*x
    g=v/np.sqrt(w*k)
    ans=0.
    for i in range(0,len(rr),8):
        r=rr[i:i+8]; z=r[:,None]*k[None,:]
        a=np.sin(z)@(w*g)
        b=np.sin(z)@(w*g/k)/r-np.cos(z)@(w*g)
        ae=np.sin(z)@(w*k*g)
        be=np.sin(z)@(w*g)/r-np.cos(z)@(w*k*g)
        ans-=2*T*np.dot(wx[i:i+8],a*ae+b*be)/np.pi
    return float(ans)

def row(R,fac,nt=32,get_mass=True):
    n=max(300,int(R*LAMBDA*fac))
    w=LAMBDA/n
    k=(np.arange(n)+.5)*w
    X,Y=time_rows(R,k,w,nt)
    val,v,rank=eig(X,Y)
    red,trial=reduced(R,k,w)
    frac=float(np.dot(v[k<min(.07,LAMBDA)],v[k<min(.07,LAMBDA)]))
    data=dict(R=R,n=n,cap=nt,rank=int(rank),R_gain_per_GE=val,
              log_scaled=val/np.sqrt(np.log(R*LAMBDA)),rank4=red,
              trial_full=action(X,Y,trial),direct_error=abs(action(X,Y,v)-val),
              soft_E_frac=frac)
    if get_mass:
        m=mass(R,k,w,v)
        loc=local_shell(R,k,w,v)
        data.update(mass=m,local_shell_drop=loc,local_shell_error=abs(val-loc),weak_ratio=.1*(val/R)/(m['maxcomp']*np.sqrt(.9)),weak_abs_ratio=.1*(val/R)/(m['abscomp']*np.sqrt(.9)),shell_drop_error=abs(m['shell_drop']-val))
    return data

def control():
    R=96.;n=180
    x,w=roots_legendre(n)
    k=.1+(x+1)*(LAMBDA-.1)/2
    w=w*(LAMBDA-.1)/2
    X,Y=time_rows(R,k,w)
    L,v,_=eig(X,Y)
    # Independent dense Hermitian real feature Gram.
    A=-(X.conj().T@Y+Y.conj().T@X).real/(2*np.pi)
    d=float(eigh(A,subset_by_index=[len(k)-1,len(k)-1],eigvals_only=True)[0])
    return dict(R=R,value=L/R,
                dense_diff=abs(L-d),direct_error=abs(action(X,Y,v)-L))

def main():
    cases=[row(R,3.8) for R in [48.,96.,256.,1024.,4096.,16384.,32768.]]
    cv=[row(R,5.2,40,False) for R in [96.,1024.,16384.]]
    err=max(abs(x['R_gain_per_GE']-next(y['R_gain_per_GE'] for y in cases if y['R']==x['R'])) for x in cv)
    # The smallest cases use same-frequency acceptance; at large R
    # compare converged sampling at unequal midpoint steps.
    assert err<.001
    cc=control();assert cc['dense_diff']<1e-12
    return dict(T=T,upper=LAMBDA,predicted_constant=A0,cases=cases,convergence=cv,max_convergence=err,control=cc)
if __name__=='__main__':print(json.dumps(main(),indent=2))
