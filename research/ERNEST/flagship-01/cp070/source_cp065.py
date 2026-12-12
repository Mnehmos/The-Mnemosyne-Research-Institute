"""Matrix-level and geometric checks for the parity-mixed EC slice."""
import json,math
import numpy as np
from scipy.integrate import solve_ivp,cumulative_simpson
from scipy.spatial.transform import Rotation

ID=np.eye(2,dtype=complex); Z=np.zeros_like(ID)
sig=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)
alpha=np.array([np.block([[Z,s],[s,Z]]) for s in sig])
beta=np.block([[ID,Z],[Z,-ID]])
g5=np.block([[Z,ID],[ID,Z]])
sigma=np.array([np.block([[s,Z],[Z,s]]) for s in sig])
def ip(U,M,V):return np.trace(U.conj().T@M@V)
M=1.;GN=1.;g=3*np.pi/2

def angular(v,vp,nh,r):
    a,b,c,d=v;ap,bp,cp,dp=vp
    S=np.einsum('i,ijk->jk',nh,sig)
    psi=np.r_[a*ID+b*S,c*ID+d*S]
    D=[]
    for k in range(3):
        skew=(sig[k]-nh[k]*S)/r
        D.append(np.r_[nh[k]*(ap*ID+bp*S)+b*skew,nh[k]*(cp*ID+dp*S)+d*skew])
    return psi,D

def currents(psi):
    return ip(psi,g5,psi).real,np.array([ip(psi,s,psi).real for s in sigma])

def checkstress(v,vp,nh,r,couple,boost=(0,0,0)):
    psi,D=angular(v,vp,nh,r)
    A0,A=currents(psi)
    # Equivalent torsion-free extrinsic connection can be held fixed and
    # nonzero: spatial boosts are Hermitian multiples of alpha_i.
    D=[D[k]+boost[k]*alpha[k]@psi for k in range(3)]
    H=-1j*sum(a@x for a,x in zip(alpha,D))+M*beta@psi
    H+=2*couple*(A0*g5-np.einsum('i,ijk->jk',A,sigma))@psi
    Dt=-1j*H
    DV=[Dt,*D]
    a2=A0*A0-A@A
    # Compute L directly from derivatives, independent of its on-shell form.
    L=-ip(psi,np.eye(4),Dt).imag-sum(ip(psi,a,b).imag for a,b in zip(alpha,D))-M*ip(psi,beta,psi).real-couple*a2
    G=[np.eye(4),*[-a for a in alpha]]
    eta=np.diag([1.,-1.,-1.,-1.])
    T=np.array([[-.5*(ip(psi,G[i],DV[j]).imag+ip(psi,G[j],DV[i]).imag)-eta[i,j]*L
                 for j in range(4)]for i in range(4)])
    return psi,Dt,T,L,A0,A,a2

def random_checks():
    rng=np.random.default_rng(65072);err=dict(curr=0.,trace=0.,stress=0.,rot=0.,null=0.,closure=0.,fierz=0.,ward=0.,axial_ward=0.,boost=0.)
    def rec(k,delta):err[k]=max(err[k],float(np.max(np.abs(delta))))
    NN=600
    for i in range(NN):
        cf=g if i%2==0 else -g
        x=rng.normal(size=(2,4))+1j*rng.normal(size=(2,4))
        v,vp=.35*x
        r=.4+3*rng.random()
        nh=np.array([0.,0.,1.])
        O=Rotation.random(random_state=rng).as_matrix();nr=O@nh
        psi,dt,T,L,A0,A,a2=checkstress(v,vp,nh,r,cf)
        a,b,c,d=v;x1,x2,x3,x4=vp
        pr=2*np.imag(np.conj(a)*x4+np.conj(b)*x3+np.conj(c)*x2+np.conj(d)*x1)
        q=2*M*(abs(a)**2+abs(b)**2-abs(c)**2-abs(d)**2)+4/r*np.imag(np.conj(a)*d+np.conj(c)*b)
        rec('curr',[A0-4*np.real(np.conj(a)*c+np.conj(b)*d),A[2]-4*np.real(np.conj(a)*b+np.conj(c)*d),A[0],A[1]])
        T0=checkstress(v,vp,nh,r,0)[2]
        rec('stress',T-T0-cf*a2*np.eye(4));rec('trace',[T[0,0]-T[3,3]-q,T0[3,3]-pr,L-cf*a2])
        T2=checkstress(v,vp,nr,r,cf)[2]
        S=np.eye(4);S[1:,1:]=O
        rec('rot',T2-S@T@S.T)
        for pm in [-1.,1.]:
            k=np.r_[1.,pm*nh];rec('null',k@(T-T0)@k-2*cf*a2)
        bi=checkstress(v,vp,nh,r,cf,[.13,.13,-.18])[2];rec('boost',bi-T)
        rec('closure',np.r_[dt[0,1],dt[1,0],dt[2,1],dt[3,0]])
        # Independent local vector and axial Ward checks from the full jets.
        _,D=angular(v,vp,nh,r)
        Vdiv=2*(ip(psi,np.eye(4),dt).real+sum(ip(psi,a,b).real for a,b in zip(alpha,D)))
        Adiv=2*(ip(psi,g5,dt).real+sum(ip(psi,s,b).real for s,b in zip(sigma,D)))
        source=(2j*M*ip(psi,beta@g5,psi)).real
        rec('ward',Vdiv);rec('axial_ward',Adiv-source)
        for p in psi.T:
            V0=np.vdot(p,p).real
            V=np.array([np.vdot(p,a@p).real for a in alpha])
            X0=np.vdot(p,g5@p).real
            X=np.array([np.vdot(p,a@p).real for a in sigma])
            rec('fierz',[V0*X0-V@X, V0*V0-V@V+X0*X0-X@X])
    assert max(err.values())<1.0e-11,err
    controls=dict()
    for key,v in {'parity_even':[1,0,0,1j],'parity_odd':[0,1,1j,0],
                  'timelike':[1,0,1,0],'spacelike':[1,1,0,0]}.items():
        _,_,T,L,A0,A,a2=checkstress(v,[0]*4,np.array([0.,0.,1.]),1.,g)
        controls[key]=dict(A0=A0,Ar=A[-1],A2=a2)
    assert controls['parity_even']['A2']==controls['parity_odd']['A2']==0
    assert controls['timelike']['A2']==16 and controls['spacelike']['A2']==-16
    return dict(cases=NN,max_errors=err,controls=controls)

def step(x):
    if x<=0:return 0.
    if x>=1:return 1.
    a,b=np.exp(-1/x),np.exp(-1/(1-x));return a/(a+b)
def stepd(x):
    if not 0<x<1:return 0.
    w=step(x)
    return w*(1-w)*(1/x**2+1/(1-x)**2)
def shell(r,R):
    x=r/R
    a,b=(x-.8)/.17,(1.10-x)/.07
    f,s=step(a),step(b)
    phi=np.pi/2*f*s
    phip=np.pi/2*(stepd(a)/.17*s-f*stepd(b)/.07)/R
    return np.sin(phi),np.cos(phi),np.cos(phi)*phip
def dens(r,R):
    x=r/R
    if x>=1.15:return 0.
    return np.exp(1-x*x)*(3-2*x*x)/(8*np.pi*GN*R*R)*(1-step((x-1.05)/.10))**2

def family(R,X0,z0,kind):
    pu=kind=="timelike_attractive"
    coupling=-g if pu else g
    k0=.5
    def ph(r,y):
        chi,_,_=shell(r,R)
        if pu:
            return [dens(r,R)/(4*k0*X0)-M*(1-k0**2)/(2*k0)-np.sin(2*y[0])/r+4*g*k0*X0*chi**2]
        return [dens(r,R)/(4*X0)-M*np.cos(2*y[0])+4*g*X0*chi**2]
    def shot(r):
        def run(a,b):
            return solve_ivp(lambda rr,qq:ph(rr,qq),(R,a),[0.],method='DOP853',max_step=R/b,rtol=3e-13,atol=5e-14,dense_output=True).sol
        lo=run(.8*R,400);hi=run(1.1*R,400)
        return np.array([lo(x)[0] if x<R else hi(x)[0] for x in r])
    rs=np.linspace(.8*R,1.10*R,301);th=shot(rs)
    max_res=0.
    for r,t in zip(rs,th):
        chi,co,dchi=shell(r,R);dt=ph(r,[t])[0]
        a=math.sqrt(X0)*chi*np.cos(t);b=math.sqrt(X0)*chi*np.sin(t)
        ap=math.sqrt(X0)*(dchi*np.cos(t)-chi*np.sin(t)*dt)
        bp=math.sqrt(X0)*(dchi*np.sin(t)+chi*np.cos(t)*dt)
        if pu:
            v,vp=[a,1j*b,k0*a,1j*k0*b],[ap,1j*bp,k0*ap,1j*k0*bp]
        else:
            v,vp=[a,a,1j*b,1j*b],[ap,ap,1j*bp,1j*bp]
        _,_,TT,_,_,_,x=checkstress(v,vp,np.array([0.,0.,1.]),r,coupling,[.2,.2,-.1])
        den=dens(r,R)
        Sden=co*co*den
        max_res=max(max_res,abs(TT[0,0]+Sden-den),abs(TT[0,3]))
    assert max_res<3e-14
    p=ph(R,[0.])[0];a=np.sqrt(X0)
    if pu:
        v=[a,0.,k0*a,0.];vp=[0.,1j*a*p,0.,1j*k0*a*p]
    else:
        v=[a,a,0.,0.];vp=[0.,0.,1j*a*p,1j*a*p]
    TT=checkstress(v,vp,np.array([0.,0.,1.]),R,coupling)[2]
    T0=checkstress(v,vp,np.array([0.,0.,1.]),R,0)[2]
    d1=8*np.pi*R*R*TT[0,0];p1=8*np.pi*R*R*TT[3,3];k1=d1+p1
    K0=8*np.pi*R*R*(T0[0,0]+T0[3,3])
    Topp=checkstress(v,vp,np.array([0.,0.,1.]),R,-coupling)[2]
    KO=8*np.pi*R*R*(Topp[0,0]+Topp[3,3])
    z=(d1-p1)/2
    assert abs(z-z0)<1e-12 and abs(d1-1)<1e-12
    runs=[]
    for N in (1800,7200,28800):
        rr=np.linspace(0,1.2*R,N+1)
        den=np.array([dens(r,R) for r in rr])
        u=cumulative_simpson(8*np.pi*rr**2*den,x=rr,initial=0)
        q=np.divide(u,rr,out=np.zeros_like(u),where=rr>0)
        X=np.array([X0*shell(r,R)[0]**2 for r in rr])
        off=cumulative_simpson(8*np.pi*rr**2*(16*k0*k0 if pu else 16)*g*X**2,x=rr,initial=0)
        qr=np.interp(R,rr,q)
        far=(abs(rr/R-1)>=.025)
        runs.append(dict(N=N,qR=float(qr),qmax=float(q.max()),round_no_trap_margin_away=float(1-q[far].max()),
                         vacuum_2M_over_R=float(u[-1]/R),off_qR=float(qr+np.interp(R,rr,off)/R)))
    return dict(kind=kind,R=R,X0=X0,phase_slope=p,z=z,d=d1,j=-TT[0,3],K_both=k1,K0_same_jets=K0,Kopposite_same_jets=KO,
                n_theta_plus=2*(z-1)/R**2,theta_minus=-4/R,affine_ingoing_theta_deriv=(-8-k1)/R**2,
                matrix_slice_residual=max_res,radial=runs)

if __name__=='__main__':
    ret=dict(matrix=random_checks(),
             low_attractive=family(10*np.sqrt(2)/9,3/(40*np.pi),10/9,'timelike_attractive'),
             spacelike_opposite_sign=family(5/(3*np.sqrt(2)),1/(20*np.pi),10/9,'spacelike_opposite_sign'),
             high_previolates_free_nec=family(6*np.sqrt(2),1/(72*np.pi),6.,'timelike_attractive'))
    print(json.dumps(ret,indent=2))
