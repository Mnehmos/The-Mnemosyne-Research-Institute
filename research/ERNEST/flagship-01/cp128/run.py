import numpy as np,json
from scipy.special import spherical_jn
from scipy.optimize import minimize_scalar,minimize
from scipy.integrate import simpson
from numpy.polynomial.legendre import leggauss
Z=np.array([[0.,1.],[-1.,0.]]) # (-i) alpha_r in this radial convention
Ar=1j*Z
def setup(R,m,n,L):
    x,w=leggauss(n); p=(x+1)/2
    E=np.hypot(m,p); ap=np.sqrt((1+m/E)/2); am=np.sqrt((1-m/E)/2)
    K=np.arange(1,L+1)
    kap=np.r_[K,-K]; sign=np.sign(kap); g=2*np.abs(kap)
    ll=np.where(kap>0,abs(kap),abs(kap)-1)
    mm=np.where(kap>0,abs(kap)-1,abs(kap))
    def eval(r):
        a,b=spherical_jn(ll[:,None],r*p),spherical_jn(mm[:,None],r*p)
        ad,bd=spherical_jn(ll[:,None],r*p,derivative=True),spherical_jn(mm[:,None],r*p,derivative=True)
        # Evaluation rows for the physical fields, without factor r; dr derivative.
        pref=np.sqrt(2/np.pi)*p*np.sqrt(w/2)
        U=np.stack([a*ap,b*am*(-sign[:,None])],axis=1)*pref
        D=np.stack([ad*ap,bd*am*(-sign[:,None])],axis=1)*(pref*p)
        return U,D,U*E
    V,D,F=eval(R);W=np.concatenate([V,D,F],axis=1)
    us,sv,vh=np.linalg.svd(W,full_matrices=False)
    # No products discarded: V,D,F and E contributions all live in the six-dimensional frame.
    vv,dd,ff=np.split(us*sv[:,None,:],3,axis=1)
    normal=g/(4*np.pi)
    sym=lambda b:(b+b.swapaxes(-1,-2).conj())*.5
    rho=sym(vv.transpose(0,2,1)@ff)*normal[:,None,None]
    pressure=sym(vv.transpose(0,2,1)@Z@dd)*normal[:,None,None]
    j=sym(vv.transpose(0,2,1)@(-1j*dd+Ar@ff))*.5*normal[:,None,None]
    X=rho+j;Y=-pressure-j
    crossed=rho-pressure
    target=np.empty_like(vv)
    target[:,0]=m*vv[:,0]-kap[:,None]/R*vv[:,1]
    target[:,1]=-m*vv[:,1]-kap[:,None]/R*vv[:,0]
    assert np.max(abs(crossed-sym(vv.transpose(0,2,1)@target)*normal[:,None,None]))<3e-14
    # Standard all-mode signed gas check (truncation beyond turning angular order).
    gasrho=np.dot(w/2,p*p*E)/np.pi**2
    gaspressure=np.dot(w/2,p**4/E)/(3*np.pi**2)
    assert abs(np.trace(rho,axis1=1,axis2=2).sum()-gasrho)<2e-10
    assert abs(np.trace(pressure,axis1=1,axis2=2).sum()-gaspressure)<2e-10
    assert abs(np.trace(j,axis1=1,axis2=2).sum())<1e-12
    return p,E,g,vh,rho,pressure,j,X,Y,eval
def proj(K):
    w,u=np.linalg.eigh(K)
    P=(u*(w>1e-13)[:,None,:])@u.swapaxes(1,2).conj()
    return np.maximum(w,0).sum(),P
def trace(P,K):return np.einsum('bij,bji->',P,K).real
def solve(R,m,n,L,witness=False):
    p,E,g,vh,rho,pressure,j,X,Y,f=setup(R,m,n,L)
    a,G=proj(Y)
    if trace(G,Y-X)>=0:
        H=G;b=a;t=0.
    else:
        lim=minimize_scalar(lambda t:proj(Y+t*(Y-X))[0],bounds=(0,10),method='bounded',options={"xatol":1e-11})
        t=lim.x; b=lim.fun
        H0,H1=[proj(Y+u*(Y-X))[1] for u in (max(0,t-1e-7),t+1e-7)]
        v0,v1=[trace(h,Y-X) for h in (H0,H1)]
        if v0>=0:H=H0
        else:
            assert v1>0
            H=(v1*H0-v0*H1)/(v1-v0)
    y=trace(H,Y); x=trace(H,X)
    assert abs(y-b)<2e-8 and x<=y+1e-10
    row=dict(R=R,m=m,L=L,n=n,un=float(a),upper=float(b),X=float(x),Y=float(y),rho=float(trace(H,rho)),p=float(trace(H,pressure)),j=float(trace(H,j)),total_particles=float(np.einsum('b,bii',g,H).real),Efree=float(np.einsum('b,bin,bij,bjn,n',g,vh,H,vh,E,optimize=True).real))
    if witness:
        # Reconstruct full-sphere profile at this same inertial time; no field equations for gravity solved.
        zeta=.01;q=1/(8*np.pi*zeta*R*R)
        assert b>q
        _,H=proj(Y+(t+.035)*(Y-X))
        y=trace(H,Y);x=trace(H,X)
        assert y>max(q,x)
        row['witness_primal_X_Y']=[float(x),float(y)]
        row['Efree']=float(np.einsum('b,bin,bij,bjn,n',g,vh,H,vh,E,optimize=True).real)
        theta=q/(.5*(x+y))
        assert theta<1
        row['scale']=theta;row['q']=q
        vv=np.linspace(0,R+30,4*int(R+30)+1)
        def sample(r):
            V,D,F=f(r)
            F0,D0,E0=[a@vh.transpose(0,2,1) for a in (V,D,F)]
            a=np.einsum('bij,bjk,bik->b',F0,H,E0).real
            b=.5*np.einsum('bij,bjk,bik->b',(-1j*D0+Ar@E0),H,F0).real
            return [float(theta*g@a/(4*np.pi)),float(theta*g@b/(4*np.pi))]
        pr=np.array([sample(r) for r in vv])
        iR=int(R*4)
        assert abs(pr[iR,0]-theta*trace(H,rho))<1e-12 and abs(pr[iR,1]-theta*trace(H,j))<1e-12
        row['rgrid']=vv.tolist();row['profile']=pr.tolist()
        ids=np.where(vv<=R+1e-8)[0]
        for name,rr in [('rho',pr[:,0]),('rho_plus_j',pr.sum(axis=1))]:
            M2=2*zeta*4*np.pi
            v0=int(ids[-1]);y0=vv[:v0+1]
            row[name+'_inside_ratio']=float(M2*simpson(rr[:v0+1]*y0*y0,x=y0)/R)
            row[name+'_outward_ratios']=[float(M2*simpson(rr[v0:v0+int(4*dr)+1]*vv[v0:v0+int(4*dr)+1]**2,x=vv[v0:v0+int(4*dr)+1])/dr) for dr in (1,2,4,8,16,24)]
        row['rho_minus_abs_j_outward_ratios']=[
              float(8*np.pi*zeta*simpson((pr[iR:iR+4*dr+1,0]-abs(pr[iR:iR+4*dr+1,1]))*vv[iR:iR+4*dr+1]**2,x=vv[iR:iR+4*dr+1])/dr)
              for dr in (1,2,4,8,16,24)]
        gg=np.linspace(R,R+4,33);ss=np.array([sample(r) for r in gg])
        fine=8*np.pi*zeta*simpson((ss[:,0]-abs(ss[:,1]))*gg**2,x=gg)/4
        assert abs(fine-row['rho_minus_abs_j_outward_ratios'][2])<1e-4 and fine>2
        row['refined_4_outward_lower']=float(fine)
        row['Efree_scaled_compactness']=2*zeta*theta*row['Efree']/R
    return row
def with_energy(R,m,n,L):
    p,E,g,vh,rho,pr,j,X,Y,_=setup(R,m,n,L)
    zeta=.01; q=1/(8*np.pi*zeta*R**2); cap=2.
    J=(vh/E)@vh.transpose(0,2,1)
    C=np.linalg.inv(J)*(2*zeta*g/R)[:,None,None]
    def fun(y):
        t,s=y
        return t*q+s*cap+proj(Y-t*X-s*C)[0]
    opt=minimize(fun,[.25,q*.12],method='Powell',bounds=((0,4),(0,.1)),
                 options={'xtol':1e-11,'ftol':1e-12})
    assert opt.success
    return dict(R=R,m=m,q=q,upper=opt.fun,cap=cap,multipliers=opt.x.tolist(),ratio=opt.fun/q)
out={}
for mass in (0,.25,1):
    out[str(mass)]=[]
    for R in (12,25,35,50,80,128):
        h=solve(R,mass,max(50,R//2+24),int(R+35))
        z=solve(R,mass,max(72,R//2+38),int(R+50))
        assert abs(h['upper']-z['upper'])<1e-10
        out[str(mass)].append(z)
wi=[]
for R in (50,80):
    wi.append(solve(R,0,max(56,R//2+24),int(R+35),True))
en=[]
for R,m in ((35,0),(50,0),(80,0),(128,0),(50,.25),(80,.25)):
    en.append(with_energy(R,m,max(72,R//2+38),int(R+50)))
print(json.dumps(dict(local=out,witness=wi,energy_screen=en),indent=2))
