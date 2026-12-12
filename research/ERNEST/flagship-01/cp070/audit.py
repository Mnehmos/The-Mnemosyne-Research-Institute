import json
import numpy as np
from scipy.integrate import cumulative_simpson, simpson
from scipy.special import spherical_jn as j
from scipy.special import roots_legendre
from source_cp065 import checkstress, g

def grid(n,L,m):
    x,w=roots_legendre(n);p=(1+x)*L/2
    E=np.hypot(p,m);dw=w*L/2*p*p/(2*np.pi**2)
    a=np.sqrt((E+m)/(2*E));b=np.sqrt((E-m)/(2*E))
    return p,E,dw,a,b

def matrices(R,gd):
    p,E,dw,a,b=gd
    s=np.sqrt(dw/(2*E))
    x=j(0,R*p);y=j(1,R*p)
    return np.array([x*a,y*b])*s,np.array([x*b,y*a])*s

def optimal(R,gd,indep=False):
    F,O=matrices(R,gd)
    Qf,Rf=np.linalg.qr(F.T,mode='reduced')
    Qo,Ro=np.linalg.qr(O.T,mode='reduced')
    U,s,V=np.linalg.svd(Rf@Ro.T)
    f=Qf@U[:,0]/np.sqrt(2);o=Qo@V[0]/np.sqrt(2)
    C=2*s[0]; off=4*np.dot(F@f,O@o)
    assert abs(C-off)<2e-14*max(C,1)
    if indep:
        Cd=2*np.linalg.svd(F.T@O,compute_uv=False)[0]
        det=np.linalg.det(F@F.T)*np.linalg.det(O@O.T)
        t=np.trace((F@F.T)@(O@O.T))
        Ca=2*np.sqrt((t+np.sqrt(max(0,t*t-4*det)))/2)
        assert abs(C-Cd)+abs(C-Ca)<3e-14
        rng=np.random.default_rng(7070)
        for _ in range(12):
            v,w=rng.normal(size=(2,gd[0].size))
            assert abs(4*np.dot(F@v,O@w))<=C*(v@v+w@w)+1e-14
    return C,f,o

def profiles(rs,gd,f,o):
    p,E,dw,a,b=gd; W=np.sqrt(dw/(2*E))
    J0=j(0,np.outer(rs,p));J1=j(1,np.outer(rs,p))
    D0=j(0,np.outer(rs,p),True)*p;D1=j(1,np.outer(rs,p),True)*p
    v=np.array([J0@(W*a*f),J1@(W*a*o),J0@(W*b*o),J1@(W*b*f)]).T
    vp=np.array([D0@(W*a*f),D1@(W*a*o),D0@(W*b*o),D1@(W*b*f)]).T
    fv=np.array([J0@(W*E*a*f),J1@(W*E*a*o),J0@(W*E*b*o),J1@(W*E*b*f)]).T
    a,b,c,d=v.T;ap,bp,cp,dp=vp.T
    A=4*(a*c+b*d)
    H=2*np.sum(v*fv,axis=1)
    P=2*(a*dp-b*cp+c*bp-d*ap)
    return v,vp,A,H,P

def compute(R,L,n,N,m=1.):
    gd=grid(n,L,m); C,f,o=optimal(R,gd,n==192)
    if m!=1:return C
    rs=np.unique(np.r_[np.linspace(0,4*R+12,N+1),R])
    p,E,dw,_,_=gd
    v,vp,A,H,P=profiles(rs,gd,f,o)
    i=np.searchsorted(rs,R)
    assert abs(A[i]-C)<1e-13
    Z=np.array([1,1j,1,1j])
    T=checkstress(v[i]*Z,vp[i]*Z,[0.,0.,1.],R,-g)[2]
    assert np.max(abs(np.array([H[i]-g*A[i]**2,P[i]-g*A[i]**2,0])-T[[0,3,0],[0,3,3]]))<1e-13
    B=cumulative_simpson(8*np.pi*rs**2*H,x=rs,initial=0)
    D=cumulative_simpson(8*np.pi*rs**2*g*A*A,x=rs,initial=0)
    BR=simpson(8*np.pi*rs[:i+1]**2*H[:i+1],x=rs[:i+1])/R
    DR=simpson(8*np.pi*rs[:i+1]**2*g*A[:i+1]**2,x=rs[:i+1])/R
    assert D[i]>=0
    S=8*np.pi*R*R
    quadratic=lambda l,f: [float(x.real) for x in np.roots([f,-l,1.]) if abs(x.imag)<1e-10 and x.real>0]
    out=[]
    F=S*g*A[i]**2; H0=S*H[i]; K0=S*(H[i]+P[i])
    for tag,energies in [('qR=1',quadratic(BR,DR)),('dR=1',quadratic(H0,F))]:
        for x in sorted(energies):
            q=np.divide(x*B-x*x*D,rs,out=np.zeros_like(rs),where=rs>0)
            K=x*K0-2*F*x*x
            out.append(dict(gate=tag,Efree=x,qR=BR*x-DR*x*x,min_q=float(q.min()),max_q=float(q.max()),
                            dR=H0*x-F*x*x,K=K,free_K_per_E=float(K0),slope_formula_if_tangent=-8-K))
    eps=.1; qmass=1.
    ratio=6*np.pi**2*(R*R*C*qmass/(1-eps))**2
    D3=np.dot(dw,(1+m/E)/(2*E))
    return dict(R=R,L=L,n=n,N=N,C=C,R2C=R*R*C,Kcredit_ceiling_at_mass_ratio_1=ratio,
                mass_ratio_needed_for_8_at_eps_point1=np.sqrt(8/ratio),
                D3=D3,Hdim=H0,Pdim=S*P[i],Axial_loss_proxy_trunc=D[-1]/2,
                freemass_R=BR*R/2,finite_grid_free_mass=B[-1]/2,gates=out)
if __name__=='__main__':
    from itertools import product
    RR=(10*np.sqrt(2)/9,3.,6.,9.,16.); LL=(.5,1.,2.,4.)
    v=[compute(R,L,192,1200) for R,L in product(RR,LL)]
    w=[compute(a['R'],a['L'],384,2400) for a in v]
    for a,b in zip(v,w):
        assert abs(a['C']-b['C'])<2e-13
        assert abs(a['freemass_R']-b['freemass_R'])<5e-6
    cases=[q for a in w for q in a['gates'] if q['gate']=='qR=1' and q['dR']>0]
    print(json.dumps(dict(coarse=v,fine=w,counts=dict(families=len(w),qR1_positive_density=len(cases),
                Kneg_at_positive_density=sum(q['K']<0 for q in cases),
                both_increasing_actual_tangent_like=sum(q['K'] < -8 and q['min_q']>=-1e-8 and abs(q['dR']-1)<1e-5 for q in cases))),indent=2,default=lambda s:s.item()))
