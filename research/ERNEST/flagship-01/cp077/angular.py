import json,math
import numpy as np
from scipy.special import spherical_jn as j,roots_legendre
from scipy.integrate import cumulative_simpson
from low_cp073 import sharp

def inp(n,m):
    p,w=roots_legendre(n);p=(p+1)/2;w=w/2
    E=np.hypot(m,p);a=np.sqrt((1+m/E)/2);b=p/np.sqrt(2*E*(E+m))
    return p,w,E,a,b

def operators(R,m,n,Kmax):
    p,w,E,a,b=inp(n,m);y=R*p
    J=j(np.arange(Kmax+1)[:,None],y[None,:])*y[None,:]
    A=np.sqrt(2*w/np.pi)*a;B=np.sqrt(2*w/np.pi)*b
    Ks=np.repeat(np.arange(1,Kmax+1),2)
    signs=np.tile([-1,1],Kmax)
    la=Ks-(signs<0);lb=Ks-(signs>0)
    X=np.stack([J[la]*A,-signs[:,None]*J[lb]*B],axis=1)
    ga=np.concatenate([X,X*E],axis=1)
    Q,_=np.linalg.qr(np.transpose(ga,(0,2,1)),mode='reduced')
    A=X@Q;B=(X*E)@Q
    sg=np.zeros((len(Ks),2,2));sg[:,0,0]=m;sg[:,1,1]=-m;sg[:,0,1]=sg[:,1,0]=-signs*Ks/R
    Z=(2*Ks[:,None,None])*(A.transpose(0,2,1)@sg@A)
    D=(2*Ks[:,None,None])*(A.transpose(0,2,1)@B+B.transpose(0,2,1)@A)
    H=(2*Ks[:,None,None])*(Q.transpose(0,2,1)@(Q*E[:,None]))
    return dict(p=p,w=w,E=E,a=a,b=b,Z=Z,D=D,H=H,Q=Q,Ks=Ks,signs=signs,la=la,lb=lb,R=R,m=m,Kmax=Kmax,J=J)

def poscov(Z,D,t):
    e,V=np.linalg.eigh(Z-t*D)
    v=V*(e>2e-13)[:,None,:]
    W=v@v.transpose(0,2,1)
    return W,np.maximum(e,0.).sum()
def tr(A,W):
    return np.einsum('nxy,nyx->',A,W)
def choose(op,zeta,cap=1.):
    Z,D,H=[op[k]*zeta for k in ('Z','D','H')]
    W,zz=poscov(Z,D,0.)
    if tr(D,W)>cap:
        lo,hi=0.,1.
        while tr(D,poscov(Z,D,hi)[0])>cap:hi*=2
        for _ in range(58):
            t=(lo+hi)/2
            if tr(D,poscov(Z,D,t)[0])>cap:lo=t
            else:hi=t
        a,za=poscov(Z,D,lo);b,zb=poscov(Z,D,hi)
        da,db=tr(D,a),tr(D,b)
        c=np.clip((cap-db)/(da-db),0,1) if da>db else 0.
        W=c*a+(1-c)*b
        upper=hi*cap+zb
    else:hi=0.;upper=zz
    z=tr(Z,W);d=tr(D,W);e=tr(H,W)
    assert abs(z-upper)<5e-10*max(1.,abs(upper)),(d,z,upper)
    assert d<=cap+1e-9
    return W,dict(z=z,d=d,u_far=2*e/op['R'],dual=hi,upper=upper,scaled_free_energy=e,
                  n_occupied=tr(2*op['Ks'][:,None,None]*np.tile(np.eye(4),(len(op['Ks']),1,1)),W))

def identity(op):
    R=op['R'];p,w,E,m=[op[k] for k in ('p','w','E','m')]
    l=np.arange(op['Kmax']+1)
    J=op['J']/(p*R)
    d0=np.sum((2*l+1)[:,None]*J**2,axis=0)
    d1=np.sum((l*(l+1)*(2*l+1))[:,None]*J**2,axis=0)
    cross=np.sum((l[1:]**2)[:,None]*J[:-1]*J[1:],axis=0)
    z0=(4/np.pi)*R**2*np.dot(w,p*p*(E-p*p/(3*E)))
    d2=(8/np.pi)*R**2*np.dot(w,p*p*E)
    zd=np.trace(op['Z'],axis1=1,axis2=2).sum()
    dd=np.trace(op['D'],axis1=1,axis2=2).sum()
    errs=[np.max(abs(d0-1)),np.max(abs(d1-2*(p*R)**2/3))/max(1,R**2),
          np.max(abs(cross-p*R/3))/max(1,R),(zd-z0)/z0,(dd-d2)/d2]
    assert max(abs(np.array(errs)))<1e-10,errs
    return z0,d2,[float(x) for x in errs]

def summary(R,m,n,zeta,Kextra=0):
    Kmax=int(np.ceil(R+12*R**(1/3)+12))+Kextra
    op=operators(R,m,n,Kmax)
    z0,d0,err=identity(op)
    low=np.linalg.eigvalsh(op['Z'][:2]).clip(0).sum()
    assert abs(low-sharp(R,m,n))<2e-11,(R,low,sharp(R,m,n))
    maxz=zeta*np.linalg.eigvalsh(op['Z']).clip(0).sum()
    W,dag=choose(op,zeta)
    zm=zeta*np.einsum('nxy,nyx->n',op['Z'],W)
    return op,W,dict(R=R,zeta=zeta,m=m,n=n,Kmax=Kmax,phase_filled_trace=zeta*z0,
                            phase_filled_density=zeta*d0,maxz_local_unrestricted=maxz,
                            nsectors=2*Kmax,identity_rel_errors=err,low_j_ceiling=zeta*low,
                            conditional_mean_K=np.dot(op['Ks'],zm)/dag['z'],
                            dominant_K=int(op['Ks'][np.argmax(zm)]),**dag)

if __name__=='__main__':
 for zeta,R in [(.1,12.),(.1,24.),(.1,48.),(.03,24.),(.03,48.),(.03,96.),
                 (.01,40.),(.01,80.),(.01,160.),(.003,80.),(.003,160.),(.003,240.),(.001,120.),(.001,240.)]:
    m=.25
    for k in (0,1):
        n=int(max(100,.80*R))+k*48
        _,_,s=summary(R,m,n,zeta,8*k)
        print(json.dumps(s),flush=True)
