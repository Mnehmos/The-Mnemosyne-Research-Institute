"""CP050 spherical Dirac-Yukawa mean-field. OPENBLAS_NUM_THREADS=1 python verify.py."""
import csv
import numpy as np
from scipy.special import roots_legendre,spherical_jn
from scipy.integrate import solve_ivp
PI=np.pi; C=1/(2*PI)
def quad(R,n):
    x,w=roots_legendre(n)
    return (x+1)*R/2,w*R/2
def bump(x):
    y=np.zeros(x.shape); d=y.copy()
    z=np.abs(x)<1; v=x[z]; h=1-v*v
    y[z]=np.exp(1-1/h); d[z]=-2*v/h**2*y[z]
    return y,d

class Model:
    def __init__(self,R,N,y,A,rtol):
        self.R,self.N,self.y,self.A,self.rtol=R,N,y,A,rtol
        self.p=p=np.arange(1,N+1)*PI/R; self.E=np.sqrt(1+p*p)
        self.up=np.sqrt((self.E+1)/(2*self.E)); self.dn=p/(self.E+1)*self.up
        r,w=quad(R,4*N+28)
        self.r,self.w=r,w
        self.G,self.L=self.basis(r)
        self.GT=(self.G.T*w).copy(); self.LT=(self.L.T*w).copy()
        c=bump((2*p-.85-.22)/(.85-.22))[0]*np.exp(1j*self.E*8)
        c=c/np.linalg.norm(c)
        a,d=bump((r-8)/2)
        self.z=np.array([self.up*c,self.dn*c,A*self.GT@a,A*self.GT@d/2],dtype=complex).ravel()
    def basis(self,r):
        z=np.asarray(r)[...,None]*self.p
        norm=np.sqrt(2/self.R)
        return norm*np.sin(z),-norm*z*spherical_jn(1,z)
    def fields(self,z):
        a,b,x,v=z.reshape(4,self.N); x=x.real; v=v.real
        g=self.G@a; h=self.L@b; phi=(self.G@x)/self.r
        return a,b,x,v,g,h,phi
    def rhs(self,t,z):
        a,b,x,v,g,h,phi=self.fields(z); p=self.p; y=self.y
        return np.array([-1j*(a+p*b+y*(self.GT@(phi*g))),
            -1j*(p*a-b-y*(self.LT@(phi*h))),v,
            -p*p*x-y*C*(self.GT@((abs(g)**2-abs(h)**2)/self.r))]).ravel()
    def energy(self,z):
        a,b,x,v,g,h,phi=self.fields(z)
        free=2*np.real(np.vdot(a,a)-np.vdot(b,b)+2*np.vdot(a,self.p*b))
        interaction=2*self.y*np.dot(self.w,phi*(abs(g)**2-abs(h)**2))
        scalar=2*PI*(np.dot(v,v)+np.dot(self.p*x,self.p*x))
        return free+interaction+scalar,np.vdot(a,a).real+np.vdot(b,b).real,scalar
    def run(self):
        self.sol=solve_ivp(self.rhs,[0,16],self.z,dense_output=True,
                            method="DOP853",rtol=self.rtol,atol=self.rtol/40,max_step=.14)
        assert self.sol.success
    def stress(self,t,r):
        t,r=np.broadcast_arrays(t,r)
        shape=t.shape; t=t.ravel(); r=r.ravel()
        Z=self.sol.sol(t).T.reshape(-1,4,self.N)
        Zt=np.array([self.rhs(ti,zi.ravel()).reshape(4,self.N) for ti,zi in zip(t,Z)])
        a,b,x,v=Z.transpose(1,0,2)
        ad,bd,_,_=Zt.transpose(1,0,2)
        p=self.p; norm=np.sqrt(2/self.R); z=r[:,None]*p
        U=norm*p*spherical_jn(0,z); V=-norm*p*spherical_jn(1,z)
        Ur=-norm*p*p*spherical_jn(1,z); Vr=-norm*p*p*spherical_jn(1,z,derivative=True)
        dot=lambda x,y: np.sum(x*y,axis=-1)
        u=dot(U,a); h=dot(V,b); ut=dot(U,ad); ht=dot(V,bd)
        ur=dot(Ur,a); hr=dot(Vr,b)
        rho=-C*np.imag(u.conj()*ut+h.conj()*ht)
        press=C*np.real(h.conj()*ur-u.conj()*hr)
        j=C/2*(np.real(u.conj()*ht-h.conj()*ut)+np.imag(u.conj()*ur+h.conj()*hr))
        pt=dot(U,v).real; pr=dot(Ur,x).real; mass=1+self.y*dot(U,x).real
        return np.array([rho+press+2*j+(pt-pr)**2,rho+press-2*j+(pt+pr)**2,
            rho+press+2*j,rho+press-2*j,rho+.5*(pt*pt+pr*pr),mass,
            rho,press,pt,np.abs(u)**2]).reshape((10,)+shape)
    def populations(self,t):
        a,b,*_=self.sol.sol(t).reshape(4,self.N)
        pos=self.up*a+self.dn*b; neg=-self.dn*a+self.up*b
        high=(self.p>1.03)&(self.p<1.70)
        return np.sum(abs(pos[high])**2),np.sum(abs(neg)**2)
    def optics(self,v,t0=0):
        t,w=quad(v-t0,100);t=t+t0;r=v-t
        # u=2t-v; T_uu=T_{(1,-1)} /4.
        S=self.stress(t,r)
        return -4*PI*np.dot(w*r,S[0]),-4*PI*np.dot(w*r,S[2])

def measure(R,N,y,A,tol):
    P=Model(R,N,y,A,tol);P.run()
    energy=np.array([P.energy(P.sol.sol(t)) for t in np.linspace(0,16,81)])
    err=np.max(abs(energy[:,0]-energy[0,0]))/abs(energy[0,0])
    norm=np.max(abs(energy[:,1]-1))
    assert max(err,norm)<2e-7
    t=np.linspace(0,16,321)
    r=np.array([0.,.1,.3,.6,1.,1.5])
    S=P.stress(t[:,None],r[None,:])
    center=(4*S[6,:,0] - C*S[5,:,0]*S[9,:,0])/3 + S[8,:,0]**2
    er=np.max(abs(center-S[0,:,0]))
    # Pointwise center identity is a continuum test, not exact at finite projection.
    hat=np.maximum(S[0],S[1]); dhat=np.maximum(S[2],S[3])
    i,j=np.unravel_index(np.argmin(hat),hat.shape)
    f1=P.populations(16)
    optics=[P.optics(w,t0) for w in (7.7,8.0,8.3) for t0 in (0,7.4)]
    return ([energy[0,0],energy[0,2],energy[-1,2],err,norm,er,
            hat[i,j],t[i],r[j],S[4,i,j],dhat.min(),S[5].min(),*f1,
            (hat<0).sum(),((dhat<0)&(hat>=0)).sum()],
           [x for row in optics for x in row])

def run():
    base=[
       (36,144,0.,.8,3e-9),(36,144,.5,0.,3e-9),(36,144,.5,.8,3e-9),
       (36,144,.5,-.8,3e-9),(36,144,1.0,.8,3e-9),(36,144,1.0,-.8,3e-9),
       (36,144,.35,1.9,3e-9),(36,144,.35,-1.9,3e-9),
       (36,144,1.5,.5,3e-9),(36,144,1.5,-.5,3e-9),
       (36,232,1.0,.8,4e-11),(45,256,1.0,.8,4e-11),
       (36,232,1.5,-.5,4e-11),(45,256,1.5,-.5,4e-11)]
    with open("results.csv","w",newline="") as f:
        w=csv.writer(f);w.writerow(["R","N","y","A","rtol","Etot","Ephi0","Ephi16","E_relative_error","Norm_error",
          "Center_identity_error","Min_max_total_null","time_min","r_min","rho_at_min","Min_max_Dirac_null",
          "minimum_center_region_mass","positive_high_at_16","negative_at_16","two_way_neg_count","scalar_veto_count",
          *[f"opt_{v}_{t}_{p}" for v in (7.7,8.,8.3) for t in (0,7.4) for p in ("total","Dirac")]])
        for par in base:
            out,op=measure(*par); w.writerow([*par,*out,*op]);f.flush()
            print(par, "min full/Dirac",out[6],out[10],"population",out[12:14],"nneg/veto",out[14:16],flush=True)
if __name__=="__main__":run()
