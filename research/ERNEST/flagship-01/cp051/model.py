"""Spherical Dirac--Yukawa Galerkin model adapted from Ernest CP050."""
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
    def __init__(self,R,N,y,A,rtol,W=2,tf=8):
        self.R,self.N,self.y,self.A,self.rtol=R,N,y,A,rtol
        self.p=p=np.arange(1,N+1)*PI/R; self.E=np.sqrt(1+p*p)
        self.up=np.sqrt((self.E+1)/(2*self.E)); self.dn=p/(self.E+1)*self.up
        r,w=quad(R,4*N+28)
        self.r,self.w=r,w
        self.G,self.L=self.basis(r)
        self.GT=(self.G.T*w).copy(); self.LT=(self.L.T*w).copy()
        c=bump((2*p-.85-.22)/(.85-.22))[0]*np.exp(1j*self.E*tf)
        c=c/np.linalg.norm(c)
        a,d=bump((r-8)/W)
        self.z=np.array([self.up*c,self.dn*c,A*self.GT@a,A*self.GT@d/W],dtype=complex).ravel()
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
        tt,it=np.unique(t,return_inverse=True)
        Z=self.sol.sol(tt).T.reshape(-1,4,self.N)
        Zt=np.array([self.rhs(ti,zi.ravel()).reshape(4,self.N) for ti,zi in zip(tt,Z)])
        a,b,x,v=Z[it].transpose(1,0,2)
        ad,bd,_,_=Zt[it].transpose(1,0,2)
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
        rho_s=.5*(pt*pt+pr*pr)
        jT=j-pt*pr
        pa=-C*np.real(u.conj()*h)/r
        paT=pa+.5*(pt*pt-pr*pr)
        tr=-C*mass*(abs(u)**2-abs(h)**2)
        avg_gate=2*(rho+rho_s)-2*pa+tr
        return np.array([rho+press+2*j+(pt-pr)**2,rho+press-2*j+(pt+pr)**2,
            rho+press+2*j,rho+press-2*j,rho+.5*(pt*pt+pr*pr),mass,
            rho,press,pt,np.abs(u)**2,jT,press+rho_s,paT,avg_gate]).reshape((14,)+shape)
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

