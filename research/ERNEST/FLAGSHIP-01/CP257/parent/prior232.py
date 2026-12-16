import numpy as np, json, sympy as sy
from scipy.integrate import cumulative_simpson, quad
from pathlib import Path
PI=np.pi
X=np.array([[0.,1.],[1.,0.]])
Y=np.array([[0.,-1j],[1j,0.]])
Z=np.diag([1.,-1.])
P=np.stack([X,Y,Z]).astype(complex)
Id=np.eye(2)
Zero=np.zeros((2,2))
gau=np.array([np.block([[Zero,Id],[Id,Zero]])]+[np.block([[Zero,p],[-p,Zero]]) for p in P])
sig=np.array([1.,-1.,-1.,-1.]); et=np.diag(sig); gad=gau*sig[:,None,None]
gam5=1j*gau[0]@gau[1]@gau[2]@gau[3]
def real(z):return float(np.real(z))
def form(h,A,hx):
 return real(np.vdot(h,A@hx))
def solve_fields(c,dx,R,sigma,g):
 S=R*R; lam=np.exp(sigma)/R
 norm=np.sum(abs(c)**2,axis=1)
 m=np.array([form(h,X,h) for h in c])
 d=norm[0]-norm[1]; M=m.sum(); D=d*d-M*M
 Q=sum(s*form(h,Y,h) for s,h in zip([1,-1],c))
 dh=[]
 for s,h,hx in zip([1,-1],c,dx):
  V=(-4*g/S)*(s*d*Id-M*X)
  dh.append(-1j*s*(X@hx)+s*lam*(Y@h)+V@h)
 return np.array(dh),d,M,D,Q
def stress(c,dx,R,sigma,g):
 S=R*R; lam=np.exp(sigma)/R
 H,d,M,D,Q=solve_fields(c,dx,R,sigma,g)
 phase=sum(form(h,Id,1j*hx) for h,hx in zip(c,dx))
 antip=sum(s*form(h,X,1j*hx) for s,h,hx in zip([1,-1],c,dx))
 tr=np.exp(-2*sigma)
 rho=tr*(-2*antip/S+2*lam*Q/S-4*g*D/S**2)
 p=tr*(-2*antip/S-4*g*D/S**2)
 tang=tr*(lam*Q/S-4*g*D/S**2)
 Tx=tr*(phase-sum(s*form(h,X,hh) for s,h,hh in zip([1,-1],c,H)))/S
 T=np.diag([rho,tang,tang,p]);T[0,3]=T[3,0]=Tx
 J=2*np.exp(-sigma)/S*np.array([d,0.,0.,M]);return T,J

def direct(c,dx,R,sigma,g):
 # Build both physical spinors at n=e_z, and contract each orthonormal tensor.
 # At the radial-axis point the angular physical derivatives are explicit derivatives of N.
 # Spin-connection anticommutator terms cancel in the summed symmetric tensor.
 H,d,M,D,Q=solve_fields(c,dx,R,sigma,g)
 W=np.exp(-sigma/2)/R; B=np.exp(-sigma)
 T=np.zeros((4,4));J=np.zeros(4)
 def spin(a):return np.vstack([a[1,0]*Id+a[1,1]*Z,a[0,0]*Id+a[0,1]*Z])
 U=W*spin(c)
 deriv=[-1j*W*B*spin(H),W/R*np.vstack([c[1,1]*X,c[0,1]*X]),
           W/R*np.vstack([c[1,1]*Y,c[0,1]*Y]),W*B*spin(dx)]
 for m in range(2):
  h=U[:,m]; bar=h.conj()@gau[0]
  for i in range(4):
   J[i]+=real(bar@gau[i]@gam5@h)
   for j in range(4):
    T[i,j]+=.5*real(1j*bar@(gad[i]@deriv[j][:,m]+gad[j]@deriv[i][:,m]))
 tkin=float(np.sum(sig*np.diag(T)))
 A2=float(J@et@J)
 assert abs(tkin+2*g*A2)<3e-10*(1+abs(tkin))
 return T-et*(tkin+g*A2),J

def sym():
 x,y,z=sy.symbols('x y z',real=True); R=sy.sqrt(x*x+y*y+z*z)
 X=sy.Matrix([[0,1],[1,0]]);Y=sy.Matrix([[0,-sy.I],[sy.I,0]]);Z=sy.diag(1,-1)
 N=(x*X+y*Y+z*Z)/R
 S=sum((p*N.diff(k) for p,k in zip([X,Y,Z],[x,y,z])),sy.zeros(2))
 assert all(sy.simplify(q)==0 for q in S-2*sy.eye(2)/R)
 assert X*Z+Z*X==sy.zeros(2) and Y*Z+Z*Y==sy.zeros(2)
 return 'Pauli angular derivative 2/R and exact parity anticommutators'

def test():
 rng=np.random.default_rng(232)
 eps=np.zeros(6)
 for i in range(1024):
  c=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
  dx=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
  R=rng.uniform(.6,8.); sigm=rng.uniform(-.4,.4); g=rng.uniform(-.9,.9)
  T,J=stress(c,dx,R,sigm,g); E,j=direct(c,dx,R,sigm,g)
  eps[0]=max(eps[0],np.max(abs(T-E)));eps[1]=max(eps[1],np.max(abs(J-j)))
  # Time-dependent vector-current continuity in reduced coordinates.
  h,*_=solve_fields(c,dx,R,sigm,g)
  for a,b,q,s in zip(c,dx,h,[1,-1]):
   eps[2]=max(eps[2],abs(2*form(a,Id,-1j*q)+2*s*form(a,X,b)))
  # Independent interaction sign test at the same spatial data, all diagonal components.
  T0,J0=stress(c,dx,R,sigm,0.)
  stiff=-g*float(J@et@J)
  eps[3]=max(eps[3],np.max(abs((T-T0)-stiff*np.eye(4))))
  # Definite parity: zero direct axial in the complete doublet, preserved equations.
  c[1]=Z@c[0];dx[1]=Z@dx[0]
  h,d,M,D,Q=solve_fields(c,dx,R,sigm,g)
  eps[4]=max(eps[4],abs(d),abs(M),np.max(abs(h[1]-Z@h[0])))
  c[1]=c[0].conj();dx[1]=dx[0].conj()
  ts,j=stress(c,dx,R,sigm,g)
  eps[5]=max(eps[5],abs(ts[0,3]))
 assert max(eps)<1e-9
 return eps.tolist()

def bump(t):
 t=np.asarray(t); ok=(t>1)&(t<2); k=np.where(ok,(t-1)*(2-t),1);return np.where(ok,np.exp(4-1/k),0.)
def profile(t,theta,eta,G,on=True):
 g=-1.5*PI*G
 y=eta*bump(t)**2
 a2=t*np.sin(theta)*y/(8*abs(g)*np.cos(theta)**2)
 rho0=np.tan(theta)**2/abs(g)*y/t**2
 W=y if on else 0*y
 return y,a2,rho0*(1-W),-rho0*W,rho0*(.5-W),rho0*(1-2*W)
def case(theta=.1,eta=.75,G=.1,N=2001,on=True):
 x=np.linspace(1.,2.,N)
 y,a2,rho,pr,pt,kk=profile(x,theta,eta,G,on)
 dm=4*PI*x*x*rho
 mass=cumulative_simpson(dm,x=x,initial=0)
 compact=2*G*mass/x
 q=quad(lambda t:4*PI*t*t*profile(t,theta,eta,G,on)[2],1.,2.,epsabs=1e-13)[0]
 n=N//2
 h=np.sqrt(a2[n]);c=np.array([[h,h*np.exp(1j*theta)],[h,h*np.exp(-1j*theta)]])
 E,J=direct(c,np.zeros((2,2)),x[n],0.,-1.5*PI*G if on else 0.)
 assert np.max(abs(np.diag(E)-[rho[n],pt[n],pt[n],pr[n]]))<1e-10
 assert abs(E[0,3])<1e-10 and abs(E[0,0]+E[3,3]-kk[n])<1e-10
 assert max(compact)<1 and min(rho)>=0 and min(mass)>=-1e-12
 assert max(abs(mass[-1]-q),np.max(abs(np.gradient(mass,x,edge_order=2)-dm)))<2e-5
 assert kk[n]<0 if eta>.5 and on else np.min(kk)>=0
 return dict(theta=theta,eta=eta,N=N,contact=on,G=G,mADM=float(mass[-1]),m_quad=float(q),
    max_2Gm_over_R=float(max(compact)),rho_peak=float(rho[n]),pr_peak=float(pr[n]),pt_peak=float(pt[n]),
    Tkk_peak=float(kk[n]),radial_flux=float(E[0,3]),axial_J=J.tolist(),
    max_radial_tension_gate=float(max(-8*PI*G*x*x*pr)),
    bound_2Gm_over_R=float((4/3)*np.tan(theta)**2 if on else 4*np.tan(theta)**2),
    center_vacuum=True,initial_null_signs=[-1,1])
r=dict(symbolic=sym(),max_component_audit=test(),sampling=1024,controls=[case(on=on,N=n) for on in (True,False) for n in (501,1001,2001,4001)],
       stress_curve=[case(theta=t,eta=y) for t,y in [(.1,.49),(.1,.5),(.03,.75),(.01,.75)]])
Path('result.json').write_text(json.dumps(r,indent=2)+'\n')
print('\n'.join(str(x) for x in r['controls'] if x['N']==4001))
print(r['max_component_audit'])
