"""Symbolic metric check plus finite, fully coupled planar axial-contact control."""
import json, numpy as np, sympy as s
from scipy.special import roots_legendre
from pathlib import Path

def geometry():
 u,v,x,y=s.symbols('u v x y',real=True)
 a=s.Function('a')(u,v)
 S=s.Function('X')(u)+s.Function('Y')(v)
 g=s.Matrix([[0,s.exp(2*a)/2,0,0],[s.exp(2*a)/2,0,0,0],[0,0,-S,0],[0,0,0,-S]])
 z=[u,v,x,y]; inv=g.inv(); D=lambda f,i:s.diff(f,z[i])
 Christ=[[[s.simplify(sum(inv[k,l]*(D(g[j,l],i)+D(g[i,l],j)-D(g[i,j],l))/2 for l in range(4))) for j in range(4)] for i in range(4)] for k in range(4)]
 R=s.Matrix(4,4,lambda i,j:s.simplify(sum(D(Christ[k][i][j],k)-D(Christ[k][k][i],j)+sum(Christ[k][k][l]*Christ[l][i][j]-Christ[k][j][l]*Christ[l][i][k] for l in range(4)) for k in range(4))))
 E=s.simplify(R-g*sum(inv[i,j]*R[i,j] for i in range(4) for j in range(4))/2)
 Xu=s.diff(S,u); Yv=s.diff(S,v)
 Eu=-s.diff(S,u,2)/S+Xu**2/(2*S**2)+2*s.diff(a,u)*Xu/S
 Ev=-s.diff(S,v,2)/S+Yv**2/(2*S**2)+2*s.diff(a,v)*Yv/S
 Ex=(Xu*Yv/S-4*S*s.diff(a,u,v))*s.exp(-2*a)
 assert all(s.simplify(e)==0 for e in (E-s.diag(Eu,Ev,Ex,Ex)))
 # Recompute mixed component before imposing the field equation.
 Q=s.Function('Q')(u,v)
 G=2*s.diff(s.sqrt(Q),u,v)/s.sqrt(Q)+2*s.diff(s.sqrt(Q),u)*s.diff(s.sqrt(Q),v)/Q
 assert s.simplify(G-s.diff(Q,u,v)/Q)==0
 # Exact differential conservation in the overlap, valid for each base leg.
 sig,S0,Sv,r0,l0,g0=s.symbols('sigma S S_v r l g',real=True)
 # On shell: d_u(S T_vv) = -2 g l S_v r/S^2; T_xx = 4 g exp(-2 sigma) r l/S.
 assert s.simplify(2*s.exp(-2*sig)/S0*(-2*g0*l0*Sv*r0/S0**2)+Sv*(4*g0*s.exp(-2*sig)*r0*l0/S0)/S0**2)==0
 # Independent Weyl gamma checks, polarization and current signs.
 I=s.I; Id=s.eye(2); O=s.zeros(2)
 Pa=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-I],[I,0]]),s.diag(1,-1)]
 gam=[O.row_join(Id).col_join(Id.row_join(O))]+[O.row_join(p).col_join((-p).row_join(O)) for p in Pa]
 ga5=I*gam[0]*gam[1]*gam[2]*gam[3]
 r,l=s.symbols('r l',real=True)
 psi=s.Matrix([l,0,r,0]); bar=psi.T*gam[0]
 j=[(bar*m*psi)[0] for m in gam]
 j5=[(bar*m*ga5*psi)[0] for m in gam]
 assert j==[r*r+l*l,0,0,r*r-l*l] and j5==[r*r-l*l,0,0,r*r+l*l]
 assert s.expand(j5[0]**2-j5[3]**2)==-4*r*r*l*l
 # Kosmann/Hilbert kinetic tensor connection terms, with isotropic
 # transverse frame: use coefficients common to x/y at each base leg.
 # In orthonormal frame, Omega_0,Omega_3 use gamma^0 gamma^3.
 # Omega_1,Omega_2 use gamma^i gamma^0 and gamma^i gamma^3.
 c,d,b0,b3=s.symbols('c d b0 b3')
 Om=[c*gam[0]*gam[3],gam[1]*(b0*gam[0]+b3*gam[3]),gam[2]*(b0*gam[0]+b3*gam[3]),d*gam[0]*gam[3]]
 gl=[gam[0],*[-m for m in gam[1:]]]
 assert all(s.simplify((bar*(gl[i]*Om[j]+Om[j]*gl[i]+gl[j]*Om[i]+Om[i]*gl[j])*psi)[0])==0 for i in range(4) for j in range(4))
 return dict(mixed_before_splitting='S_uv/S',mixed_after_splitting='0',E_uu=str(Eu),E_vv=str(Ev),E_xx=str(Ex),checks='Einstein components; longitudinal stress conservation; Weyl currents; all 16 symmetric spin-connection contributions')
G=.10; h=-1.5*np.pi*G; A=.25; B=.25; p=.035
def rho(x):return 16*x*x*(1-x)**2
def rp(x):return 16*(x**3/3-x**4/2+x**5/5)
def S(u,v):return 1-A*u-B*v
class Model:
 def __init__(self,n,g):
  self.w,self.t=roots_legendre(n)[1]/2,(1+roots_legendre(n)[0])/2;self.g=g
 def Iu(self,u,v,sq=True):
  x=u*self.t; return u*np.sum(self.w*rho(x)/S(x,v)**(2 if sq else 1))
 def Iv(self,u,v,sq=True):
  x=v*self.t; return v*np.sum(self.w*rho(x)/S(u,x)**(2 if sq else 1))
 def sig(self,u,v):
  z=u*self.t[:,None]; w=v*self.t[None,:]
  d=u*v*np.sum(self.w[:,None]*self.w[None,:]*rho(z)*rho(w)/S(z,w)**2)
  return -.25*np.log(S(u,v))+4*np.pi*G*p*(-rp(u)/A-rp(v)/B)-8*np.pi*G*self.g*d
 def sig1(self,u,v):
  Q=S(u,v)
  return np.array([A,B])/(4*Q)-4*np.pi*G*p*np.array([rho(u)/A,rho(v)/B])-8*np.pi*G*self.g*np.array([rho(u)*self.Iv(u,v),rho(v)*self.Iu(u,v)])
 def phase(self,u,v,right):
  return (p*u+2*self.g*self.Iv(u,v,False)) if right else (p*v+2*self.g*self.Iu(u,v,False))
 def tensor(self,u,v):
  Q=S(u,v); sig=self.sig(u,v)
  P=p+2*self.g*np.array([A*self.Iv(u,v),B*self.Iu(u,v)])
  q=4*self.g*np.exp(-2*sig)*rho(u)*rho(v)/Q
  return np.array([rho(u)*P[0]/Q,rho(v)*P[1]/Q,0.,q,q])
 def optical(self,u,v):
  # Future affine on u=constant, k^v=e^{-2 sigma}, unit normalization relative to coordinates.
  return -B*np.exp(-2*self.sig(u,v))/(2*np.sqrt(S(u,v)))
 def dose(self,u,v):
  w=v*self.t
  return v*sum(x*np.sqrt(S(u,z))*np.exp(-2*self.sig(u,z))*self.tensor(u,z)[1] for x,z in zip(self.w,w))
 def check(self):
  mx=np.zeros(4)
  for u in np.linspace(.08,.92,9):
   for v in np.linspace(.08,.92,9):
    Q=S(u,v); a=self.sig(u,v); au,av=self.sig1(u,v)
    # Explicit field component Gxx from independently computed geometry.
    e=3e-5
    auv=(self.sig1(u,v+e)[0]-self.sig1(u,v-e)[0])/(2*e)
    ein=np.array([A*A/(2*Q**2)-2*A*au/Q,B*B/(2*Q**2)-2*B*av/Q,
                  0.,np.exp(-2*a)*(A*B/Q-4*Q*auv),np.exp(-2*a)*(A*B/Q-4*Q*auv)])
    t=self.tensor(u,v)
    mx[0]=max(mx[0],max(abs(ein-8*np.pi*G*t)))
    pv=(self.phase(u,v+e,True)-self.phase(u,v-e,True))/(2*e)
    pu=(self.phase(u+e,v,False)-self.phase(u-e,v,False))/(2*e)
    mx[1]=max(mx[1],abs(pv-2*self.g*rho(v)/Q),abs(pu-2*self.g*rho(u)/Q))
    mx[2]=max(mx[2],abs(self.optical(u,v)-self.optical(u,0)+4*np.pi*G*self.dose(u,v)))
    mx[3]=max(mx[3],abs((self.sig(u+e,v)-self.sig(u-e,v))/(2*e)-au),
              abs((self.sig(u,v+e)-self.sig(u,v-e))/(2*e)-av))
  assert max(mx)<2e-7
  u=v=.75
  return dict(g=self.g,residuals=mx.tolist(),u=u,v=v,S=S(u,v),S_u=-A,S_v=-B,
              T_uu=self.tensor(u,v)[0],T_vv=self.tensor(u,v)[1],T_xx=self.tensor(u,v)[3],
              incoming_T_vv=self.tensor(0,v)[1],Rprime=self.optical(u,v),
              Rprime_in=self.optical(u,0),integrated_RTkk=self.dose(u,v),
              reversal_dose=self.optical(u,0)/(4*np.pi*G))
gcheck=geometry()
out={str(n):[Model(n,g).check() for g in (0,h,-h)] for n in (12,24,48)}
assert out['48'][1]['T_vv']<0<out['48'][1]['incoming_T_vv']
assert out['48'][1]['Rprime']<0
for n in ['12','24']:
 for a,b in zip(out[n],out['48']):
  assert max(abs(a[key]-b[key]) for key in ('T_vv','Rprime','integrated_RTkk'))<1e-10
Path('result.json').write_text(json.dumps(dict(geometry=gcheck,parameters=dict(G=G,g=h,A=A,B=B,p=p),runs=out),indent=2)+'\n')
print(json.dumps(out['48'],indent=2))
