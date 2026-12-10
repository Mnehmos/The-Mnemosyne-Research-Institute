# General s-dependent calibration: Phi = sum_l e^{l s} (a_l(x) + A_l z/sigma), a_l = sum_p c_{lp} sigma^p.
# Conditions L - dPhi/ds >= 0 over DEC cone at sampled (s,x,z); terminal Phi(s,x,0) >= 0; Phi(0,0,0)=0.
# Large-s tail: the l=1 mode alone must satisfy its E-coefficient conditions (g1 >= 0).
import numpy as np, sys, scipy.sparse as sp
from scipy.optimize import linprog
lams=[float(t) for t in sys.argv[1].split(",")]; pmin,pmax=int(sys.argv[2]),int(sys.argv[3])
X,Z,Smax=float(sys.argv[4]),float(sys.argv[5]),float(sys.argv[6]); Nx,Nz,Ns=int(sys.argv[7]),int(sys.argv[8]),int(sys.argv[9])
P=list(range(pmin,pmax+1)); nm=len(lams); per=len(P)+1; NV=nm*per+1; K=NV-1
def modefun(x,z):   # per-mode basis values f, f_x, f_z (len per)
    s=np.sqrt(1-x)
    f=[s**p for p in P]+[z/s]; fx=[-p/2*s**(p-2) for p in P]+[z/(2*s**3)]; fz=[0.0]*len(P)+[1/s]
    return np.array(f),np.array(fx),np.array(fz)
xs=1-np.linspace(1,np.sqrt(1-X),Nx)**2
zs=np.concatenate([-np.geomspace(1e-3,Z,Nz),[0.0],np.geomspace(1e-3,Z,Nz)])
ss=np.linspace(0,Smax,Ns)
R=[];rhs=[]
for s in ss:
    E=np.exp(s)
    for x in xs:
        w=1-x; q=np.sqrt(w)
        for z in zs:
            f,fx,fz=modefun(x,z); az=abs(z)
            a=np.zeros(NV); b=np.zeros(NV); c=np.zeros(NV)
            for k,l in enumerate(lams):
                el=np.exp(l*s); sl=slice(k*per,(k+1)*per)
                a[sl]=el*(-l*f+fx*x+fz*z*(x+z)/(2*w)); b[sl]=el*(-fx+fz*(x+z)/(2*w)); c[sl]=el*(-2*fz)
            a[K]=-z/(2*w); b[K]=-1/(2*w); bc=E/(2*q)
            for sg in (1,-1):
                R.append(-(b+sg*c)); rhs.append(bc)
                R.append(-(a+(b+sg*c)*az)); rhs.append(bc*az)
# tail: mode l=1 E-coefficient conditions on (x,z)
k1=lams.index(1.0)
for x in xs:
    w=1-x;q=np.sqrt(w)
    for z in zs:
        f,fx,fz=modefun(x,z); az=abs(z); sl=slice(k1*per,(k1+1)*per)
        a=np.zeros(NV); b=np.zeros(NV); c=np.zeros(NV)
        a[sl]=-f+fx*x+fz*z*(x+z)/(2*w); b[sl]=-fx+fz*(x+z)/(2*w); c[sl]=-2*fz; bc=1/(2*q)
        for sg in (1,-1):
            R.append(-(b+sg*c)); rhs.append(bc); R.append(-(a+(b+sg*c)*az)); rhs.append(bc*az)
# terminal Phi(s,x,0) >= 0 on fine (s,x) grid incl. large s; start equality
for s in np.concatenate([np.linspace(0,Smax,3*Ns),[Smax+2,Smax+5,Smax+10]]):
    for x in np.linspace(0,X,2*Nx):
        f,_,_=modefun(x,0.0); r=np.zeros(NV)
        for k,l in enumerate(lams): r[k*per:(k+1)*per]=-np.exp(l*s)*f
        R.append(r); rhs.append(0.0)
f0,_,_=modefun(0.0,0.0); eq=np.zeros(NV)
for k in range(nm): eq[k*per:(k+1)*per]=f0
A=sp.csr_matrix(np.array(R)); cobj=np.zeros(NV); cobj[K]=-1
res=linprog(cobj,A_ub=A,b_ub=np.array(rhs),A_eq=eq[None,:],b_eq=[0.0],bounds=[(-1e3,1e3)]*(NV-1)+[(0,1)],method='highs')
print(sys.argv[1:],res.status,"kappa=",(-res.fun if res.status==0 else res.message[:60]),flush=True)
if res.status==0: np.save("sol4_"+"_".join(sys.argv[1:]).replace(",","c")+".npy",res.x)
