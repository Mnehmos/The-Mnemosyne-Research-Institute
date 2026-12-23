"""Symbolic/numeric checks for RIGIDITY_NOTE.md. Usage: python3 code/r01_checks.py"""
import sympy as sp, numpy as np, json
out={}
X=sp.symbols('x0:4'); eta=sp.diag(-1,1,1,1)
def geom(g,at):
    gi=g.inv(); d=lambda f,i:sp.diff(f,X[i])
    G=[[[sum(gi[a,e]*(d(g[e,b],c)+d(g[e,c],b)-d(g[b,c],e)) for e in range(4))/2 for c in range(4)] for b in range(4)] for a in range(4)]
    Ric=sp.Matrix(4,4,lambda b,c:sum(d(G[a][b][c],a)-d(G[a][b][a],c)+sum(G[a][a][e]*G[e][b][c]-G[a][c][e]*G[e][b][a] for e in range(4)) for a in range(4)))
    z=dict(zip(X,at)); Ric=Ric.subs(z); g0=g.subs(z); R=sum((g0.inv()*Ric)[i,i] for i in range(4))
    return Ric,sp.simplify(R),sp.simplify(Ric-g0*R/2)
# (1) conformal shift at a point where phi=dphi=0: dG = -2 Hess + 2 g Box, dt = +6 Box(phi)/kappa (t=-R/kappa+..)
h=sp.Matrix(4,4,lambda i,j:sp.Symbol(f'h{min(i,j)}{max(i,j)}'))
phi=sum(h[i,j]*X[i]*X[j] for i in range(4) for j in range(4))/2
_,R,G=geom(sp.exp(2*phi)*eta,(0,)*4)
box=sum(eta[i,i]*h[i,i] for i in range(4))
out['dG_formula']=sp.simplify(G-(-2*h+2*eta*box))==sp.zeros(4)
out['dt_is_6box']=sp.simplify(-R-6*box)==0
# (2) constancy lemma: Helmholtz condition for c(x,psi,p)*(6 Box psi - R0 psi + 4 Lam psi^3), flat g0
ps=sp.Symbol('ps');p=sp.symbols('p0:4');q=sp.Matrix(4,4,lambda i,j:sp.Symbol(f'q{min(i,j)}{max(i,j)}'))
c=sp.Function('c')(*X,ps,*p);Lam,R0=sp.symbols('Lam R0')
N=6*sum(eta[i,i]*q[i,i] for i in range(4))-R0*ps+4*Lam*ps**3
Dt=lambda f,b:sp.diff(f,X[b])+sp.diff(f,ps)*p[b]+sum(sp.diff(f,p[k])*q[b,k] for k in range(4))
cond=[sp.expand(sum(Dt(6*c*eta[a,b],b) for b in range(4))-sp.diff(c*N,p[a])) for a in range(4)]
cp=[sp.diff(c,p[k]) for k in range(4)]
# coefficient of a transverse second derivative q_bb (b != a) isolates dc/dp_a
out['q_coeff_forces_cp0']=all(sp.simplify(cond[a].coeff(q[b,b])+6*eta[b,b]*cp[a])==0 for a in range(4) for b in range(4) if b!=a)
c2=sp.Function('k')(*X,ps)
rem=[sp.expand(sum((6*eta[a,b]*(sp.diff(c2,X[b])+sp.diff(c2,ps)*p[b])) for b in range(4))) for a in range(4)]
out['then_remaining']=[str(r) for r in rem]
# (3) rival f(R) vacuum history, exact FRW identities
t=sp.Symbol('t');a=sp.Function('a')(t);f=sp.Function('f');r=sp.Symbol('r')
H=a.diff(t)/a;Rt=6*(H.diff(t)+2*H**2);F=sp.Function('F')(t);fv=sp.Function('fv')(t)   # F=f'(R), fv=f(R), fv'=F R'
E00=3*F*H**2-(F*Rt-fv)/2+3*H*F.diff(t)
Eii=-F*(2*H.diff(t)+3*H**2)+(F*Rt-fv)/2-F.diff(t,2)-2*H*F.diff(t)
ident=sp.simplify((E00.diff(t)+3*H*(E00+Eii)).doit().subs(fv.diff(t),F*Rt.diff(t)))
out['bianchi_identity_FRW']=str(sp.simplify(sp.expand(ident)))
# explicit smooth bump at R in (-3,-1), Lambda=0, so t=-R>0 on the bump; vacuum rival history
def B(x):
    y=x+2.
    return np.where(abs(y)<1,np.exp(-1/np.maximum(1e-300,1-y*y)),0.)
def dB(x,n,e=1e-3):
    w={1:[-1,8,0,-8,1],2:[-1,16,-30,16,-1]}[n]; s={1:-1,2:1}[n]
    v=[B(x+k*e) for k in(-2,-1,0,1,2)]
    return (s*(-1 if n==1 else 1)*sum(wi*vi for wi,vi in zip([1,-8,0,8,-1] if n==1 else w,v)))/(12*e**n)
dl=.05
def rhs(z):
    lna,Hh,R=z;Fr=1+dl*dB(R,1);fr=R+dl*B(R);f2=dl*dB(R,2)
    return np.array([Hh,R/6-2*Hh*Hh,(Fr*R-fr-6*Fr*Hh*Hh)/(6*Hh*f2)])
z=np.array([0,.3,-2.]);dtm=1e-6;tr=[z.copy()]
for i in range(4000):
    k1=rhs(z);k2=rhs(z+dtm/2*k1);k3=rhs(z+dtm/2*k2);k4=rhs(z+dtm*k3);z=z+dtm/6*(k1+2*k2+2*k3+k4);tr.append(z.copy())
tr=np.array(tr);Fv=1+dl*dB(tr[:,2],1);fv_=tr[:,2]+dl*B(tr[:,2]);Hv=tr[:,1]
Fd=np.gradient(Fv,dtm,edge_order=2);Fdd=np.gradient(Fd,dtm,edge_order=2);Hd=tr[:,2]/6-2*Hv**2
c0=3*Fv*Hv**2-(Fv*tr[:,2]-fv_)/2+3*Hv*Fd
pr=-Fv*(2*Hd+3*Hv**2)+(Fv*tr[:,2]-fv_)/2-Fdd-2*Hv*Fd
out['bump_history']={'R_start':float(tr[0,2]),'R_end':float(tr[-1,2]),'max_constraint_residual':float(abs(c0[5:-5]).max()),'max_pressure_residual':float(abs(pr[5:-5]).max())}
json.dump(out,open('results/r01.json','w'),indent=1);print(json.dumps(out,indent=1))
