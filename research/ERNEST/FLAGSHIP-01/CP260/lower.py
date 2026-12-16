"""Exact launch DEC, compactness ceiling, and signed-ledger lower witnesses."""
from fractions import Fraction as F
from functools import cache
import json,sys
import sympy as s
sys.path.insert(0,'cp256/prior')
from certify import bern_check as bc0
sys.path.insert(0,'cp259')
from mass import mass_matrix,W
from prior.exact import P,R,plus,times,PI, exact_integral
# The legacy CP256 polynomial dependency has its own prior/ namespace.
x=s.Symbol('x')
def pol(x0):return s.Poly(x0,x,domain=s.QQ)
def ldec(C):
    A=[pol((x+s.Rational(d*d))**2)for d in W];D=s.prod(A);elements=[D.exquo(q)for q in A]
    w=pol(x);hj=pol(0);q0=pol(0)
    for c in C:
     H=sum((s.Rational(d*a)*p for a,d,p in zip(c,W,elements)),pol(0))
     J=sum((s.Rational(a)*p for a,p in zip(c,elements)),pol(0));h=H*J
     hj+=h;q0+=h+w*(H*J.diff()-J*H.diff())
    return {k:bc0(v)for k,v in [('p_t',hj),('rho+p_r',q0)]}

def gram(C):
    return [[sum(v[i]*v[j] for v in C)for j in range(len(W))]for i in range(len(W))]
def contract(A,X):
    z=(0,0)
    for a,x0 in zip(A,X):
       for q,r in zip(a,x0):z=plus(z,times(q,R(r)))
    return z
@cache
def B(r):return mass_matrix(r)

def mass_bound(C):
    # For r in [0,r0], each launch expansion uses j<=d^-4,
    # |j'|<=2d^-6, h<=d^-3, |h'|<=2d^-5.
    # For later nodes apply monotonicity of M(R), by exact launch DEC.
    X=gram(C);r0=F(1,10**6);near=F(0)
    for c in C:
       hj=sum(abs(z)/d**3 for z,d in zip(c,W))
       jj=sum(abs(z)/d**4 for z,d in zip(c,W))
       hp=sum(2*abs(z)/d**5 for z,d in zip(c,W))
       jp=sum(2*abs(z)/d**6 for z,d in zip(c,W))
       near+=48*hj*jj+32*r0*r0*(hj*jp+hp*jj)
    cap0=F(2,3)*r0*r0*near
    ratio=F('1.06')
    r=r0; D=10**9; caps=[cap0]; Rmax=F(70); nr=0
    while r<Rmax:
       s0=(ratio*r*D).__floor__()/F(D)
       assert s0>r
       s0=min(s0,Rmax)
       q=F(contract(B(s0),X)[1],P)
       caps.append(q*s0/r);r=s0;nr+=1
    # Exact integrated energy of the free rational family: E=16*pi² E0.
    # Compactness proxy at infinity is ≤ E/(2*pi*R)=8*pi*E0/R.
    E0=sum(6*X[i][j]/(a+b)**4 for i,a in enumerate(W) for j,b in enumerate(W))
    assert E0>0
    tail=8*F(PI[1],P)*E0/Rmax
    caps.append(tail)
    maximum=max(caps)
    return maximum,{'tail_cap':float(tail),'center_cap':float(cap0),'mesh_max':float(maximum),'mass_ratio_step':str(ratio),'n_radial':nr}

def go(z):
    C=[list(map(F,r))for r in z['coeffs']];L=F(z['ell']);Y={'3':F('.30'),'5':F('.38')}[z['ell']]
    D=ldec(C);X=gram(C)
    I=contract(exact_integral(L,Y,W),X);assert I[1]<0
    cap,info=mass_bound(C)
    return dict(ell=z['ell'],slab_Tmax=z['Tmax'],mix=z['mix'],launch=D,compactness_proxy=info,
                I_interval=[h/P for h in I],I_int_at_scale=I,gain_per_unit_compactness_lower=float(F(-I[1],P)/cap),
                exact_gain_per_unit_compactness_lower=str(F(-I[1],P)/cap))
O=[go(z)for z in json.load(open('witness_inputs.json'))];json.dump(O,open('lower.json','w'),sort_keys=True,indent=2)
for r in O:print(r['ell'],r['I_interval'],r['compactness_proxy'],r['gain_per_unit_compactness_lower'],[(k,t['leaves'])for k,t in r['launch'].items()])
