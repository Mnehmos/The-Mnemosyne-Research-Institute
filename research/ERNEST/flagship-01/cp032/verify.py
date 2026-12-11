"""CP032: independent local coupling algebra and Gaussian affine sampling."""
import csv
from pathlib import Path
import numpy as np
import scipy
import sympy as S
from scipy.integrate import quad

A0,Az,J0,Jz,P,g,M=S.symbols('A_0 A_z J^0 J^z A_perp_dot_J_perp g M',real=True)
x={}
for s in [-1,1]:
    dh=-g*(A0*J0+Az*Jz+P)
    dflux=-g*(A0*Jz+Az*J0)/2
    texpl=-g*(A0+s*Az)*(-J0+s*Jz)
    x[s]=S.expand(dh-2*s*dflux+texpl+M**2*(A0+s*Az)**2)
    assert S.simplify(x[s]-(M**2*(A0+s*Az)**2-g*(P+2*Az*Jz)+2*s*g*Az*J0))==0
assert S.simplify((x[1]+x[-1])/2-(M**2*(A0*A0+Az*Az)-g*(P+2*Az*Jz)))==0
# Chiral leakage bound: triangle integration and analytic Gaussian Fourier moment.
u,p,sig=S.symbols('u p sigma',positive=True)
assert S.integrate(p,(p,0,u))==u**2/2
assert S.simplify(S.integrate(u**2*S.sqrt(2/S.pi)*sig*S.exp(-2*sig**2*u*u),(u,0,S.oo))-1/(8*sig**2))==0
MOM=np.array([1.,4.])
box=2*np.pi
def matrix(sig):
    return (MOM[:,None]+MOM[None,:])*np.exp(-2*sig**2*(MOM[:,None]-MOM[None,:])**2)/2
def direct(c,sig):
    def src(z):
        u=c*np.exp(-2j*MOM*z)
        stress=4*np.real(np.conjugate(sum(u))*sum(MOM*u))/box
        return stress*np.exp(-.5*(z/sig)**2)/(np.sqrt(2*np.pi)*sig)
    return quad(src,-13*sig,13*sig,epsabs=1e-13,epsrel=1e-13)[0]
with Path(__file__).with_name('gaussian.csv').open('w',newline='') as fh:
    w=csv.writer(fh)
    w.writerow('sigma eigenmin affine_Tkk_left affine_Tkk_right dephased free_energy circle_average_Tkk quadrature_error'.split())
    for sig in [.04,.06,.1,.111,.12,.2,.4]:
        B=matrix(sig)
        vals,C=np.linalg.eigh(B)
        c=C[:,0]
        result=4*vals[0]/box
        d=direct(c,sig)
        ins=4*np.vdot(c,MOM*c).real/box
        assert abs(result-d)<2e-13 and (result<0)==(sig<np.sqrt(np.log(1.25)/18))
        w.writerow([sig,vals[0],d,d,ins,np.vdot(c,MOM*c).real,ins,abs(result-d)])
        print(f'sigma={sig:.3f} affine={d:+.10g} dephased={ins:.10g} error={abs(result-d):.3g}')
print(f'NumPy {np.__version__}, SciPy {scipy.__version__}, SymPy {S.__version__}; local coupling and chiral Fourier checks passed.')
