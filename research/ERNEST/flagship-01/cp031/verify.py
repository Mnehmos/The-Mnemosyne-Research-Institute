"""CP031 tree-level budget checks; Python, NumPy, SymPy."""
from pathlib import Path
import csv
import numpy as np
import sympy as S

x=S.symbols('x',nonnegative=True)
I=S.integrate((1-x**S.Rational(3,2))**2,(x,0,1))
assert I==S.Rational(9,20)
m,q,g=S.symbols('M q g',positive=True)
f=q*q/(m*m+q*q)**2
assert S.factor(S.diff(f,q))==-2*q*(-m+q)*(m+q)/(m*m+q*q)**3
t0,tt,tz=S.symbols('j_0_sq j_perp_sq j_z_sq',nonnegative=True)
disp=-g*g*t0/(m*m+q*q)+g*g*tt/(m*m+q*q)+g*g*tz/m**2
bare=-disp
explicit=g*g*q*q*(-t0+tt)/(m*m+q*q)**2
pred=g*g*m*m*(t0-tt)/(m*m+q*q)**2-g*g*tz/m**2
assert S.simplify(bare+explicit-pred)==0
rng=np.random.default_rng(3131)
eta=np.diag([-1,1,1,1])
max_error=0
for ii in range(400):
    p=0 if not ii else rng.uniform(.01,3)
    M=rng.uniform(.1,2.)
    g=rng.uniform(.03,.7)
    wave=np.array([0,0,0,p])
    j=rng.normal(size=4)+(0 if not ii else 1j*rng.normal(size=4))
    a=g*(j+wave*(wave@eta@j)/M**2)/(M**2+p*p)
    ph=np.ones((1,1)) if not ii else np.exp(2j*np.pi*np.arange(64)[:,None]/64)
    jr=(ph*j).real
    ar=(ph*a).real
    direct=[]
    for k in [np.array([1,0,0,-1]),np.array([1,0,0,1])]:
        ka=k@eta@a
        F=(1j*ph*((k@eta@wave)*(eta@a)-ka*(eta@wave))).real
        s=np.sum((F@eta)*F,axis=1)+M**2*(ar@eta@k)**2-g*(ar@eta@k)*(jr@eta@k)
        direct.append(np.mean(s))
    direct=.5*sum(direct)-g*np.mean(np.sum((ar@eta)*jr,axis=1))
    exact=(1. if not ii else .5)*g*g*(M*M*(abs(j[0])**2-np.linalg.norm(j[1:3])**2)/(M*M+p*p)**2-abs(j[3])**2/M**2)
    max_error=max(max_error,abs(exact-direct)/(1+abs(exact)))
assert max_error<2e-13
print(f'NumPy {np.__version__}; SymPy {S.__version__}; Rumin coefficient and full stationary stress identity passed; mixed-mode quadrature residual {max_error:.3g}.')
p=.2; m=.3; rapid=.4; g=.2; M=1.
E=np.hypot(p,m)
E_lab=E*np.cosh(rapid)
Lx=2*np.pi/(E*np.sinh(rapid))
Ly=Lz=2*np.pi/p
n=2/(Lx*Ly*Lz)
J=n*np.tanh(rapid)
free=n*(E_lab+p*p/E_lab)
q=2*p
explicit=-g*g*q*q*J*J/(2*(M*M+q*q)**2)
complete_harmonic=g*g*M*M*J*J/(2*(M*M+q*q)**2)
out=[[n,J,free,explicit,explicit/free,complete_harmonic,complete_harmonic/free]]
with Path(__file__).with_name('benchmark.csv').open('w',newline='') as f:
    writer=csv.writer(f)
    writer.writerow('number_density J0_harmonic free_ray_average frozen_axial frozen_over_free stationary_harmonic stationary_over_free'.split())
    writer.writerows(out)
assert explicit<0 and complete_harmonic>0
print(out)
