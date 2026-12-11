"""CP006: exact gap arithmetic and a conformal FRW control. NumPy, SymPy."""
import numpy as np
import sympy as s
import csv
from pathlib import Path

z,y=s.symbols('z y',positive=True)
f=[1/(1+z)-y*y/(y*y+z)-s.log((1+z)/(y*y+z)),
   1/(2*(1+z)**2)-y**4/(2*(y*y+z)**2),
   1/(3*(1+z)**3)-y**6/(3*(y*y+z)**3)]
# columns: box R, R^2, Ricci squared, Riemann squared
Q=s.Matrix([[-s.Rational(1,120),s.Rational(1,288),-s.Rational(1,180),-s.Rational(7,1440)],
            [s.Rational(1,12),0,s.Rational(1,36),s.Rational(1,144)],
            [s.Rational(1,10),s.Rational(1,72),s.Rational(7,180),s.Rational(1,60)]])
weights=s.Matrix([[2*s.diff(f[0],z).subs(z,0),-2*s.diff(f[1],z).subs(z,0),
                   2*s.diff(f[2],z).subs(z,0)]])
coef=(weights*Q).applyfunc(s.simplify)
assert (coef-s.Matrix([[0,(y**-2-1)/24,0,0]])).applyfunc(s.simplify)==s.zeros(1,4)
r=s.Rational(35,10000)
ratio=float((r*(y**-2-1)/(4*abs(s.log(y*y)))).subs(y,s.Rational(1,100)))
assert .94<ratio<.96

def control(N):
    t=np.linspace(-3,-.6,N)
    a=(-t)**(1/3); H=1/(3*t)
    x=(t+1.7)/.7
    b=np.zeros_like(t); db=np.zeros_like(t)
    ok=abs(x)<1; q=x[ok]
    b[ok]=2*np.exp(1-1/(1-q*q))
    db[ok]=-2*q*b[ok]/(.7*(1-q*q)**2)
    Om=np.exp(b)
    errs=[]; counts=[]
    for sign in [1,-1]:
        chi=3+sign*1.5*(3**(2/3)-(-t)**(2/3))
        r=a*chi/Om
        # Unit E affine tangent has k_E^t=1/a; k_J^t=Om^2/a.
        TE=2*(H+sign/(a*chi))/a
        TJ=2*Om**2*(H-db+sign/(a*chi))/a
        assert min(chi)>0 and TE[0]*sign>0
        assert np.all(np.diff(TE)<0)
        assert TJ[0]*sign>0 and TJ[-1]<0
        assert np.max(abs(TE-(TJ/Om**2+2*db/a)))<1e-12
        numeric=2*Om**2/a*np.gradient(r,t,edge_order=2)/r
        errs.append(np.max(abs(TJ-numeric))/np.max(abs(TJ)))
        counts.append(TJ>0)
    return max(errs), int(np.sum(counts[0]&counts[1])), float(Om.max()/Om.min())
fits=[control(N) for N in [2001,4001,8001]]
assert all(v[1]>0 for v in fits)
assert all(3.9<fits[i][0]/fits[i+1][0]<4.1 for i in [0,1])
data=[('box_R_linear',str(coef[0])),('R2_linear',str(coef[1])),
      ('Ricci2_linear',str(coef[2])),('Riemann2_linear',str(coef[3])),
      ('R2_to_R_ratio_at_reported_Rb_u0',ratio)]
for N,(err,n,spread) in zip([2001,4001,8001],fits):
    data += [(f'normalized_fd_error_{N}',err),(f'both_Jordan_positive_samples_{N}',n)]
with Path(__file__).with_name('cp006_results.csv').open('w',newline='') as out:
    w=csv.writer(out);w.writerow(['check','value']);w.writerows(data)
print(*data,sep='\n')
