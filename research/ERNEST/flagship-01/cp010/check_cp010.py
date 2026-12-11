"""Trace response with dimensionless mass derivatives; Python 3, SciPy, mpmath."""
import csv
from pathlib import Path
from math import sqrt, log
import mpmath as mp
from scipy.integrate import quad
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent

def evaluate(h, z):
    # h=Q^2/(4M^2), z=4M^2/Lambda^2. Return F and M^2 d_M^2 F.
    b = sqrt(1-z)
    db = -z/b  # M b'
    ddb = -z/b-z*z/b**3  # M^2 b''
    t = lambda v: h*(1-v*v)
    f = lambda v: v**4/(1+t(v))
    wi = lambda v: 2*v**4*t(v)*(t(v)-3)/(1+t(v))**3
    fm = 2*b**4*t(b)/(1+t(b))**2
    fv = 4*b**3/(1+t(b))+2*h*b**5/(1+t(b))**2
    F = quad(f, 0, b, epsabs=1e-13, epsrel=1e-11)[0]
    D = quad(wi, 0, b, epsabs=1e-13, epsrel=1e-11)[0] + 2*fm*db+fv*db**2+f(b)*ddb
    return F,D

mp.mp.dps=38
def independent(h,z):
    # Integrate over fixed u in [0,1] with spectral endpoint factored.
    def calc(m):
        b=mp.sqrt(1-z*m*m)
        return b**5*mp.quad(lambda u: u**4/(1+h/m**2*(1-b*b*u*u)),[0,1])
    return float(calc(mp.mpf(1))),float(mp.diff(calc,mp.mpf(1),2))

err=max(abs(a-b) for h in [0,1,10,50,1000] for z in [0,.0001,.05,.3]
        for a,b in zip(evaluate(h,z),independent(mp.mpf(h),mp.mpf(z))))
assert err < 1e-10
for z in [0,.0001,.05,.3]:
    F,D=evaluate(0,z)
    assert abs(F-(1-z)**2.5/5)<1e-14
    assert abs(D+z*(1-4*z)*sqrt(1-z))<1e-14
for z in [0,.0001]:
    root=brentq(lambda h:evaluate(h,z)[1],3,1000)
    print('sign crossing',z,root,'Q/2M',sqrt(root))
for h in [100,10000,1000000]:
    D=evaluate(h,0)[1]
    print('asymptotic',h,D,(log(4*h)-17/3)/h)
assert abs(evaluate(1000000,0)[1]*1000000/(log(4000000)-17/3)-1)<1e-4

with (HERE/'cp008_input.csv').open(newline='') as f:
    rows=[]
    for r in csv.DictReader(f):
        L, m, y = map(float, [r['Lambda_a_max'],r['mPsi_a_max'],r['y']])
        for qa in [1.,1.5707963267948966]:
            h=(qa/(2*m))**2
            F,D=evaluate(h,y*y)
            F0,D0=evaluate(0,y*y)
            rows.append((r['w'],r['C'],y,qa,h,F/F0,D,D0,D/D0))
with (HERE/'cp010_results.csv').open('w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['eos_w','compactness','y','Qa','h','F_over_F0','D','D0','D_over_D0'])
    w.writerows(rows)
for y in [.01,.0001,1e-6]:
    R=[r for r in rows if r[2:4]==(y,1.)]
    print('y',y,'min/max',[(min(r[i] for r in R),max(r[i] for r in R)) for i in range(4,9)])
print('max reference abs error',err)
# Gorbar-Shapiro (4.11),(4.21), uncut shape after subtracting local R^2.
err_gs=0.
for h in [0.01,.1,1,5,20,100,1000]:
    hmp=mp.mpf(h)
    a=2*mp.sqrt(hmp/(1+hmp))
    A=1-mp.atanh(a/2)/(a/2)
    k=(a**4-120*A-10*a*a+30*A*a*a)/(270*a**4)
    err_gs=max(err_gs,abs(float(36*k)-(evaluate(h,0)[0]-.2)))
assert err_gs<1e-12
print('Gorbar-Shapiro form-factor shape error',err_gs)
