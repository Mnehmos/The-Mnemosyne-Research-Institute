"""Flat scalar-current loop with explicitly specified spectral regulators."""
import csv,math
from pathlib import Path
import numpy as np
from scipy.integrate import quad
HERE=Path(__file__).resolve().parent

def calc(y,qa,L,reg):
    # Lambda=1, threshold tau=4m^2=y^2; t=log(s/tau).
    x=(qa/(L*y))**2
    top=-2*math.log(y)+(0 if reg=='hard' else math.log(64))
    def integrands(t):
        et=math.exp(-t)
        w=(-math.expm1(-t))**1.5
        if reg!='hard': w*=math.exp(-y*y/et)
        return w,et
    z=quad(lambda t:integrands(t)[0],0,top,epsabs=1e-11)[0]
    M=quad(lambda t:math.prod(integrands(t)),0,top,epsabs=1e-11)[0]
    J=quad(lambda t:math.prod(integrands(t))/(1+x*math.exp(-t)),
           0,top,epsabs=1e-11)[0]
    k=quad(lambda t:integrands(t)[0]/(1+x*math.exp(-t)),
           0,top,epsabs=1e-11)[0]
    assert abs(k-(z-x*J))<2e-8
    assert 0<J/M<k/z<1
    if reg=='hard':
        b=math.sqrt(1-y*y)
        # Stable 2*atanh(b)=2*log(1+b)-2*log(y).
        Za=2*(math.log1p(b)-math.log(y))-2*b-2*b**3/3
        Ma=2*b**5/5
        w=1+x
        v=b*math.sqrt(x/w)
        I0=math.atanh(v)/math.sqrt(x*w)
        Ja=2*((w/x)**2*I0-w*b/x**2-b**3/(3*x))
        err=max(abs(z-Za),abs(M-Ma),abs(J-Ja))
        assert err<2e-8
    else: err=0
    return math.sqrt(x),k/z,J/M,err
rows=[]
with (HERE/'cp008_input.csv').open(newline='') as f:
    for r in csv.DictReader(f):
        y,L=float(r['y']),float(r['Lambda_a_max'])
        for qa in [1.,math.pi/2]:
            for reg in ['hard','smooth_exp']:
                rows.append((float(r['w']),float(r['C']),y,qa,reg,*calc(y,qa,L,reg)))
with (HERE/'cp009_results.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['eos_w','compactness','y','ka','regulator','Q_over_2m',
        'kinetic_ratio','remainder_ratio','analytic_abs_error']);w.writerows(rows)
for y in [.01,1e-4,1e-6]:
    for qa in [1.,math.pi/2]:
        for reg in ['hard','smooth_exp']:
            X=np.array([r[5:] for r in rows if r[2:5]==(y,qa,reg)])
            print(y,qa,reg,'min',X.min(axis=0),'max',X.max(axis=0))
