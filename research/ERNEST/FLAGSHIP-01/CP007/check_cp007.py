"""Threshold shooting for the fixed uniform-density stellar control."""
import csv, math
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import sympy as s
m,r,P,D=s.symbols('m r P D',real=True)
assert s.simplify(2*m/r**3+4*s.pi*(P-D)+8*s.pi*(D-3*P)/6
                  -(2*m/r**3-8*s.pi*D/3))==0

def solve(C, z, fine):
    # Radius=1, z=C^2*beta, h=e^nu sqrt(1-C*r^2), psi=r*u.
    b=math.sqrt(1-C)
    def rhs(r,X):
        a=math.sqrt(1-C*r*r)
        N=(3*b-a)/2
        p_over_d=(a-b)/(3*b-a)
        h=N*a
        return X[1]/h, -z*(3*(1-3*p_over_d))**2*N/a*X[0]
    N0=(3*b-1)/2
    sol=solve_ivp(rhs,(0,1),(0,N0),method='DOP853',rtol=2e-11 if fine else 2e-8,
                  atol=2e-13 if fine else 2e-10,max_step=.0125 if fine else .05,
                  dense_output=True)
    assert sol.success
    # Exterior static u ∝ log(1-C/r). Match psi and h*dpsi/dr.
    q=(1-C)+C/math.log1p(-C)
    psi,d=sol.y[:,-1]
    return d-q*psi, sol
def threshold(C,fine):
    lo,hi=0,1e-4
    while solve(C,hi,fine)[0]>0:
        lo,hi=hi,1.08*hi
        assert hi<50
    z=brentq(lambda z:solve(C,z,fine)[0],lo,hi,xtol=5e-13)
    res,sol=solve(C,z,fine)
    assert min(sol.sol(np.linspace(.0001,1,2000))[0])>0
    return z,abs(res)
y=.01; gy=(y**-2-1)/(24*abs(math.log(y*y)))
rows=[]
for C in [.00001,.1,.3,.5,.65,.75,.80,.85,.87]:
    z0,_=threshold(C,False)
    z,res=threshold(C,True)
    beta=z/C**2
    L=math.sqrt(gy/beta)
    B=math.sqrt(1-C)
    pr=(1-B)/(3*B-1)
    # rho constant, pressure decreasing; extrema of |R| at either endpoint.
    maxR=3*C*max(1,abs(1-3*pr))
    rows.append((C,z,beta,L,maxR/L**2,abs(z/z0-1),res))
assert abs(rows[0][1]-math.pi**2/36)<1e-5
assert max(row[-2] for row in rows)<1e-7
with Path(__file__).with_name('cp007_results.csv').open('w',newline='') as out:
    w=csv.writer(out);w.writerow(['compactness','zcrit','beta_over_radius2',
        'cutoff_times_radius_max_y_001','max_curvature_over_cutoff2_onset',
        'coarse_fine_relative_z','fine_matching_residual']);w.writerows(rows)
for row in rows: print(', '.join(f'{x:.12g}' for x in row))
