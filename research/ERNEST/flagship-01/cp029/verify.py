"""CP029: python verify.py. Requires NumPy, SciPy and SymPy."""
import csv
from pathlib import Path
import numpy as np
import scipy
import sympy as S
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

p=Path(__file__).resolve().parent
l=S.symbols('lambda')
r=S.Function('r')(l)
f=S.Function('f')(l)
F=S.exp(f)
q=S.symbols('q',nonnegative=True)  # 4 pi G Tkk / F
acc=-r*(q+(S.diff(f,l,2)+S.diff(f,l)**2)/2)
theta=2*S.diff(r,l)/r
Theta=theta+S.diff(f,l)
assert S.simplify(S.diff(Theta,l).subs(S.diff(r,l,2),acc)+theta**2/2+2*q+S.diff(f,l)**2)==0
U=S.sqrt(F)*r
assert S.simplify((S.diff(S.diff(U,l)/F,l)/F).subs(S.diff(r,l,2),acc)/U+(q+S.Rational(3,4)*S.diff(f,l)**2)/F**2)==0
x=S.symbols('x')
Us=(1-4*x)**S.Rational(1,4)
fs=S.log(1-4*x)/2
assert S.simplify(Us**2*S.exp(-fs))==1
assert S.simplify(S.diff(Us,x,2)+S.Rational(3,4)*Us*S.diff(fs,x)**2)==0
print(f'SymPy {S.__version__}; SciPy {scipy.__version__}. Jordan, Einstein, and equality-profile identities passed.')
W=.01
def calc(drop,tol):
    # f is ln(F/F_i). Independent variable x is Einstein affine, y is Jordan affine.
    def f(x): return -drop*(x/W-np.sin(2*np.pi*x/W)/(2*np.pi))
    def df(x): return -(2*drop/W)*np.sin(np.pi*x/W)**2
    def ddf(x): return -(2*drop*np.pi/W**2)*np.sin(2*np.pi*x/W)
    def ein(x,z): return [z[1],-.75*df(x)**2*z[0]]
    def jord(y,z):
        x,r,s=z
        F=np.exp(f(x))
        return [F,s,-.5*F*F*(ddf(x)+2*df(x)**2)*r]
    def finish(y,z): return z[0]-W
    finish.terminal=True
    finish.direction=1
    e=solve_ivp(ein,(0,W),(1,-1),rtol=tol,atol=tol/50,max_step=W/24,dense_output=True,method='DOP853')
    j=solve_ivp(jord,(0,2*W),(0,1,-1),events=finish,rtol=tol,atol=tol/50,max_step=W/24,dense_output=True,method='DOP853')
    assert e.success and j.success and len(j.t_events[0])==1
    y=np.linspace(0,j.t[-1],1201)
    xx,jr,jp=j.sol(y)
    uu,du=e.sol(np.minimum(xx,W))
    ub=np.exp(f(xx)/2)
    rr=uu/ub
    deriv=(du-.5*df(xx)*uu)*ub
    err=max(np.max(abs(jr-rr)),np.max(abs(jp-deriv)))
    assert err<1e-7
    assert np.all(uu <= 1-xx+2e-12)
    roots=[]
    def dj(x):
        u,v=e.sol(x)
        return v-.5*df(x)*u
    grid=np.linspace(0,W,121)
    for a,b in zip(grid[:-1],grid[1:]):
        if dj(a)*dj(b)<0:
            roots.append(brentq(dj,a,b))
    if drop>0:
        assert len(roots)==2
        J=lambda q:e.sol(q)[0]*np.exp(-f(q)/2)
        rmin,rmax=map(J,roots)
        assert rmax>rmin
        xp=roots[1]-roots[0]
        period_limit=(1-np.exp(2*(f(roots[1])-f(roots[0]))))/4
        U,dU=e.sol(roots[0])
        assert xp*(-dU/U)<period_limit
    else:
        assert not roots
        rmin,rmax=np.nan,np.nan
    return [drop,tol,*(roots or [np.nan]*2),rmin,rmax,(rmax/rmin)**2-1,jr[-1]**2,np.exp(drop)*(1-W)**2,max(jp),err]

with (p/'pulses.csv').open('w',newline='') as h:
    wr=csv.writer(h)
    wr.writerow('log_drop rtol x1 x2 r_min r_max fractional_area_gain_between_turns area_endpoint tangent_area_ceiling max_jordan_slope cross_frame_error'.split())
    for drop in [0,.02,-.02]:
        results=[calc(drop,tol) for tol in [1e-7,1e-9,1e-11]]
        wr.writerows(results)
        row=results[-1]
        assert abs(row[7]-results[-2][7])<2e-9
        print(row)
