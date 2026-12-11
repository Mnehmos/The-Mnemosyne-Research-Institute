"""CP027: python verify.py. Requires numpy, scipy and sympy."""
from math import sqrt, pi, sin
from pathlib import Path
import csv
import numpy as np
import scipy
import sympy as S
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

H,K,D,U,V,g,al=S.symbols('H K D U V gamma alpha',real=True)
Q=H**2+K
R=6*(D+2*H**2+K)
DR,DDR=S.symbols('Rdot Rddot',real=True)
F=H*DR+Q*R-R**2/12
def deriv(f, rule):
    return S.expand(sum(S.diff(f,var)*rate for var,rate in rule.items()))
# First use independent R and enforce the geometrical expression only afterward.
r=S.symbols('r')
F=F.subs(R,r)
con=deriv(F,{H:D,K:-2*H*K,r:DR,DR:DDR})+4*H*F-H*(DDR+3*H*DR)
assert S.simplify(con.subs(r,R))==0
Dgr=K-S.Rational(3,2)*Q
rgr=3*Q
drgr=-3*H*rgr
ddrgr=-3*Dgr*rgr+9*H**2*rgr
corr00=-g*(S.Rational(3,2)*rgr**2+6*H*drgr)
corrnull=-g*(2*rgr**2-2*(ddrgr-H*drgr))
assert S.simplify(corr00+6*g*F.subs({r:rgr,DR:drgr}))==0
assert S.simplify(corrnull+9*g*Q*(K-9*H**2))==0
mu=3*Q*(1-al*Q)-corr00
rhs=-(mu+corrnull+6*al*Q**2)/2
target=-S.Rational(3,2)*Q*(1+al*Q+S.Rational(3,2)*g*(K+9*H**2))
assert S.simplify(rhs-target)==0
D1=K+target
test=deriv(mu,{H:D1,K:-2*H*K})+3*H*mu
assert all(S.simplify(term)==0 for term in [test.subs({g:0,al:0}),S.diff(test,g).subs({g:0,al:0}),S.diff(test,al).subs({g:0,al:0})])
print(f'SymPy {S.__version__}, SciPy {scipy.__version__}; Ward, 00, null and order-reduced conservation passed.')

um=pi/3
u0=brentq(lambda u:sin(u)-u/2,1,3)
amlim=sqrt(3)/2-pi/6
cap=sqrt(1-.7**2)/.7
print(f'Limit: u_return={u0:.12g}, peak(aH)/sqrt(6 gamma)={amlim:.12g}; cap threshold={cap:.12g}')

def run(gamma,tol):
    M=3+13.5*gamma
    def rhs(u,z):
        a,h,r,v=z
        return [6*gamma*a*h, r/6-12*gamma*h*h-a**-2, v, M*a**-3-r-18*gamma*h*v]
    def peak(u,z):
        a,h,r,_=z
        return r/6-6*gamma*h*h-a**-2
    def ret(u,z): return z[1]
    peak.direction=-1
    ret.direction=-1
    ret.terminal=True
    s=solve_ivp(rhs,(0,4),[1,0,9,0],method='DOP853',max_step=.13,rtol=tol,atol=tol/30,events=[peak,ret],dense_output=True)
    assert s.success and len(s.t_events[0])==len(s.t_events[1])==1
    up,ur=(v[0] for v in s.t_events)
    a,h,r,v=s.sol(np.linspace(0,ur,701))
    resid=np.max(np.abs(3*(1+2*gamma*r)*(6*gamma*h*h+a**-2)-M*a**-3-gamma*r*r/2+6*gamma*h*v)/M)
    ap,hp,*_=s.sol(up)
    Hpeak=ap*hp*sqrt(6*gamma)
    aend=s.y[0,-1]
    # Time reflection is an exact symmetry because both H and Rdot start at zero.
    # Preserving a near-center cap prevents cosmological far-side anti-trapping.
    assert min(1+2*gamma*r)>0 and Hpeak<cap and aend>1
    return [tol,up,ur,Hpeak,ap*hp,aend-1,resid]

with Path(__file__).with_name('scalaron.csv').open('w',newline='') as handle:
    wr=csv.writer(handle)
    wr.writerow('gamma rtol u_peak u_return max_aH max_aH_over_sqrt6gamma a_return_minus_one max_relative_constraint'.split())
    for gg in [1e-2,1e-3,1e-4,1e-5,1e-6]:
        seq=[run(gg,tol) for tol in [1e-7,1e-9,1e-11]]
        for v in seq: wr.writerow([gg,*v])
        assert abs(seq[-1][2]-seq[-2][2])<2e-9 and seq[-1][-1]<2e-10
        print('gamma={:.0e} u_return={:.10f} max_aH={:.10g} scaled={:.10f} da={:.9g} residual={:.3g}'.format(gg,seq[-1][2],seq[-1][3],seq[-1][4],seq[-1][5],seq[-1][-1]))
    assert abs(seq[-1][2]-u0)<1e-5 and abs(seq[-1][4]-amlim)<1e-5
