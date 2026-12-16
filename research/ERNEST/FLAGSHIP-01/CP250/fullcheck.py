"""Independent exact interval constants and explicit four-component vector current."""
import numpy as np,json,math
from pathlib import Path
import sympy as s
from scipy.special import erf
from collapse import construct,velocities,G
from prior232 import gau
from init_shape import X,Z
# Prove the Gaussian envelope majorant by an exact series-free algebraic identity.
y=s.symbols('y',real=True); w=s.Rational(1,4)-y*y
assert s.factor(1/w-4-16*y*y+64*y**4/((2*y-1)*(2*y+1)))==0
# Rational bounds: sin(.65) <= x - x^3/6 + x^5/120; cos(.65)>= 1 - x^2/2.
# Tighter cos lower alternating bound is used to certify tan < .77.
t=s.Rational(13,20); sn=t-t**3/6+t**5/120;cs=1-t*t/2+t**4/24-t**6/720
assert sn/cs<s.Rational(77,100)
# m <= 20 tan^2(theta) sqrt(pi/32), pi<22/7, and the shell is compact.
assert (20*s.Rational(77,100)**2)**2*s.Rational(22,224)<16
rlo=s.Rational(81,50);rhi=s.Rational(17,10);mhi=s.Integer(4)
A=(1-s.Rational(3,10)*mhi/rlo)/rhi
F=1-s.Rational(1,5)*mhi/rlo
q=1/rlo-4*(rlo-s.Rational(3,2))/((rlo-1)*(2-rlo))**2
N=-s.Rational(1,10)*mhi/rlo**2-F*q
assert A>s.Rational(15,100) and N>s.Rational(38,10) and q<-8
# Independently form the actual four-component ordinary vector, not prior axial current.
rng=np.random.default_rng(250)
def vec(h,R,S):
 I=np.eye(2); U=np.exp(-S/2)/R*np.vstack([h[1,0]*I+h[1,1]*Z,h[0,0]*I+h[0,1]*Z])
 return np.einsum('as,nab,bs->n',U.conj(),gau[0]@gau,U).real
err=np.zeros(4)
for i in range(256):
 h=(rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)))*rng.uniform(.1,1)
 R=rng.uniform(.7,3);S=rng.uniform(-.5,.5)
 J0=np.sum(abs(h)**2); Jx=sum(k*np.vdot(h0,X@h0).real for k,h0 in zip([1,-1],h))
 v=vec(h,R,S)*R**2*np.exp(S)/2
 err=np.maximum(err,abs(v-[J0,0.,0.,Jx]))
assert max(err)<1e-12,err
from band import ixinterp
x=np.linspace(0,2,201);z=np.linspace(.15,1.85,1000);p=x**3+.5*x**2-2*x+.7
assert max(abs(ixinterp(x,p,z)-(z**3+.5*z*z-2*z+.7)))<1e-13
Z=json.load(open('results.json'));assert len(Z)==10 and all(not a['anti'] and not a['trap'] for a in Z)
f=next(a for a in Z if a['beta']==.025 and a['dx']==.0025 and a['cfl']==.125)
assert f['all_events_and_paths_with_positive_ray_tube'] is not None and f['at_006']['ray_ledger_max'][1]<0
assert f['flow_turns'][0]['N'] is None
o=dict(rigorous_m_upper=4,rigorous_F_lower=float(F),rigorous_AE_lower=float(A),rigorous_AN_lower=float(N),log_charge_deriv_upper=float(q),dirac_four_current_fixtures=256,max_four_current_component_disagreement=float(max(err)),interpolant_cubic_check=True,num_runs=len(Z))
Path('checks.json').write_text(json.dumps(o,indent=2)+'\n');print(o)
