"""Symbolic source reductions and high-precision initial-constraint controls."""
import json
import sympy as s
import mpmath as mp
from pathlib import Path
mp.mp.dps=76
M,Q,R,W,F,chi,x,A,L,d=s.symbols('M Q R W F chi x A L d',real=True)
g=M-Q**2/R
f=1-2*M/R+Q**2/R**2
assert s.factor(g**2-Q**2*f-(M**2-Q**2))==0
assert s.factor(f.subs({M:1-chi/2,Q:s.sqrt(1-chi),R:1+x})-x*(x+chi)/(1+x)**2)==0
assert s.factor(g.subs({M:1-chi/2,Q:s.sqrt(1-chi),R:1+x})-((1-chi/2)*x+chi/2)/(1+x))==0
# r variable and A constant.
r,d,M0=s.symbols('r d M0',positive=True)
b=M0*r**3/(1+2*r**2)**s.Rational(3,2)
assert s.simplify(s.diff(b,r)-3*M0*r**2/(1+2*r**2)**s.Rational(5,2))==0
assert s.simplify(s.diff(b/r,r)-2*M0*r*(1-r**2)/(1+2*r**2)**s.Rational(5,2))==0
assert s.simplify((s.diff(b,r)/r**2).diff(r).subs(r,1)/(s.diff(b,r)/r**2).subs(r,1)+s.Rational(10,3))==0
# chi==0, testing exact branch when Q=M.
assert s.expand(f.subs(Q,M)-(1-M/R)**2)==0
# The factorized force balance stays accurate in near-extremal roundoff-sensitive regimes.
forces=[]
for cx in ('1','0.1','1e-3','1e-9','1e-20','0'):
 c=mp.mpf(cx)
 for xs in ('1e-1','1e-3','1e-7','1e-13','1e-25'):
  x0=mp.mpf(xs); m=1-c/2;q=mp.sqrt(1-c); rad=1+x0
  ff=x0*(x0+c)/rad**2; ww=mp.sqrt(ff)
  exact=mp.sqrt(1-c+c*c/(4*ff))
  y=((1-c/2)*x0+c/2)/mp.sqrt(x0*(x0+c))
  b0=c*c/(4*ff)/(exact+q)
  assert abs(y-exact)<mp.mpf('1e-55')*max(1,exact)
  assert abs(y-q-b0)<mp.mpf('1e-55')*max(1,exact)
  if c==0: assert b0==0
  if c>0:
   assert b0>0
   # Check the squared criterion on both sides of the exact no-turn boundary.
   for factor in ('0.99','1.01'):
    av=b0*mp.mpf(factor)
    assert (ff<c*c/(4*(2*q*av+av**2)))==(mp.mpf(factor)<1)
  forces.append(dict(chi=cx,x=xs,F=str(ff),required_noncharge=str(b0)))

def mass_slice(delta,lam):
 c=3*mp.sqrt(3)*(1-delta)/2
 h=delta**2/100
 rho1=(1-delta)/(8*mp.pi)
 P=(1-delta)*mp.mpf(2)/3
 K=4*mp.pi*rho1*4*lam*P/delta
 def eta_pair(z):
  if abs(z)>=1:return mp.mpf(0),mp.mpf(0)
  w=1-z*z
  B=mp.exp(1-1/w)
  return z*z*B/2,B*(z-z**3/w**2)
 def shell(r):
  f,z=eta_pair((r-1)/h)
  mass=c*r**3/(1+2*r*r)**mp.mpf('1.5')-K*h*h*f
  deriv=3*c*r*r/(1+2*r*r)**mp.mpf('2.5')-K*h*z
  return mass,deriv
 # Exact analytic perturbation is supported in a window with m0'>.42,
 # and |K h eta'|<.067 delta for each tested lam in [0,2].
 assert K*h*mp.mpf("2.5")<mp.mpf('0.067')*delta if lam>0 else K==0
 s0=mp.mpf(1)
 m,mr=shell(s0)
 assert mp.almosteq(m,(1-delta)/2) and mp.almosteq(mr,(1-delta)/2)
 # Reconstruct the prescribed mass from its derivative with split integration.
 er=max(abs(mp.quad(lambda r:shell(r)[1],[0,1-h,1,1+h,z])-shell(z)[0]) for z in [mp.mpf('1.1'),mp.mpf('2')])
 # Independent constraint/acceleration by sampled centered derivatives of the mass.
 errs=[]
 for k in (24,48,96,192,384,768):
  hfd=h/k
  mm=shell(s0-hfd)[0];mp1=shell(s0+hfd)[0]
  mrnum=(mp1-mm)/(2*hfd)
  mrr=(mp1+mm-2*m)/hfd**2
  rhop=(mrr-2*mrnum)/(4*mp.pi)
  numeric=-P-delta*rhop/(4*rho1)
  errs.append(dict(points_per_width=k,accel=str(numeric),error=str(abs(numeric-(P*(lam-1)+5*delta/6)))))
 # Samples are diagnostics; all-r positivity and no trapping are analytic in the text.
 points=[mp.mpf('0.004')+mp.mpf('0.018')*j for j in range(280)]+[1+h*j/100 for j in range(-100,101)]
 assert all(shell(z)[1]>0 for z in points)
 assert all(1-2*shell(z)[0]/z>=delta-mp.eps*16 for z in points)
 action=P*(lam-1)+5*delta/6
 W0=mp.sqrt(delta)
 direct_force=(action+P)/W0
 assert (action>0)==(lam>1)
 assert er<mp.mpf('1e-49')
 assert mp.mpf(errs[-1]['error'])<mp.mpf('8e-6')
 return dict(F=str(delta),lambda_value=str(lam),h=str(h),K=str(K),areal_accel=str(action),
             proper_pressure_accel=str(direct_force),theta_out=str(2*W0),theta_in=str(-2*W0),
             quadrature_mass_residual=str(er),refinement=errs)

slices=[mass_slice(mp.mpf(z),mp.mpf(lam)) for z in ['0.1','0.01','0.0001','0.000001'] for lam in ['0','0.5','2']]
o=dict(hypotheses='non-dissipative confined regular shell, areal radius units at R=1',precision=mp.mp.dps,source='arXiv:0707.2794v2 Eqs. 15, 34, 36–40',analytic_force=forces,causal_neutral_initial_slices=slices)
Path('results.json').write_text(json.dumps(o,indent=2)+'\n')
for z in slices[2::3]:
 print('F',float(z['F']),'proper drive',float(z['proper_pressure_accel']),'areal accel',float(z['areal_accel']),
 'quadrature err',float(z['quadrature_mass_residual']),'last FD err',float(z['refinement'][-1]['error']))
print('Verified symbolic force identities, 30 extremality cases, 12 constrained EOS slices and 72 centered derivative replays.')
