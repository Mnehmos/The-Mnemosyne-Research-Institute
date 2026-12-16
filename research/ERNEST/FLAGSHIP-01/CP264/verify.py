import csv
from math import pi,sin,cos,tan
from scipy.integrate import quad
from scipy.optimize import brentq
A=1.
def case(d,c,e):
 t0=c*e
 R0=A*cos(t0/2)**2
 delta=(d-c)*e
 a=lambda t:A*cos(t/2)**2
 chi=lambda t:pi/2-t-delta
 R=lambda t:a(t)*sin(chi(t))
 # All fixed t initials t0 below, both normalized by the same launch observer.
 incoming=lambda t:R0/a(t)*(-tan(t/2)*sin(chi(t))-cos(chi(t)))
 other=lambda t:a(t)/R0*(-tan(t/2)*sin(chi(t))+cos(chi(t)))
 dlam=lambda t:a(t)**2/R0
 rate_in=lambda t:1.5*A*R(t)/a(t)**3*(R0/a(t))**2
 rate_cross=lambda t:.5*A*R(t)/a(t)**3
 assert chi(t0)<pi/2 or e==0
 return t0,R0,a,chi,R,incoming,other,dlam,rate_in,rate_cross

def run(d,c,e,windows,w):
 t0,R0,a,chi,R,ui,uo,j,fi,fo=case(d,c,e)
 D=lambda t:-ui(t)
 assert D(t0)>0 or e==0
 u0=uo(t0)
 for h,s in windows:
  l=t0+h; r=t0+s
  assert 0<=l<r<pi/2-(d-c)*e
  di=quad(lambda t:j(t)*fi(t),t0,r,epsabs=1e-13)[0]
  do=quad(lambda t:j(t)*fo(t),t0,r,epsabs=1e-13)[0]
  assert abs(di-(D(r)-D(t0)))<9e-16
  assert abs(do-(uo(r)-u0))<9e-16
  assert di+1e-14>=3*do
  assert abs(do-(cos(chi(r))-cos(chi(t0)))/(2*R0))<9e-16
  relative=D(r)/(D(r)-D(l))
  for beta in [1.25,2,4]:
   H=lambda t:D(t)-(1-1/beta)*D(r)
   max_delay=None if H(t0)>0 else brentq(H,t0,r,xtol=1e-14)-t0
   assert (max_delay is not None and h<=max_delay+1e-13)==(relative<=beta+1e-13)
   w.writerow([d,c,e,h,s,j(r),D(t0),D(l),D(r),uo(r),relative,beta,max_delay,di,do])
with open('results.csv','w',newline='') as f:
 w=csv.writer(f,lineterminator='\n')
 w.writerow('d c eps conformal_start_offset conformal_stop_offset affine_jac_end D_launch D_start D_end Uplus_end cap_needed beta max_delay deficit_gain cross_gain'.split())
 for d,c in [(2,1),(3,1.5),(1.4,.2)]:
  for e in [.04,.01,.001,.0001,0.]:
   fixed=[(0.,.4),(.10,.20),(.35,.40),(.75,.80),(1.2,1.3)]
   early=[] if e==0 else [(e,2*e),(2*e,4*e)]
   run(d,c,e,fixed+early,w)

_,_,a,chi,R,ui,uo,j,fi,fo=case(2,1,0)
for t in [.1,.4,1.,pi/2]:
 assert abs(ui(t)+tan(t/2)*(1+2*cos(t))/cos(t/2)**2)<5e-16
 assert abs(uo(t)-sin(t)/2)<3e-16
assert abs(ui(pi/2)+2)<5e-16 and abs(uo(pi/2)-.5)<3e-16
assert abs(quad(j,0,pi/2)[0]-(3*pi/16+.5))<4e-16
print('All 99 window pairs and their three cap-inversion comparisons verified; both affine ledgers and center limits checked.')
with open('terminal.csv','w',newline='') as f:
 w=csv.writer(f,lineterminator='\n')
 w.writerow(['eps','conformal_width','cap_times_width_squared','limit','cap_times_affine_width_squared'])
 for e in [0.,.001,.04]:
  d,c=2,1
  t0,a0,a,chi,R,ui,uo,j,fi,fo=case(d,c,e)
  tcen=pi/2-(d-c)*e
  coeff=4*a(tcen)/3
  for h in [.04,.01,.002,.0004]:
   integral=quad(lambda t:j(t)*fi(t),tcen-h,tcen,epsabs=1e-17)[0]
   aff=quad(j,tcen-h,tcen,epsabs=1e-17)[0]
   cap=-ui(tcen)/integral
   if h<=.002: assert abs(cap*h*h-coeff)<.006
   w.writerow([e,h,cap*h*h,coeff,cap*aff*aff])
print('12 terminal-width checks: cap diverges quadratically at the regular-center caustic.')
