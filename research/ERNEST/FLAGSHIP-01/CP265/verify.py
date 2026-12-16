from math import sin,cos,tan,pi
import csv,random
from scipy.integrate import quad
rng=random.Random(265)
for _ in range(1000):
 r0,L,q,M,D=(rng.uniform(.1,4) for _ in range(5))
 tmin=D/q
 T=tmin+rng.uniform(0,3)
 a=quad(lambda t:max(D-q*t,0),0,T,points=[tmin])[0]
 b=quad(lambda t:min(D,q*(T-t)),0,T,points=[T-tmin])[0]
 assert abs(a-D*D/(2*q))<1e-12
 assert abs(b-(D*T-D*D/(2*q)))<1e-12
 # On an arbitrary spherical null geometry F=LD, R'=-D, the differentiated
 # mass matches the unified first law with C=T_ln, N=T_nn as below.
 F=rng.uniform(.01,.99); D=F/L; m=(1-F)*r0/2
 C,N=[rng.uniform(-1,1) for _ in range(2)]
 Dp=4*pi*r0*N
 Lp=-2*m/r0**2+4*pi*r0*C
 Fp=Lp*D+L*Dp
 mp=(-(1-F)*D-r0*Fp)/2
 expected=-2*pi*r0*r0*(C*D+L*N)
 assert abs(mp-expected)<1e-11

with open('results.csv','w',newline='') as f:
 w=csv.writer(f,lineterminator='\n')
 w.writerow('epsilon width alpha R_start D_start M_start L_reference min_gain min_gain_over_M gain_ratio_times_w2 leading_coefficient flux_resid'.split())
 for e in [0.,.0005,.01,.04]:
  A=1.; d,c=2,1
  eta0=c*e;a0=cos(eta0/2)**2
  eta_c=pi/2-(d-c)*e
  a=lambda t:cos(t/2)**2
  for width in [.1,.035,.01,.003,.001,.0003]:
   v=eta_c-width
   chi=width
   R=a(v)*sin(chi)
   D=a0/a(v)*(tan(v/2)*sin(chi)+cos(chi))
   L=a(v)/a0*(-tan(v/2)*sin(chi)+cos(chi))
   m=.5*sin(chi)**3
   F=1-2*m/R
   assert abs(F-L*D)<8e-16
   P=quad(lambda t:a(t)**2/a0,v,eta_c,epsabs=1e-18)[0]
   rho=3/(8*pi*a(v)**3)
   src=-2*pi*R**2*(D*rho+L*rho*(a0/a(v))**2)
   diff=-1.5*sin(chi)**2*cos(chi)*a0/a(v)**2
   flux_err=abs(src-diff)
   assert flux_err<4e-16
   for alpha in [1.,2.,4.,8.]:
    Q=alpha*D/P
    min_gain=(R*F-D*P+D*D/(2*Q))/2
    z=min_gain/m*width**2
    constant=a(eta_c)/(2*alpha)
    if width<=.001: assert abs(z-constant)<.002
    w.writerow([e,width,alpha,R,D,m,P,min_gain,min_gain/m,z,constant,flux_err])
print('1000 exact-form candidate checks, 24 dust starts, 96 finite-cap mass tests.')
