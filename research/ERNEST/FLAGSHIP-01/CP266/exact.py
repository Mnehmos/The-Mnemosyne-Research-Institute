"""Deterministic rational identity/cap regression checks, not a substitute for the proof."""
from fractions import Fraction as F
from random import Random
rng=Random(266)
z=lambda:F(rng.randint(1,99),rng.randint(1,50))
for i in range(1500):
 R,D,V,G=z(),z(),z(),z()
 Dp,B=z()-z(),z()-z()
 K=R*V;Rp=-D;mu=(R-D*K)/2
 Vp=(B-2*mu/R)/R
 assert Rp*V+R*Vp==B-1
 mup=(Rp-Dp*K-D*(B-1))/2
 assert mup==-(D*B+K*Dp)/2
 # Optical cap deadline, same invariant ratio after an affine boost.
 C,c,b= z(),z(),1-z()
 ratio=C*K/(D*(1-b))
 assert (C*c*c)*(K/c)/((D*c)*(1-b))==ratio
 assert ratio==C*R*(D*V)/(D*D*(1-b))
 # Constant rates are an exact comparison control.
 earliest=D/C;limit=K/(1-b)
 assert (K+(b-1)*earliest>0)==(ratio>1)
print('1500 exact product, mass, normalization and affine deadline checks passed.')
for i in range(200):
 # Ingoing Eddington-Finkelstein n=-∂_R, l=2∂_v+F∂_R.
 # Maxwell stress has T_nn=0 and T_ln=Qe²/(4πGR⁴).
 R=z()+2; rm=F(1); qe=F(i%10,10)
 V=1-2*rm/R+qe**2/R**2
 K=R*V
 mu=rm-qe**2/(2*R)
 assert mu==(R-K)/2 and K>0
 B=qe**2/R**2
 mu_R=qe**2/(2*R**2)
 assert -mu_R==-B/2
 assert -(1-qe**2/R**2)==B-1
print('200 Schwarzschild/Reissner–Nordström sign and normalization controls passed.')
