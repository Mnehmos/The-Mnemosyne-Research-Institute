"""Exact-sign first variations with an independent original-tensor verification."""
import json,sys
from pathlib import Path
from fractions import Fraction as F
from scipy.integrate import quad
from multi import exact,stress
sys.path.insert(0,str(Path(__file__).resolve().parent/'cp256'))
from exact import exact_integral,plus,times,R,P
seed=json.load(open('cp256/mixture_exact.json'))
widths=list(map(F,seed['widths']))
c=[list(map(F,cc)) for cc in seed['coefficients']]
ell=F(5)
out=[]
for T,expect in [(F(19,10),-1),(F(21,10),1),(F(11,5),1)]:
 A=exact_integral(ell,T/ell,widths);v=(0,0)
 for i in range(len(widths)):
  for j in range(len(widths)):
   v=plus(v,times(R(sum(z[i]*z[j] for z in c)),A[i][j]))
 assert expect*v[0]>0 and expect*v[1]>0
 def integrand(t):
  x=5-t
  return x*sum(stress(a,x)[-2] for a in exact(x,t))
 i,eps=quad(integrand,0,float(T),epsabs=1e-12,epsrel=1e-11)
 assert abs(float(F(sum(v),2*P))-i)<2e-12
 out.append(dict(T=str(T),past_annulus_min_x=float(ell-2*T),enclosure=str([str(F(k,P)) for k in v]),numerical=i,quadrature_error_estimate=eps,
                first_variation=-4*3.141592653589793*i))
print(json.dumps(out,indent=2))
