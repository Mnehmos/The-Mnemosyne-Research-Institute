"""Finite-frequency massless radial controls; no proof by sampling."""
import json,math
import numpy as np
from scipy.integrate import solve_ivp
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
def star(pc):
 def rhs(s,y):
  p,h=y
  return [-s*(1+2*p)*(h+p)/(1-2*s*s*h),(1+p-3*h)/s]
 def surf(s,y):return y[0]
 surf.terminal=True
 s0=1e-6;q=(1+4*pc)/3
 sol=solve_ivp(rhs,(s0,2),(pc-.5*(1+2*pc)*q*s0*s0,(1+pc)/3),events=surf,
  dense_output=True,method='DOP853',rtol=1e-12,atol=1e-13,max_step=.02)
 s=sol.t[-1];h=sol.y[1,-1];C=2*s*s*h;R=18;M=C*R/2
 a0=np.sqrt((1-C)/(1+2*pc))
 def metric(r):
  if r>=R:
   u=M/r;F=1-2*u;al=math.sqrt(F);D=1-3*u
  else:
   z=s*r/R;p,h=sol.sol(max(s0,z));u=z*z*h;F=1-2*u;D=1-3*u-z*z*p;al=math.sqrt((1-C)/(1+2*p))
  return al,math.sqrt(F),D
 return metric,C,a0
