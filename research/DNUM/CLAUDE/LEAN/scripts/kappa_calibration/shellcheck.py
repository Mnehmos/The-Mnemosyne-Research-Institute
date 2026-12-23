# Shell limit (u -> infinity): dz/dx = 2 nu - (x+z)/(2(1-x)), nu in [-1,1]. Max x_+ with z(0)=0 returning to z=0.
import numpy as np
from scipy.integrate import solve_ivp
def zend(xp):
    f=lambda x,z: 2-(x+z)/(2*(1-x))      # nu=1 maximises z
    s=solve_ivp(f,[0,xp],[0.0],rtol=1e-12,atol=1e-14); return s.y[0,-1]
for xp in (0.8,0.9,0.95,0.96,0.97):
    print(xp, zend(xp))
