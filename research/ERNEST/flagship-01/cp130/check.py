import json
from pathlib import Path
import numpy as np
from scipy.special import expit
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
R=50;G=.01;q=1/(8*np.pi*G*R*R)
z=json.loads(Path('result.json').read_text())[-1]
row=z['rows'][1]
pa=np.load('profiles.npz'); r=pa['radius']; p=pa['stress']
den=CubicSpline(r,p[:,0]); j=CubicSpline(r,p[:,2])
def dust(x):
    u=(x-35)/5
    sw=0 if u<=0 else 1 if u>=1 else expit(1/(1-u)-1/u)
    bump=np.exp(1-1/(1-(x/42)**2)) if x<42 else 0
    return q*(sw*z['reserve_frac']*np.exp(-((x-R)/row['width'])**2)+row['amp']*bump)
def derivative(x,f):
    return [8*np.pi*G*x*x*(den(x)+dust(x)+np.sqrt(max(0,f[0]/x))*j(x))]
def solve(xs,xf,m):
    return solve_ivp(derivative,(xs,xf),[m],atol=1e-13,rtol=5e-12,max_step=.04,method="DOP853")
s=.0005
out=dict(convention='mu=r*C',independent_solver='DOP853',width=row['width'],
         C_R=float(solve(s,R,8*np.pi*G/3*(den(0)+dust(0))*s**3).y[0,-1]/R),
         C_180=float(solve(R,180,R).y[0,-1]/180),
         C_180_reference=row['c_end'])
assert abs(out['C_R']-1)<2e-7 and abs(out['C_180']-out['C_180_reference'])<2e-7
Path('check.json').write_text(json.dumps(out,indent=2)+'\n')
print(out)
