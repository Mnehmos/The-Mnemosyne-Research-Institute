import json,numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp
data=json.load(open('result.json'))
out=[]
for a in data:
 if a['n']!=52:continue
 for name in ('necessary','inward','envelope'):
    o=a[name]
    if o['lower']<=1:continue
    R=a['R'];z=.01;q=a['q'];prof=np.asarray(o['profile_check']['profile'])
    r=R+np.arange(len(prof))/8
    assert abs(prof[0].sum()/q-o['constraints'][0])<2e-7
    rho_d=max(0,q-prof[0].sum())
    res=[]
    for width in (.125,.25,.5):
     for step in (2,1):
        s=CubicSpline(r[::step],prof[::step])
        def rhs(x,y):
            c=1+y[0]
            rho,j=s(x)
            dust=rho_d*np.exp(-((x-R)/width)**2)
            return [(8*np.pi*z*x*x*(rho+dust+np.sqrt(max(c,1e-10))*j)-c)/x]
        sol=solve_ivp(rhs,[R,r[-1]],[0.],t_eval=np.linspace(R,r[-1],481),
              max_step=.03,rtol=1e-10,atol=1e-12)
        assert sol.success
        c=sol.y[0]+1
        assert c.min()>0
        res.append(dict(width=width,profile_step=step,max_compactness=float(c.max()),
             positive_excess=float(max(c[1:]-1)),end_compactness=float(c[-1]),
             at_025=float(c[10]),max_location=float(sol.t[c.argmax()])))
    out.append(dict(R=R,m=a['m'],mode=name,dust_filling_fraction=rho_d/q,checks=res))
print(json.dumps(out,indent=2))
