"""Independent exact smooth marginal LTB references and central-pressure discriminator."""
import json,math,numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from pg import profile
from sphere import EOS
a,L=.2,1.45
m,mp,ts,ex,prior=profile(a,L)
# Derivative has one positive zero. This condition does not use minimizing the code's tAH function.
zz=brentq(lambda z:1.5*ts(0)*z*(1+z**4)**(9/8)-4*a*L**3,.1,5,xtol=8e-15)
ahi=L*zz; t_ah=ts(ahi)-4*m(ahi)/3; r_ah=2*m(ahi)
assert abs(t_ah-prior[0])<1e-10 and t_ah<ts(0)
def speed(t,y):return 1-ex(t,np.asarray(y))[3]
def event(t,y):return float(speed(t,y)[0])
ref=solve_ivp(speed,(.82,.97),[.62],events=event,atol=2e-13,rtol=2e-12,max_step=.002)
pressure={}
for kind in ('switch','control'):
 eos=EOS(kind,.05); d0=3*a; y0=.002*d0; p0=eos.p(d0-3*y0)+y0
 pressure[kind]=dict(p=p0,Hdot_analytic=-3*a-p0)
 if __import__("os").path.exists('result_'+('p1024' if kind=='switch' else 'pcontre')+'.json'):
    j=json.load(open('result_'+('p1024' if kind=='switch' else 'pcontre')+'.json'))
    h1,h2=j['hist'][:2]
    pressure[kind]['early_Hdot']=(h2['H']-h1['H'])/(h2['t']-h1['t'])
print(json.dumps(dict(initial_peak=2*a*L**2*math.sqrt(2)/3**.75,first_AH=t_ah,first_AH_areal=r_ah,first_AH_label=ahi,first_center_focusing=ts(0),fixed_ray_first_cross=float(ref.t_events[0][0]),
                 fixed_ray_cross_r=float(ref.y_events[0][0,0]),pressures=pressure),indent=2))
