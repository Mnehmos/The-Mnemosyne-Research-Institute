import json,math
from pathlib import Path
from star import star
r=json.load(open('result.json'))
assert len(r['rows'])==64 and len(r['refinements'])==16
assert min(x['omega_over_kV'] for x in r['rows'])>.75
assert r['max_leg_difference']<.00044
assert .60<r['max_abs_d']<.61
def u(R,M,k,w,mu):
 F=1-2*M/R; Fr=2*M/R**2;a=math.sqrt(F); ar=M/(a*R**2)
 arr=-2*M/(a*R**3)-M*M/(a**3*R**4)
 B=w+mu*a; Bx=mu*F*ar; Bxx=mu*F*(Fr*ar+F*arr)
 V=a/R; Vx=-V*V*(1-3*M/R)/a
 return a*a+k*k*V*V-k*Vx+k*V*Bx/B-Bxx/(2*B)+.75*(Bx/B)**2
out=[]
for pc in (.14,.32):
 M=9*star(pc)[1]
 for k in (32,96):
  for mass in (-1,1):
   rr=[1e5,1e6]
   v=[u(q,M,k,10,mass) for q in rr]
   assert v[0]<v[1]<1
   out.append(dict(pc=pc,k=k,sign=mass,radii=rr,U=v,
     at_1e6_fraction_of_asymptotic=rr[1]*(1-v[1])/(2*M)))
print('Both masses and both star backgrounds exhibit an upward far tail.')
Path('tail_check.json').write_text(json.dumps(out,indent=2)+'\n')
