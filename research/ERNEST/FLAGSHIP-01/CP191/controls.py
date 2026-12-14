import json,math,itertools
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from concurrent.futures import ProcessPoolExecutor
from star import star

def trial(args):
 pc,r,k,sign,frac,cut,rtol=args
 mt,compact,a0=star(pc); M=9*compact
 Va=mt(r)[0]/r
 om=max(2.01,k*Va*frac)
 r0=min(1e-5,.0001*a0/om)
 # After a negative angular-index rotation, the effective mass changes sign.
 def rhs(x,u):
  alpha,root,_=mt(x); ang=k*alpha/x;m=sign*alpha
  h=u[0]; cs=math.cos(2*h);ss=math.sin(2*h)
  return ((-om+m*cs+ang*ss)/(alpha*root),(-ang*cs+m*ss)/(alpha*root))
 L=max(40.,cut*(k+1)/om); t=np.array([math.pi/2-(om+sign*a0)*r0/(a0*(2*k+1)),0.]);probe=None
 edges=sorted(set([r0,r,18.,L]))
 for u,v in zip(edges,edges[1:]):
  s=solve_ivp(rhs,(u,v),t,method='DOP853',rtol=rtol,atol=.1*rtol,max_step=min(v-u,.45/om))
  assert s.success
  t=s.y[:,-1]
  if v==r:probe=t.copy()
 F=1-2*M/L; Fr=2*M/L**2;a=math.sqrt(F); ar=M/(a*L**2)
 arr=-2*M/(a*L**3)-M**2/(a**3*L**4)
 B=om+sign*a; Bx=sign*F*ar; Bxx=sign*F*(Fr*ar+F*arr)
 V=a/L; Vx=-V*V*(1-3*M/L)/a
 U=a*a+k*k*V*V-k*Vx+k*V*Bx/B-Bxx/(2*B)+.75*(Bx/B)**2
 g,h=math.cos(t[0]),math.sin(t[0])
 y=g/math.sqrt(B); yp=(-k*V*g+B*h)/math.sqrt(B)-.5*Bx/B*y
 q=math.sqrt(om*om-1)
 J=yp*yp+(om*om-U)*y*y
 # Finite-cutoff approximate amplitude, tested by farther-cutoff refinements.
 C=math.exp(probe[1]-t[1])*math.sqrt(q/(math.pi*J))
 gp,hp=C*math.cos(probe[0]),C*math.sin(probe[0])
 # Asymptotic positive-energy amplitude in dω; dω vs dq factor.
 assert abs((om+sign)/(math.pi*q) - ((om+sign)/(math.pi*om))*(om/q))<1e-12
 return dict(pc=pc,r=r,k=k,sign=sign,frac=frac,energy=om,omega_over_kV=om/(k*Va),tail_u_minus_m2=U-1,cut=L,g=gp,h=hp,d=hp-gp)

def algebra():
 # Exact signed mass mixing in f=(g+h)/2, d=h-g.
 import random
 from fractions import Fraction as F
 rng=random.Random(191)
 for it in range(300):
  g,h,gp,hp,mu=[F(rng.randrange(-99,99),19) for _ in range(5)]
  f,fp=(g+h)/2,(gp+hp)/2;d,dp=h-g,hp-gp
  assert mu*(h*hp-g*gp)==mu*(f*dp+d*fp)

if __name__=='__main__':
 algebra()
 tasks=[(p,r,k,m,f,16.,2e-10) for p,r,k,m,f in itertools.product([.14,.32],[4.,12.],[32,96],[-1,1],[.79,1.,1.37,2.05])]
 ref=[q[:5]+(28.,4e-12) for q in tasks if q[2]==96 and q[4] in (.79,1.)]
 with ProcessPoolExecutor(max_workers=8) as pool:
  rows=list(pool.map(trial,tasks));rs=list(pool.map(trial,ref))
 dif=[]
 for t in rs:
  q=next(x for x in rows if all(t[k]==x[k] for k in ('pc','r','k','sign','frac')))
  dif.append(max(abs(t[z]-q[z]) for z in ('g','h','d')))
  assert dif[-1]<.04
 ans=dict(rows=rows,refinements=rs,max_leg_difference=max(dif),max_abs_d=max(abs(x['d']) for x in rows),tail_below_mass_at_cutoff=int(sum(x['tail_u_minus_m2']<0 for x in rs)))
 Path('result.json').write_text(json.dumps(ans,indent=2)+'\n')
 print({k:v for k,v in ans.items() if k not in ('rows','refinements')},len(rows),len(rs),flush=True)
