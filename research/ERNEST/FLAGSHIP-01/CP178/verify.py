import json,math
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.integrate import solve_ivp
from previous import Star
pi=math.pi
def cap(pc,rhos,alpha_floor,R=18.):
 # These are input inequalities, not asserted rigorous outputs of TOV integration.
 p=pc*rhos;rho=(1+pc)*rhos
 z=8*pi*rho/3
 m=1.; b=1/alpha_floor
 def factors(r):
  h=1-z*r*r
  ka=math.sqrt((b*b-1)/h)
  red=math.exp(2*pi*(rho/3+p)*r*r/h)
  return ka,red
 rtop=min(R,.99/math.sqrt(z))
 rr=brentq(lambda r:r*factors(r)[0]-pi,1e-5,rtop,xtol=5e-15)
 k,zred=factors(rr)
 A=zred*2*k**3/pi
 wr=2/(1+math.sqrt(1-z*rr**2))
 sub=(1+1/zred)/(k*wr)
 Ap=A/(1+sub**2)
 C=1/(2*pi)
 def ncap(beta):
  return C*sum(v*(math.sqrt(beta*b+s)-math.sqrt(beta+s))**2 for s,v in [(-1,A),(1,Ap)])/12
 opt=minimize_scalar(ncap,bounds=(1+1e-10,4),method='bounded')
 bound=ncap(4)
 pos=ncap(opt.x)
 return dict(pc=pc,rhos_upper=rhos,alpha_floor=alpha_floor,local_energy_ceiling=b,R0=rr,local_K=k*k,lapse_ratio_bound=zred,
             all_radial_amplitude_sq_bound_minus=A,all_radial_amplitude_sq_bound_plus=Ap,positive_parity_subordinate_coeff=sub,center_deficit_bound=bound,rho_nonnegative_t=(4-opt.x)/3,center_rho_nonnegative_deficit_bound=pos)
def direct(pc,test):
 st=Star(pc,18)
 aa=st.aS/math.sqrt(1+2*pc)
 r0=1e-4; rr=test['R0']; K=test['local_K']
 checks=[]; subchecks=[]
 for k in [-1,1]:
  for w in np.linspace(aa,1,21):
   def ode(r,Y):
    ap,L,_=st.metric(r);F,S=Y
    cplus=L*(1+w/ap);cminus=L*(1-w/ap)
    c1,c2=(cplus,cminus) if k<0 else (cminus,cplus)
    return [(L-1)*F/r+c1*S,c2*F-(L+1)*S/r]
   coeff=(1-w/aa) if k<0 else (1+w/aa)
   q=np.linspace(r0,rr,201)
   u=solve_ivp(ode,[r0,rr],[1,coeff*r0/3],t_eval=q,rtol=2e-10,atol=1e-12)
   lower=np.sinc(np.sqrt(K)*q/pi)
   checks.append(float(np.min(u.y[0]-lower)))
   assert checks[-1]>-3e-8
   if k>0:
    from scipy.special import spherical_jn
    sec=test['positive_parity_subordinate_coeff']*spherical_jn(1,np.sqrt(K)*q)
    subchecks.append(float(np.min(u.y[1]-sec)))
    assert subchecks[-1]>-3e-8
 return dict(actual_rhos=st.rhoS,actual_alpha=aa,fluid_center=st.rhoS*(1+2*pc),min_comparison_margin=min(checks),min_subordinate_margin=min(subchecks),
             ratio_eta01=test['center_deficit_bound']*.01/(st.rhoS*(1+2*pc)),
             ratio_rho_nonnegative_eta01=test['center_rho_nonnegative_deficit_bound']*.01/(st.rhoS*(1+2*pc)))
if __name__=='__main__':
 out=[]
 for pc,rh,al in [(0.14,.000117,.720),(0.32,.000165,.550)]:
  x=cap(pc,rh,al)
  floor={.14:.000116,.32:.000163}[pc]
  x['rhos_floor_input']=floor
  x['conditional_robust_ratio_eta01']=x['center_deficit_bound']*.01/(floor*(1+2*pc))
  x['conditional_robust_ratio_density_positive_eta01']=x['center_rho_nonnegative_deficit_bound']*.01/(floor*(1+2*pc))
  c=direct(pc,x)
  assert floor<c['actual_rhos']<rh and c['actual_alpha']>al and x['conditional_robust_ratio_eta01']<1
  out.append(dict(**x,**c))
 with open('result.json','w') as f:json.dump(out,f,indent=2);f.write('\n')
 print(json.dumps(out,indent=2))
