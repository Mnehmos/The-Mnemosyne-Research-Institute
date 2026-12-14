import json,numpy as np
from scipy.integrate import quad,solve_ivp
from scipy.optimize import brentq
from scipy.special import expit
from matplotlib import pyplot as plt
def S(x):
 if x<1e-6:return 0.,0.
 if x>1-1e-6:return 1.,0.
 q=expit(1/(1-x)-1/x)
 return q,q*(1-q)*((1-x)**-2+x**-2)
def W(t):
 if t<.025:return S((t-.006)/(.025-.006))[0]
 if t<=.090:return 1.
 return 1-S((t-.090)/.050)[0]
def initial(eta_i,chi_b,R2,N):
 r0=np.sin(chi_b);h=np.tan(2*(eta_i-np.pi/4)); d=np.sqrt(3*(1+h*h))
 assert R2>r0
 m0=(1+h*h)*r0**3/2
 def profiles(r):
  w,wp=S((r-r0)/(R2-r0))
  kt=h*(1-w);kp=-h*wp/(R2-r0);kl=kt+r*kp
  return -d*(1-w),kt,kl
 def rhs(r,m,i):
  pi,k,l=profiles(r); e=r*r*pi*pi/2
  return [e if i==0 else e-r*r*k*l-r*r*k*k/2]
 def go(i):
  return solve_ivp(lambda x,y:rhs(x,y,i),(r0,R2),[m0 if i==0 else r0**3/2],
   rtol=4e-13,atol=3e-14,max_step=(R2-r0)/N,method='DOP853',dense_output=True)
 m,z=go(0),go(1);r=np.linspace(r0,R2,1801);M=m.sol(r)[0];m3=z.sol(r)[0];kt=np.array([profiles(x)[1] for x in r])
 assert m.success and z.success
 err=float(np.max(abs(M-m3-r**3*kt*kt/2)))
 B=(1+h*h)*R2**2
 assert err<3e-12 and B<1 and 2*M[-1]/R2<1 and np.max(2*M/r)<B
 return dict(N=N,chi_b=chi_b,r0=float(r0),R2=R2,eta_i=eta_i,h_i=float(h),max_2M_r=float(np.max(2*M/r)),analytic_bound=float(B),ADM=float(M[-1]),constraint_cross_error=err), (r,M,r0,h)
def optics(eta_i,chi_i,B,chi_b,N):
 dt_end=np.pi/2-eta_i
 def a(t):return np.sqrt(np.sin(2*(eta_i+t))/np.sin(2*eta_i))
 def equations(t,y):
  return [-B*W(t)*np.sqrt(3)/np.sin(2*(eta_i+t)),a(t)**2,np.exp(-2*y[0])*a(t)**2]
 s=solve_ivp(equations,(0,.20),[0.,0.,0.],method='DOP853',dense_output=True,atol=4e-14,rtol=4e-13,max_step=.20/N)
 assert s.success
 def get(t):
  x=chi_i-t; e=eta_i+t; h=np.tan(2*(e-np.pi/4)); a1=a(t)
  ell,lE,lJ=s.sol(t)
  beta=B*W(t)
  rE=a1*np.sin(x); rJ=rE*np.exp(-ell)
  JE=(-h+np.sqrt(3)*beta*np.sqrt(1+h*h))*np.sin(x)
  return rE,rJ,JE-np.cos(x),JE+np.cos(x),-h*np.sin(x)+np.cos(x),float(ell),lE,lJ
 ts=np.linspace(0,.20,1000);x=np.array([get(t) for t in ts])
 ids=np.nonzero(np.diff(x[:,2]>0))[0];r=[brentq(lambda t:get(t)[2],ts[i],ts[i+1]) for i in ids]
 assert chi_b>chi_i>dt_end and chi_b>dt_end and x[0,2]<0<x[0,3]
 assert np.max(np.diff(x[:,0]))<0
 ell=get(.15)[5]
 q1=s.sol(.15)[2]+np.exp(-2*ell)*quad(lambda t:a(t)**2,.15,dt_end)[0]
 out=dict(N=N,chi_i=chi_i,chi_b=chi_b,eta_i=eta_i,B=B,initial_both_opposite=True,F_min=float(np.exp(2*ell)),
          delta_eta_on_off=r,chi_limit=float(chi_i-dt_end),causal_margin=float(chi_b-chi_i),
          Einstein_affine_to_crunch=float((1+np.cos(2*eta_i))/(2*np.sin(2*eta_i))),Jordan_affine_to_crunch=float(q1),
          core_safe_comoving_radius_at_crunch=float(chi_b-dt_end))
 if len(r)==2:
  y=get(r[0]); z=get(r[1]); gain=z[1]/y[1]
  assert gain>1 and r[-1]<.14 and min(y[4],z[4])>0
  out.update(gain=float(gain),r_on=float(y[1]),r_off=float(z[1]),Einstein_out_at_root_min=float(min(y[4],z[4])),F_on=float(np.exp(2*y[5])),F_off=float(np.exp(2*z[5])))
 return out,(ts,x)
def main():
 eta=np.pi/4+.025; initialized=[]; experiments=[]
 for e,cb,r2 in [(eta,1.2,.95),(eta,1.17,.95),(np.pi/4+.04,1.2,.95)]:
  for N in(32,64,128):
   j,d=initial(e,cb,r2,N);initialized.append(j)
  assert abs(initialized[-1]['ADM']-initialized[-2]['ADM'])<4e-11
 for e,ci,cb,b in [(eta,1.1,1.2,.55),(eta,1.08,1.17,.55),(np.pi/4+.04,1.1,1.2,.55),
       (eta,1.1,1.2,.30),(eta,1.1,1.2,0.)]:
  for N in(32,64,128):
   j,d=optics(e,ci,b,cb,N);experiments.append(j)
  if b>.5:
   assert len(j['delta_eta_on_off'])==2
   assert max(abs(a-c) for a,c in zip(j['delta_eta_on_off'],experiments[-2]['delta_eta_on_off']))<3e-9
  else:assert len(j['delta_eta_on_off'])==0
 print(initialized[2],experiments[2])
 j,(t,z)=optics(eta,1.1,.55,1.2,128)
 fig,axis=plt.subplots(1,2,figsize=(7.6,2.55),layout='constrained')
 axis[0].plot(t,z[:,0],label='Einstein radius');axis[0].plot(t,z[:,1],label='physical radius')
 for ax in axis:ax.axvspan(*j['delta_eta_on_off'],color='tab:green',alpha=.12);ax.set_xlabel('Elapsed conformal time')
 axis[0].legend(fontsize=7);axis[0].set_ylabel('Radius')
 axis[1].plot(t,z[:,2],label='Jordan ingoing');axis[1].plot(t,z[:,3],label='Jordan outgoing')
 axis[1].axhline(0,color='gray',lw=.55);axis[1].set_ylabel('Expansion sign proxy');axis[1].legend(fontsize=7)
 fig.savefig('closed.png',dpi=180)
 with open('result.json','w') as f:json.dump(dict(initial=initialized,optics=experiments),f,indent=2);f.write('\n')
if __name__=='__main__':main()
