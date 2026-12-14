import json, numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from matplotlib import pyplot as plt
def w(s):
 if s<=.5 or s>=7:return 0.
 if s<1:
  j=(s-.5)/.5;return j**3*(10-15*j+6*j*j)
 if s<=6:return 1.
 j=7-s;return j**3*(10-15*j+6*j*j)
def go(p,b,N):
 rt=np.sqrt(p);chi0=2.
 def rhs(s,y):
  return [-np.exp(-(1-p)*s),-b*rt*w(s),np.exp(-(1+p)*s)]
 sol=solve_ivp(rhs,(0,8),[chi0,0,0],dense_output=True,max_step=1./N,atol=1e-13,rtol=2e-12,method='DOP853')
 def at(s):
  v=np.asarray(s);x=np.exp(-v);chi,ell,lam=sol.sol(v);Q=np.exp(2*ell);rE=x**p*chi;rJ=rE*np.exp(-ell)
  z=x**(-p)*(p/x+x**(-p)/chi)
  W=np.array([w(float(k)) for k in np.ravel(v)]).reshape(v.shape)
  B=(b*rt*W-p)*chi*x**(p-1)
  return chi,Q,rE,rJ,z,B,lam
 ss=np.linspace(0,8,1601);chi,F,rE,rJ,z,B,lam=at(ss)
 q=(np.sqrt(1+b*b)-1)/2
 assert np.all(chi>0) and np.max(abs(chi-(chi0-(1-np.exp(-(1-p)*ss))/(1-p))))<3e-11
 assert np.max(abs(lam-(1-np.exp(-(1+p)*ss))/(1+p)))<3e-11
 assert np.max(abs(np.minimum(np.diff(z),0)))<1e-11 and np.max(np.diff(rE))<0
 # The pairwise constraint holds even where both physical expansions are positive.
 F0=rJ/z**q
 assert np.max(np.diff(F0))<4e-11
 idx=np.where(np.diff(B>1))[0]
 roots=[brentq(lambda s:float(at(s)[5]-1),ss[i],ss[i+1]) for i in idx]
 val=dict(p=p,b=b,N=N,s_on_off=roots,F_min=float(F.min()),peak_B=float(B.max()),Jordan_min_relative=float(rJ.min()/rJ[0]),Einstein_contracts=True)
 if len(roots)==2:
  s,t=roots; X=at(s);Y=at(t); gain=Y[3]/X[3];burden=Y[4]/X[4]
  assert gain>1. and gain<burden**q
  val.update(gain=float(gain),z_ratio=float(burden),ledger_limit=float(burden**q),plateau_affine_span=float(Y[-1]-X[-1]),rJordan_on=float(X[3]),rJordan_off=float(Y[3]))
 return val,(ss,rE,rJ,B)
def main():
 cases=[]; fig,ax=plt.subplots(1,2,figsize=(7.8,2.45),layout='constrained')
 for p,b in [(.06,0.),(.06,.10),(.06,.55),(.075,.55)]:
  for N in (32,64,128):
   r,C=go(p,b,N);cases.append(r)
  if b>=.5:
   assert len(r['s_on_off'])==2
   assert max(abs(a-c) for a,c in zip(cases[-2]['s_on_off'],r['s_on_off']))<1e-8
  else:assert not r['s_on_off']
  if p==.06:
   ss,rE,rJ,B=C;ax[0].plot(ss,B,label=f'coupling={b:g}')
   ax[1].plot(ss,rJ,label=f'Jordan, {b:g}')
   if b==0:ax[1].plot(ss,rE,':',color='black',label='Einstein')
  print(r)
 ax[0].axhline(1,color='gray',lw=.6);ax[0].set(xlabel='Collapse log-clock s',ylabel='Jordan $H_J R_J$')
 ax[1].set(xlabel='Collapse log-clock s',ylabel='Areal radius along ingoing ray')
 for a in ax:a.legend(fontsize=7)
 fig.savefig('frame.png',dpi=180)
 with open('result.json','w') as f:json.dump(dict(cases=cases,q_max=(np.sqrt(1+1/3)-1)/2,z_for_double=2**(2/(np.sqrt(1+1/3)-1))),f,indent=2);f.write('\n')
if __name__=='__main__':main()
