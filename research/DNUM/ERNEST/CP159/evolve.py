import json
import numpy as np
from scipy.integrate import quad,solve_ivp
from matplotlib import pyplot as plt
L=2.; a=-.8; b=.25; rho=1.7
F=np.log(rho); opt=b-a+F*F/L
def shape(z):return z*z*z*(10-15*z+6*z*z),30*z*z*(1-z)**2
def go(eps,maxstep):
 p=(F-.5*eps*(a+b))/(L-eps)
 def yd(t):
  if t<eps:
   h,dh=shape(t/eps);return a+(p-a)*h,(p-a)*dh/eps
  if t>L-eps:
   h,dh=shape((t-L+eps)/eps);return p+(b-p)*h,(b-p)*dh/eps
  return p,0.
 def den(t):
  y,z=yd(t);return z+y*y
 def rhs(t,w):
  return [w[1],den(t)*w[0],den(t)]
 ol=solve_ivp(rhs,(0,L),[1.,a,0],rtol=1e-11,atol=1e-13,max_step=eps/maxstep,dense_output=True,method='DOP853')
 R,V,D=ol.y[:,-1]
 vals=[quad(lambda t:yd(t)[0]**2,A,B,epsabs=1e-13)[0] for A,B in [(0,eps),(eps,L-eps),(L-eps,L)]]
 exact=b-a+sum(vals)
 assert abs(R-rho)<1e-8 and abs(V/R-b)<1e-8 and abs(D-exact)<1e-8
 assert exact>opt
 return dict(eps=eps,steps=ol.nfev,R=float(R),yfinal=float(V/R),dose=float(D),dose_error=float(D-exact),excess=exact-opt),yd
def capped(C):
 q=np.sqrt(C)
 # Constant cap r''=C*r gives the fastest first crossing in y.
 vat=lambda t:q*np.sinh(q*t)+a*np.cosh(q*t)
 if a<=-q:
  return dict(C=C,reverse=False,center=float(np.arctanh(-q/a)/q))
 t=(np.arctanh(b/q)-np.arctanh(a/q))/q
 R=np.cosh(q*t)+(a/q)*np.sinh(q*t)
 assert abs(vat(t)/R-b)<1e-13
 return dict(C=C,reverse=True,min_affine_time=float(t),R_under_comparator=float(R))
def main():
 rows=[]; hist={}
 for e in (.4,.2,.1,.05,.025,.0125):
  for dx in (4,8,16):
   r,fun=go(e,dx);rows.append(r)
  hist[e]=fun
 seq=[x['excess'] for x in rows if x['eps']<=.1][2::3]
 assert all(1.9<x/y<2.1 for x,y in zip(seq,seq[1:])),seq
 caps=[capped(C) for C in (.5,.65,.75,1.,2.)]
 fig,ax=plt.subplots(1,2,figsize=(7.4,2.65),layout='constrained')
 t=np.linspace(0,L,450)
 for e in (.4,.1,.025):ax[0].plot(t,[hist[e](i)[0] for i in t],label=f'edge {e:g}')
 ax[0].set(xlabel='Affine parameter',ylabel='Logarithmic expansion y');ax[0].legend(fontsize=7)
 fin=rows[2::3];ax[1].loglog([i['eps'] for i in fin],[i['excess'] for i in fin],'o-',label='smooth profiles')
 ax[1].loglog([.0125,.4],[.004,.128],':',label='linear scaling')
 ax[1].set(xlabel='Endpoint layer width',ylabel='Dose above sharp infimum');ax[1].legend(fontsize=7)
 fig.savefig('budget.png',dpi=180)
 with open('result.json','w') as f: json.dump(dict(alpha=a,beta=b,length=L,ratio=rho,infimum=opt,rows=rows,cap=caps),f,indent=2);f.write('\n')
 print(opt,caps,fin[-1])
if __name__=='__main__':main()
