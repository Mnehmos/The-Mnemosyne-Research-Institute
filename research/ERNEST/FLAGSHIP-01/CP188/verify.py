"""Exact flat spherical Bessel controls and independent harmonic-kernel tests."""
from pathlib import Path
import math,json
from functools import lru_cache
import numpy as np
from scipy.special import spherical_jn
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss
P=math.pi
RATIO=(2-math.sqrt(3))/(2+math.sqrt(3))
@lru_cache(None)
def grid(n,a):
 w,d=leggauss(n);return a*w,a*d
def packet(x,d,B,c):
 u=np.exp(-.5*B*B*x*x-1j*c*B*B*x);return u/np.sqrt(np.sum(abs(u)**2*d))*d
def form(K,c):
 return float(np.real(c.conj()@K@c))
def both(y,dx,B,c,b,l=None,z=None,m=0,q=None):
 cv=packet(y,dx,B,c)
 Y=y[:,None]-y
 if q is None:
  if l is None: 
   K=(1.5+2*y[:,None]*y)*np.exp(-.5*(b*Y)**2)
   J=2*Y*np.exp(-.5*(b*Y)**2)
   return [form(K+sg*1j*J,cv) for sg in (1,-1)]
  p=z+y-.5; en=np.hypot(p,m); E=en[:,None]+en
  f=p*spherical_jn(l,p);fp=spherical_jn(l,p)+p*spherical_jn(l,p,True)
  d=z*spherical_jn(l,z,True)
  am=np.sqrt(1+m/en)
  G=am*f/d;H=am*(p/(en+m))*(fp+l*f/p)/d
  W=np.exp(-.5*(b*(en[:,None]-en))**2)
  k=l/z; E=E/z
 else:
  G=np.sin(q*(y-.5))/q
  k=np.sqrt(1-q*q);H=np.cos(q*(y-.5))+k*G;E=2
  W=np.exp(-.5*(b*Y)**2)
 GG=G[:,None]*G;HH=H[:,None]*H;GH=G[:,None]*H
 K=(E*(GG+HH)-k*(GH+GH.T))*W
 if q is None: K+=(m/z)*(HH-GG)*W
 J=E*(GH-GH.T)*W
 return [form(K+sg*1j*J,cv) for sg in (1,-1)]
def ratio(q):
 return max(0,-min(q))/max(q)
def first(l):
 nu=l+.5
 return brentq(lambda z:spherical_jn(l,z),nu,nu+3.2*nu**(1/3),xtol=1e-11)
def roots(l,q0,q1):
 ang=np.sqrt(l*(l+1))
 lo,hi=[ang/np.sqrt(1-q*q) for q in (q0,q1)]
 x=np.linspace(lo,hi,max(2,int(np.ceil((hi-lo)/(P*.75/q1)))+1))
 v=spherical_jn(l,x);i=np.flatnonzero(v[:-1]*v[1:]<0)
 return np.array([brentq(lambda z:spherical_jn(l,z),x[k],x[k+1],xtol=1e-10) for k in i])
def analytic(B,c,b):
 # psi ∝ exp[-(t+c B^2)^2/(2 B^2)]. Weighted t variance and mean.
 v=b*b*B*B/(B*B+2*b*b)
 tmean=-2*c*v
 F=np.exp(-c*c*B**4/(B*B+2*b*b))/np.sqrt(P*(B*B+2*b*b))
 D=v/B**4+(tmean/B**2+c)**2
 cross=-4*(tmean/B**2+c)
 return [2*P*F*(2*D+1.5+sg*cross) for sg in (1,-1)]
def modes(k,p,m):
 e=np.hypot(p,m);a=np.sqrt(1+m/e);l=k if k>0 else -k-1;k0=abs(k)
 g=a*p*spherical_jn(l,p)
 h=a*(p/(e+m))*p*spherical_jn(l-(1 if k>0 else -1),p) # sign(k) H
 f=(g+h)/2;d=h-g
 return e,f,d
def pos_feature(e,f,d,k,sg):
 good=(e>=1)&(e>=.75*k)
 a=np.where(good,2*e-k,1.)
 return np.where(good,np.sqrt(2*a)*f+1j*sg*2*e*d/np.sqrt(2*a),0j)
def row_audit(k,m,b,n):
 # Domain walls at the feature selector are quadrature split exactly.
 k0=abs(k);ens=[]
 lo,hi=min(1,k0/4),3*k0+4
 p0=np.unique(np.r_[np.geomspace(1e-7,hi,121), k0*np.array([.72,.75,.78,.86,.92,.99,1.,1.01,1.02,1.1,1.3,1.8]), k0+k0**(1/3)*np.linspace(-3,9,73)])
 p0=p0[p0>0]
 for p in p0:
  low=max(1e-11,p-9/b-2*m); high=p+9/b+2*m
  cut=np.sqrt(max(0,max(1.,.75*k0)**2-m*m));seg=[low]+([cut] if low<cut<high else [])+[high]
  for sign in (1,-1): # sign includes reflection by sign(k)
   integ=0.
   for L,U in zip(seg[:-1],seg[1:]):
    X,W=grid(n,1.); pp=(L+U)/2+(U-L)*X/2;ww=(U-L)*W/2
    E,f,d=modes(k,p,m);Ee,ff,dd=modes(k,pp,m);es=E+Ee
    M=2*(es-k0)*f*ff+.5*(es+k0)*d*dd+1j*sign*es*(f*dd-d*ff)+m*(f*dd+d*ff)
    U0=pos_feature(E,f,d,k0,sign);U1=pos_feature(Ee,ff,dd,k0,sign)
    R=(M-U0.conj()*U1)/np.sqrt(E*Ee)*np.exp(-.5*b*b*(E-Ee)**2)
    integ+=np.sum(ww*abs(R))
   ens.append((float(integ),float(p),sign))
 peak,p,sg=max(ens)
 return dict(kappa=k,mass=m,width=b,peak_sampled_row_integral=peak,momentum=p,sign_after_basis_change=sg,quadrature=n)
def main():
 cost=[]; errors=[]; bands=[]; rows=[]
 c=np.sqrt(3)/2
 for b in (.3,.7,1.,1.5,2.):
  for B in (2.,4.,8.,16.):
   y,w=grid(176,8/B)
   lim=both(y,w,B,c,b)
   ref=analytic(B,c,b)
   assert np.max(np.abs(np.array(lim)-ref))<1e-10
   assert ratio(ref)<=RATIO+1e-10
   cost.append(dict(width=b,B=B,numerical=lim,ratio=ratio(ref),analytical=ref,quadrature_resolves_signal=bool(max(abs(np.array(ref)))>1e-10)))
  B=max(2.,1.5*b)
  for l in (512,2048,8192,32768,65536):
   z=first(l);y,w=grid(112,8/B)
   for m in (0,1):
    ex=both(y,w,B,c,b,l,z,m)
    ref=both(y,w,B,c,b)
    y1,w1=grid(176,8/B);test=both(y1,w1,B,c,b,l,z,m)
    errors.append(float(np.max(np.abs(np.array(test)-ex))))
    rows.append(dict(width=b,mass=m,ell=l,ratio=ratio(ex),limiting_ratio=ratio(ref),exact=ex,limiting=ref))
  B=np.sqrt(3*b*b+1);y,w=grid(112,8/B)
  for q in (0,.04,.08,.12,.16,.2,.24,.28,.32,.4,.5):
   v=both(y,w,B,1.,b,q=q) if q else both(y,w,B,1.,b)
   assert v[1]>0
   bands.append(dict(width=b,q=q,forms=v,ratio=ratio(v)))
 # Fixed band stays strictly off the turning point; boundary sign checks are in table.
 lo,hi=.12,.18
 for l in (4096,8192,16384,32768,65536):
  zz=roots(l,lo,hi); gap=float(np.min(np.diff(zz))) if len(zz)>1 else None
  assert len(zz)>0 and (gap is None or gap>P/hi*.99)
  for b in (.3,1.,2.):
   B=np.sqrt(3*b*b+1); yy,dd=grid(112,8/B)
   picks=np.unique(np.linspace(0,len(zz)-1,min(8,len(zz)),dtype=int))
   for m in (0,1):
    ex=[]
    for i in picks:
     z=zz[i];q=np.sqrt(1-l*(l+1)/z**2);v=both(yy,dd,B,1,b,l,z,m)
     lim=both(yy,dd,B,1,b,q=q)
     d=z*spherical_jn(l,z,True)
     ex.append([q,v[0],v[1],lim[0],d*d/q,v[0]*z*d*d/(4*P*P),np.hypot(z,m)])
    assert max(a[1] for a in ex)<0 and min(a[2] for a in ex)>0
    rows.append(dict(width=b,mass=m,ell=l,nodes=len(zz),min_gap=gap,records=ex))
 schur=[]
 for k in (1,-1,64,-64,1024,-1024,8192,-8192):
  for m in (0.,1.):
   for b in (.3,1.,2.):
    schur.append(row_audit(k,m,b,96))
 for k in (-8192,8192):
  for b in (.3,1.,2.):schur.append(row_audit(k,0.,b,160))
 out=dict(schur_sampled_controls=schur,sharp_ratio=RATIO,cost_approach=cost,quadrature_error_max=max(errors),harmonic_band=bands,finite_controls=rows)
 Path('result.json').write_text(json.dumps(out,indent=2)+'\n')
 for b in (.3,.7,1.,1.5,2.):
  print('band',b,[(a['q'],round(a['forms'][0],7)) for a in bands if a['width']==b])
  print('cost',b,[(a['B'],a['ratio']) for a in cost if a['width']==b])
 for l in (4096,8192,16384,32768,65536):
  dump=[d for d in rows if 'nodes' in d and d['ell']==l];print(l,dump[0]['nodes'],dump[0]['min_gap'],[(d['width'],d['mass'],[round(v,8) for v in d['records'][-1]]) for d in dump])
 print('refinement max',max(errors)); print('Schur maxima',[(b, max(x['peak_sampled_row_integral'] for x in schur if x['width']==b)) for b in (.3,1.,2.)])
if __name__=='__main__':main()
