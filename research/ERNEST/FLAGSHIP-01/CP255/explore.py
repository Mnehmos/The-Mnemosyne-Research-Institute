import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize
from numpy.polynomial.legendre import leggauss
import json
W=np.array([.6,.8,1.,1.5,2.3,3.5,5.,8.])
n=len(W)
E=6/(W[:,None]+W)**4
V=eigh(E)[1]; s=eigh(E)[0]; WHT=V/np.sqrt(s)
def form(r):
 x=np.asanyarray(r)[...,None]**2
 j=1/(x+W**2)**2; h=W*j
 jp=-2/(x+W**2)**3; hp=W*jp
 def S(a,b):
  return (a[...,None]*b[...,None,:]+b[...,None]*a[...,None,:])/2
 return S(h,j),S(h,j)+x[...,None]*(S(h,jp)-S(j,hp))
def integ(l,y,N=96):
 v,w=leggauss(N)
 t=(v+1)*y*l/2;r=l-t
 z=W+1j*(2*t[:,None]-l)
 u=1/((W+1j*l)*z**2)
 v=u/z
 Q=np.einsum('k,ki,kj->ij',r*w,np.conj(u),v).real
 return 64*l*y*(Q+Q.T)/4
def stress(l,t,c):
 r=l-t; z=W+1j*(2*t-l)
 u=c/((W+1j*l)*z**2)
 return 64*np.real(np.conj(sum(u))*sum(u/z))
def run():
 roots=np.geomspace(.002,180,153)
 A,B=form(roots); A=np.r_[A,B]; A=np.divide(A,np.max(abs(A),axis=(1,2))[:,None,None])
 maxval=[]
 grid=[(float(l),float(y)) for l in np.geomspace(.5,50,34) for y in np.linspace(.08,1.,19)]
 for l,y in grid:
  I=integ(l,y,38)
  q,vec=eigh(I,E)
  if q[0]<0:
   c=vec[:,0]; vals=np.einsum('i,kij,j->k',c,A,c)
   maxval.append((q[0],l,y,min(vals),c.tolist()))
 maxval.sort(); print('negative unconstrained',len(maxval),'of',len(grid),flush=True)
 print('top',maxval[:3],flush=True)
 out=[]
 # Real signed coefficients, constraint margins in original coordinates but objective optimized in whitened ones.
 for qi,l,y,v,c in (maxval[:26]+sorted(maxval,key=lambda z:z[3],reverse=True)[:14]):
  Q=WHT.T@integ(l,y,76)@WHT
  C=np.einsum('ai,kab,bj->kij',WHT,A,WHT)
  C=C/np.max(np.abs(C),axis=(1,2))[:,None,None]
  def f(z):return z@Q@z
  def fj(z):return 2*Q@z
  def con(z):return np.einsum('i,kij,j->k',z,C,z)-1e-11
  def cj(z):return 2*np.einsum('kij,j->ki',C,z)
  Z=lambda xx:(V.T@xx)*np.sqrt(s)
  klist=[Z(c),Z(np.eye(n)[2]/np.sqrt(E[2,2])),Z(np.eye(n)[0]/np.sqrt(E[0,0]))]
  for z0 in klist:
   op=minimize(f,z0,jac=fj,method='SLSQP',constraints=[{'type':'eq','fun':lambda z:z@z-1,'jac':lambda z:2*z},{'type':'ineq','fun':con,'jac':cj}],options={'maxiter':230,'ftol':1e-11})
   if min(con(op.x))>-1e-8 and abs(op.x@op.x-1)<1e-7:
    cn=WHT@op.x
    out.append((op.fun,l,y,float(min(con(op.x))),cn.tolist(),bool(op.success),qi))
  if out:print('done',l,y,min(out)[:4],flush=True)
 out.sort()
 json.dump(dict(widths=W.tolist(),eig_cond=float(s[-1]/s[0]),unconstrained_negative=maxval,constrained=out),open('search.json','w'),indent=2)
 print('best',out[:2],flush=True)
if __name__=='__main__':run()
