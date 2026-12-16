from multi import *
from scipy.interpolate import CubicSpline
def evaluate(h,ell=5.,T=2.20):
 x=h['x'];R=h['R'];inv=np.divide(1,R,out=np.zeros_like(R),where=R>0)[:,None]
 u,s,v,c,A,B,Ax,Bx=h['sp'];ts=np.linspace(0,T,441);phase=np.exp(-1j*s[:,None]*ts[None,:]); vq=0.;ro=0.
 for ss in c:
  y=ss[:,None]*phase;a=u@y;b=v@y
  z=(A@a,B@b,Ax@a,Bx@b)
  a,b,ax,bx=z
  W=(np.conj(a)*bx-np.conj(b)*ax).real
  Y=(np.conj(a)*b).real*inv
  F=-(np.conj(a)*ax+np.conj(b)*bx).imag
  ro=ro+4*inv**2*(W+2*Y)
  vq=vq+8*inv**2*(W+Y-F)
 ind=np.arange(len(ts))
 rr=CubicSpline(x,R)(ell-ts)
 q=CubicSpline(x,vq,axis=0)(ell-ts)[ind,ind]
 ints=cumulative_simpson(rr*q,x=ts,initial=0)/h['diag']['amp']**2
 return dict(I19=float(np.interp(1.9,ts,ints)),I21=float(np.interp(2.1,ts,ints)),I22=float(ints[-1]))
if __name__=='__main__':
 z=[]
 for amp,beta,L,method in [(.026,.025,30.,'weights'),(.0464,.025,30.,'weights'),(.0656,.025,30.,'weights'),(.0848,.025,30.,'weights'),(.026,.025,42.,'project'),(.026,0.,30.,'weights')]:
  h=build(amp,beta,L,46,.02,method)
  z.append(dict(init=h['diag'],freeze=evaluate(h)))
  print(z[-1],flush=True)
  Path('frozen.json').write_text(json.dumps(z,indent=2)+'\n')
