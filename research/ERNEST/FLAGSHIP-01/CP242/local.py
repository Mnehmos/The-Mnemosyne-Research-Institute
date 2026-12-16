from screen import *
from scipy.optimize import brentq
def main():
 z,k,L,aux,_=make()
 _,p,geo,C,_=min((q for q in z if q[3]),key=lambda z:z[3][0]['F'])
 s0=C[0]['s'];s,w,A,B=aux
 U,e,Vh=svd(block(s,w,k,A,B,geo.sol(s)[0]),full_matrices=False,check_finite=False)
 out=[]
 for low,upper,half in ((0.,36.,.12),(0.,36.,.24),(.6,36.,.24)):
  sel=(e>=low)&(e<=upper); u,v=U[:,sel],Vh.T[:,sel]
  W=np.sqrt(E/(2*M*e[sel])); N,_=args_at(s0,half,geo,k,L,u,v,W); val,q=best(N)
  src=np.r_[u@(W*q),v@(W*q)]
  c,g,meta=positive_fixed(src,geo,k,L,aux,E)
  if c is None:
   out.append(dict(seed=[low,upper,half],reconstructed=False));continue
  ext=compact(c,g,k,L)[0]; ctr=ext['s']; x=ctr+np.linspace(-.24,.24,4801)
  def eval(s):
   R,V=g.sol(s);B,Q=bq(*derv(k,L,c,np.atleast_1d(s))); den=comp(R,B,Q)[:,0];mass=R*(1-V**2)/(2*G)
   xpp=(1-V*V)/(2*R)-4*np.pi*G*R*den
   cross=(8*np.pi*G*Q/R**2)-(1-V*V)/R
   own=cross+2*xpp
   return den,V*V,4*np.pi*Q/mass,cross,own
  rho,F,phase,cross,own=eval(x)
  J=np.minimum(cross,own); ii=np.flatnonzero(np.diff(J>0));roots=[brentq(lambda s:min(eval(s)[3][0],eval(s)[4][0]),x[i],x[i+1]) for i in ii]
  breaks=[x[0]]+roots+[x[-1]]
  intervals=[]
  for a,b in zip(breaks[:-1],breaks[1:]):
   qq=eval((a+b)/2)
   if min(qq[3][0],qq[4][0])<=0:continue
   j=(x>=a)&(x<=b)
   intervals.append(dict(a=a,b=b,width=b-a,minrho=float(rho[j].min()),F_min=float(F[j].min()),F_max=float(F[j].max()),max_min_deriv=float(J[j].max()),max_phase=float(phase[j].max())))
  i=int(np.argmax(J)); hi=int(np.argmax(phase))
  out.append(dict(seed=[low,upper,half],reconstructed=True,extremum=ext,old_s0=s0,best_offset=float(x[i]-ctr),best_min_derivative=float(J[i]),ref_at_best=float(F[i]),rho_at_best=float(rho[i]),phase_peak=dict(offset=float(x[hi]-ctr),ratio=float(phase[hi]),cross_derivative=float(cross[hi]),own_derivative=float(own[hi]),radius_second_derivative=float((own[hi]-cross[hi])/2),F=float(F[hi]),rho=float(rho[hi])),intervals=intervals,global_audit=energy_audit(c,g,k,L)))
 Path('local_result.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(out,indent=1),flush=True)
if __name__=='__main__':main()
