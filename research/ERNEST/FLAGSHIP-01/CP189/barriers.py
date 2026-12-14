"""Outward-rounded certificate for CP179 optical and massless Dirac barriers."""
import json
from fractions import Fraction as Q
from cp179_reference import I,iv,hull,S
def margin(u,v,d):
 F=1-2*u; D=1-3*u-v
 assert F.lo>0
 if D.lo<=0: return F,D,None,None
 a=F.sqrt()
 rFp=2*(u-d)
 rDp=-3*(d-u)-2*v+(d+v)*(u+v)/F
 W=D/a
 C=(D+rFp/4)/a-a*rDp/(2*D)
 return F,D,W,C
def outer(U,n=8192):
 Ds=[];Cs=[]
 hi=Q(U.hi,S)
 for j in range(n):
  Ubox=hull(iv(hi*j/n),iv(hi*(j+1)/n))
  _,D,W,C=margin(Ubox,iv(0),iv(0))
  assert C is not None
  Ds.append(D);Cs.append(C)
 return I(min(x.lo for x in Ds),max(x.hi for x in Ds)),I(min(x.lo for x in Cs),max(x.hi for x in Cs))
def interior(pc,n):
 p=iv(pc);h=(1+p)/3
 mD=S; mW=S; MW=0; mC=S; MC=-S;surfaces=[];fault1=[]
 sums=[]
 for j in range(2*n):
  xl=j;xr=j+1;dt=iv(Q(xr*xr-xl*xl,2*n*n))
  x2=hull(iv(Q(xl*xl,n*n)),iv(Q(xr*xr,n*n)))
  pb=I((p-16*dt).lo,p.hi);w=Q(xl**3,xr**3)
  def enclose(pb):
   hb=hull(h,w*h+(1-w)*(1+pb)/3)
   den=1-2*x2*hb; assert den.lo>0 and (hb+pb).lo>0
   ff=(1+2*pb)*(hb+pb)/den
   return hb,den,ff
  hb,F,f=enclose(pb);assert 0<f.lo<f.hi<16*S
  pb=I((p-dt*I(f.hi)).lo,p.hi)
  hb,F,f=enclose(pb)
  pn=p-dt*f
  hn=w*h+(1-w)*(1+pb)/3
  # Physical portion of every possible surface slab has p>=0.
  phys=I(max(0,pb.lo),pb.hi)
  ff,D,W,C=margin(x2*hb,x2*phys,x2*(1+phys))
  if C is None:raise ValueError(('uncertified angular margin',pc,j,D))
  mD=min(mD,D.lo);mW=min(mW,W.lo);MW=max(MW,W.hi);mC=min(mC,C.lo);MC=max(MC,C.hi)
  if C.lo>S and pn.lo>0:fault1.append((j,C.lo,C.hi))
  if p.hi>0 and pn.lo<=0:surfaces.append((x2,hb,C))
  if pn.hi<0:break
  p,h=pn,hn
 assert surfaces and pn.hi<0
 rX,H,_=surfaces[0]
 for X,HH,_ in surfaces[1:]:rX=hull(rX,X);H=hull(H,HH)
 Us=rX*H
 Dext,Cext=outer(Us)
 if fault1:
  j0,l0,h0=max(fault1,key=lambda x:x[1])
  c1={'cell':j0,'normalized_r_over_R':(hull(iv(Q(j0,n)),iv(Q(j0+1,n)))/rX.sqrt()).band(),'Cbar':I(l0,h0).band(),'number_certified':len(fault1)}
 else:c1=None
 return dict(n=n,surface_slabs=len(surfaces),compactness=(2*Us).band(),D_global_lower=I(min(mD,Dext.lo)).band()[0],
             D_interior_lower=I(mD).band()[0],D_exterior=Dext.band(),W_int=I(mW,MW).band(),
             Cbar_int=I(mC,MC).band(),Cbar_ext=Cext.band(),Gamma_upper=I(max(abs(mC),abs(MC),abs(Cext.lo),abs(Cext.hi))).band()[1],
             k1_derivative_exception=c1,Cbar_surface_from_inside=I(min(c.lo for _,_,c in surfaces),max(c.hi for _,_,c in surfaces)).band())
def run():
 ans={x:[interior(x,n) for n in (2048,8192,32768)] for x in ('.14','.32')}
 open('barrier_result.json','w').write(json.dumps(ans,indent=2)+'\n')
 print(json.dumps({k:v[-1] for k,v in ans.items()},indent=2))
if __name__=='__main__':run()
