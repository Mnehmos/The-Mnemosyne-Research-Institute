from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent/'cp243'))
import numpy as np
from scipy.integrate import simpson,cumulative_simpson
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from method import make,derv,G
from prior233 import rhs,source,diff,step
def bu(Y,hc,d,mask,Arect):
 R,S,P,St,Rx,Sx,Px,Rxx,rho,pr,pt,f,n0,j0=d
 ep=np.exp(S); n=np.sum(n0,axis=0)
 C=Y[4:].reshape(2,2,-1)
 H=hc.reshape(2,2,-1)
 a=np.einsum('ijk,ijk->k',C.conj(),H).real
 b=np.sum(abs(H)**2,axis=(0,1))
 Q1=2*(np.imag(C[0,0].conj()*C[0,1])-np.imag(C[1,0].conj()*C[1,1]))
 v=ep**(-2)
 m=R/(2*G)*(1+v*(P*P-Rx*Rx))
 dU=-4*np.pi*G*R*(rho+pr+2*f)
 dV=-4*np.pi*G*R*(rho+pr-2*f)
 W=2*G*ep/R**2*(4*np.pi*Q1-ep*m)
 diffs=[np.max(np.abs((rho-2*v*a/R**2)[mask])),
        np.max(np.abs((rho-pr-2*Q1/(ep*R**3))[mask])),
        np.max(np.abs((Arect-Rxx-W)[mask]))]
 Dplus=v*(Arect+Rxx+2*Px-2*(St+Sx)*(P+Rx))
 Dminus=v*(Arect+Rxx-2*Px-2*(St-Sx)*(P-Rx))
 diffs.extend([np.max(abs((Dplus-dU)[mask])),np.max(abs((Dminus-dV)[mask]))])
 J=j0[0]-j0[1]
 Ccharge=int(np.sum((np.hypot(Q1,J)>n+1e-12)&mask))
 assert max(diffs[:3])<3e-11 and not Ccharge
 X=np.stack([n,a,b,ep*m,Q1,dU,dV,W,rho,f,v*(P+Rx),v*(P-Rx),ep/(2*R),np.sum([j0[0],-j0[1]],axis=0),.5*ep**2*R**2*abs(f)],axis=1)
 return X,diffs
def epsflux(v,f,n):
 # Recovered local R and e^S/R from h=e^S/(2R) plus mass term
 # are not sufficient for the physical flux factor: use the separate column.
 return v[:,14]/np.maximum(n,1e-100)
def window(x,z,center,ell):
 # window coordinate width, not instantaneous proper length. Interpolate at
 # endpoints and then integrate on a dense local grid; sources are from actual RHS.
 xx=center+np.linspace(-ell/2,ell/2,130)
 v=CubicSpline(x,z)(xx)
 n,a,b,m,q,u,d,w,rho,f,P,N,h,j,u_flux=v.T
 def integ(y):return simpson(y,x=xx)
 N0=integ(n);a0=integ(a);b0=integ(b); M0=integ(m)/(4*np.pi)
 mean=a0/N0;s2=b0/N0-mean*mean
 assert s2>=-1.e-10
 hsup=float(max(h));h_min=float(min(h))
 M1=integ(m*h)/(4*np.pi);M2=integ(m*h*h)/(4*np.pi);Mvar=M2/M0-(M1/M0)**2
 # Ratios compare weighted mass requirement to action actually available on the same interval.
 # Coefficients for cost/supply are positive at Ω>threshold; first moments
 # computed from action directly, no assumption of global self-adjointness.
 def rho_ratio(omega,fixed):
  cost=M0*(omega-hsup)**2 if fixed else M0*omega**2-2*M1*omega+M2
  Den=b0-2*omega*a0+omega**2*N0
  return cost/max(Den,1.e-100)
 def maximize(fixed):
  p,q,r=M0,-2*M1,M2
  if fixed:q,r=-2*M0*hsup,M0*hsup**2
  u0,v0,w0=N0,-2*a0,b0
  poly=[p*v0-q*u0,2*(p*w0-r*u0),q*w0-r*v0]
  roots=np.roots(poly)
  candidates=[(M0/N0,'inf'),(rho_ratio(hsup,fixed),hsup)]
  candidates += [(rho_ratio(float(z.real),fixed),float(z.real)) for z in roots if abs(z.imag)<1e-9 and z.real>hsup]
  return max(candidates,key=lambda r:r[0])
 V,O=maximize(False); Vf,Of=maximize(True)
 # Independent action test using contraction of angular capacity by the conserved radial current.
 radial_frac=j/np.maximum(n,1e-100)
 hpol=h*np.sqrt(np.maximum(0,1-radial_frac**2))
 hp=hpol-epsflux(v,f,n)
 useJ=np.sqrt(np.maximum(0,n*n-j*j))
 cap_current=integ(useJ)
 cap_integrated=np.sqrt(max(0,(N0-integ(j))*(N0+integ(j))))
 assert cap_current<=cap_integrated+1e-8
 def ratioP(omega,hs):return integ(m*(omega-hs)**2)/(4*np.pi*max(b0-2*omega*a0+omega*omega*N0,1e-100))
 support=O if O!="inf" else max(hsup,mean)+100
 P0=ratioP(support,hpol);P1=ratioP(support,hp)
 assert V+2e-8>=Vf and Vf+2e-8>=M0/N0
 checkU=(u>0)&(d>0)&(w>0)&(m>0)
 # Direct pointwise Cauchy-Schwarz test on actual positive own-ray sites.
 hI=np.maximum(hsup+.01,mean)
 rem=b-2*hI*a+hI*hI*n -(hI-h)**2*n
 assert int(np.sum((u>0)&(d>0)&(rem<-1e-10)))==0
 return dict(w=ell,mean=mean,actvar=s2,mass_required=M0,norm=N0,charge_ratio=M0/N0,cut=hsup,mincut=h_min,
  variable_ratio=V,constant_ratio=Vf,variable_omega=O,constant_omega=Of,mass_weighted_threshold_variance=Mvar,
  own_pair_count=int(np.sum((u>0)&(d>0))),both_signs_counts=int(np.sum((P>0)&(N>0))),joint_deriv_count=int(checkU.sum()),
  max_cross=float(w.max()),max_min_own=float(np.minimum(u,d).max()),current_ratio=M0/cap_current,net_current_ratio=M0/cap_integrated,polarized_action_ratio=P0,polarized_flux_action_ratio=P1,maximum_radial_fraction=float(max(abs(radial_frac))),min_rho=float(rho.min()),min_weighted_mass=float(m.min()),
  flux_max=float(abs(f).max()))
def run(dx,tmax=.12,span=1.18):
 zs,k,L,aux,meta=make()
 phase,c,geo,C,info=min((p for p in zs if p[3]),key=lambda p:p[3][0]['F'])
 center=C[0]['s'];t0=0.
 xx=np.arange(-int(round(span/dx)),int(round(span/dx))+1)*dx;s=xx+center;a,b,_,_=derv(k,L,c,s)
 H=np.zeros((8,len(s)),complex);H[0]=geo.sol(s)[0];H[4:6]=[a,b];H[6:]=[a.conj(),b.conj()]
 dt=dx/4;T=np.linspace(0,tmax,int(round(tmax/dt))+1);dt=T[1]
 assert xx[0]+tmax+.05<-.55 and xx[-1]-tmax-.05>.65 and s[0]>.3
 es=np.zeros(5);mass_error=0.;log=[];history=[];charge_log=[];r0=[]
 for i,t in enumerate(T):
  g,d=rhs(H,dx,0,True);H1=1j*g[4:]
  ok=abs(xx)<.65
  arr,e=bu(H,H1,d,ok,g[2].real);es=np.maximum(es,e)
  R,S,P,St,Rx,Sx,Px,Rxx,rho,pr,pt,f,n0,j0=d
  mass=arr[:,3]*np.exp(-S)
  gradient=diff(mass,dx)[0]-4*np.pi*R**2*(rho*Rx-f*P)
  mass_error=max(mass_error,float(np.max(abs(gradient[ok]))))
  # Check charge continuity using the actual characteristic current and
  # spatial flux only on an interior stationary interval.
  mask=(xx>=-.56-1e-12)&(xx<=.56+1e-12)
  on=CubicSpline(xx,arr)
  l,r=on([-.56,.56])
  charge_log.append([float(t),float(simpson(arr[mask,0],x=xx[mask])),float(l[13]-r[13])])
  radius=H[0].real;r0.append([float(t),float(np.min(radius[ok]))])
  a0=on(t);a1=on(-t)
  history.append([float(t),float(a0[10]),float(a0[11]),float(a1[10]),float(a1[11])])
  if i%max(1,round(.005/dt))==0 or i+1==len(T):
    for w in [.12,.24,.48]:
     q=window(xx,arr,t,w);log.append(dict(time=float(t),center_shift=float(t),**q))
  if i+1<len(T):
   H=step(H,dt,dx,0.)
   assert np.all(np.isfinite(H)) and np.min(H[0].real)>.3
 Hn=np.array(history);sp=CubicSpline(T,Hn[:,1:])
 ix=np.where(Hn[:-1,1]*Hn[1:,1]<0)[0]
 outturn=float(brentq(lambda t:sp(t)[0],T[ix[0]],T[ix[0]+1])) if len(ix) else None
 Qn=np.array(charge_log);qi=cumulative_simpson(Qn[:,2],x=T,initial=0.)
 res=float(max(abs(Qn[:,1]-Qn[0,1]-qi)))
 result=dict(dx=dx,dt=dt,center=float(center),initial=info,maximum_RHS_errors=es.tolist(),charge_flux_error=res,max_mass_gradient_error=mass_error,
             min_R_by_time=r0[::max(1,int(round(.005/dt)))],outward_Bplus_zero=outturn,at_outward_turn=sp(outturn).tolist() if outturn is not None else None,crossing_direction="positive_to_negative" if len(ix) and Hn[ix[0],1]>0 else "negative_to_positive" if len(ix) else None,
             trajectory=Hn[::max(1,int(round(.0025/dt)))].tolist(),ranges=log)
 print('EV',dx,outturn,result['at_outward_turn'],es,res,flush=True)
 return result
if __name__=='__main__':
 data=[]
 for dx in [.008,.004,.002]:
  data.append(run(dx))
  Path('dynamic.json').write_text(json.dumps(data,indent=2)+'\n')
