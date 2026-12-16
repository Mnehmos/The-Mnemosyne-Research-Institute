import numpy as np,json
from scipy.linalg import svd
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_simpson, simpson
from pathlib import Path
from spectral252 import basis,grid,geometry,dens,P,G,direct
from explore253 import fa
def construction(L,cut,dx,amp,beta):
 x,w=grid(L,dx);k,A,B,Ad,Bd=basis(x,L,int(L*cut/np.pi))
 vec=np.pi/np.sqrt(2*L)
 def op(R):
  W=np.divide(1,R,out=np.zeros_like(R),where=R>0)-np.divide(1,x,out=np.zeros_like(x),where=x>0)
  J=A.T@((w*W)[:,None]*B);J[np.diag_indices_from(J)]+=k
  U,s,Vh=svd(J,full_matrices=False,check_finite=False); V=Vh.T
  sg=np.sign(k@U)
  assert np.all(sg!=0)
  spec=amp*vec*s*(np.exp(-s)+40*np.exp(-5*s))*sg
  c=np.stack([U@spec,V@spec])
  return U,s,V,c,spec,J
 def state(c):return np.stack([A@c[0],B@c[1]]),np.stack([Ad@c[0],Bd@c[1]])
 R=x.copy(); info=[]
 for j in range(80):
  U,K,V,co,weights,H=op(R); c,dc=state(co)
  Rnew,r=geometry(x,c,dc,beta);info.append(r)
  if Rnew is None:return None,dict(L=L,c= cut,dx=dx,amp=amp,beta=beta,success=False,iterations=info)
  er=float(np.max(abs(Rnew-R)));r['geometry_sup_difference']=er
  if er<2e-9: break
  R=.55*Rnew+.45*R
 else:
  return None,dict(L=L,c=cut,dx=dx,amp=amp,beta=beta,success=False,iterations=info)
 _,_,V1,_,_,_=op(Rnew); U1,_,_,_,_,_=op(Rnew)
 pos=(U1.T@co[0]+V1.T@co[1])/np.sqrt(2)
 neg=(U1.T@co[0]-V1.T@co[1])/np.sqrt(2)
 norm=np.dot(w,np.sum(abs(c)**2,axis=0));negfrac=float(np.dot(neg,neg)/(np.dot(neg,neg)+np.dot(pos,pos)))
 ro,pr,pt=dens(Rnew,c,dc)
 # evaluate regular center by its analytic Taylor limit. a~a1*x; b~b2*x².
 ro[0]=12*(k@co[0])*((k*k/3)@co[1])*(2/L)
 pr[0]=ro[0]/3;pt[0]=pr[0]
 q=ro+pr;dec=ro-np.maximum(abs(pr),abs(pt))
 qx=(x>0)&(x<L-.01)
 # independent geometric/physical constraints, plus four-gamma source.
 Vextr=-beta*(1-2*(Rnew/1.5)**2)/(1+(Rnew/1.5)**2)**2.5
 Pin=P(Rnew,beta)
 Rprime=CubicSpline(x,Rnew,bc_type=('not-a-knot','not-a-knot'))(x,1)
 cm=(4*np.pi*Rnew*Rnew*ro)*Rprime
 mx=cumulative_simpson(cm,x=x,initial=0)
 initial_first=Rprime**2-(1-2*G*np.divide(mx,Rnew,out=np.zeros_like(mx),where=Rnew>0)+Pin**2)
 gp=[]
 for i in np.where((x>=.3)&(x<=9))[0][::max(1,round(.2/dx))]:
  aa,bb=c[:,i]; aax,bbx=dc[:,i]
  Cc=np.array([[aa,1j*bb],[aa,-1j*bb]]);Cc_x=np.array([[aax,1j*bbx],[aax,-1j*bbx]])
  t,_=direct(Cc,Cc_x,Rnew[i],0.,0.)
  gp.append(max(abs(t[0,0]-ro[i]),abs(t[3,3]-pr[i]),abs(t[2,2]-pt[i]),abs(t[0,3])))
 launch=(x<=6)
 far=(x>=6)&(x<L-.5)
 bnd=(x>=L-.5)
 result=dict(L=L,cut=cut,dx=dx,amp=amp,beta=beta,success=True,iter=j+1,basis_modes=len(k),
  min_F=r['min_F'],m_box=r['box_mass'],spectral_residual=negfrac,geom_difference=er,
  max_positive_error=float(np.max(abs(H@V[:,:6]-U[:,:6]*K[:6]))),
  min_initial_path_dec=float(dec[x<=8].min()),min_initial_ca_dec=float(np.min(dec[launch])),min_initial_ca_rho=float(np.min(ro[launch])),
  min_initial_ca_q=float(np.min(q[launch])),min_tail_q=float(np.min(q[far])),min_tail_dec=float(np.min(dec[far])),
  initial_central_rho=float(ro[0]),box_edge_qmin=float(min(q[bnd])),
  x_negative_dec_first=(float(x[np.flatnonzero((dec<0)&qx)[0]]) if np.any((dec<0)&qx) else None),
  charge_reduced=float(norm),tail_charge_fraction_x6=float(np.dot(w,np.sum(abs(c)**2,axis=0)*(x>=6))/norm),
  tail_charge_fraction_x10=float(np.dot(w,np.sum(abs(c)**2,axis=0)*(x>=10))/norm),
  mass_data_check=float(abs(mx[-1]-r['box_mass'])),constraint_independent=float(max(abs(initial_first[(x>=.1)&(x<=9)]))),
  gamma_error=float(max(gp)),sampled_P10=float(np.interp(1.,x,Pin)))
 return dict(x=x,R=Rnew,Rf=R,k=k,K=K,A=A,B=B,Ad=Ad,Bd=Bd,U=U,V=V,weights=weights,co=co,c=c,dc=dc,ro=ro,pr=pr,pt=pt),result
def frozen(state,amp,dt):
 x=state['x'];R=state['R']; v=state['weights'];K=state['K']
 w=lambda k:state[k]
 T=np.linspace(0,2.7,round(2.7/dt)+1); y=np.exp(-1j*K[:,None]*T[None,:])*v[:,None]
 a,b=w('U')@y,w('V')@y
 aa=w('A')@a;bb=w('B')@b;dA=w('Ad')@a;dB=w('Bd')@b
 inv=np.divide(1,R,out=np.zeros_like(R),where=R>0)[:,None]
 W=(np.conj(aa)*dB-np.conj(bb)*dA).real
 Y=inv*(np.conj(aa)*bb).real
 K=-(np.conj(aa)*dA+np.conj(bb)*dB).imag
 ro=4*inv**2*(W+2*Y)
 qminus=8*inv**2*(W+Y-K);qplus=8*inv**2*(W+Y+K)
 box=(.72<=x)&(x<=.83);tb=(1.96<=T)&(T<=2.02)
 jj=box[:,None]&tb[None,:]
 s=dict(dt=dt,box_qminus=list((np.min(qminus[jj])/amp**2,np.max(qminus[jj])/amp**2)),box_rho=list((np.min(ro[jj])/amp**2,np.max(ro[jj])/amp**2)),box_qplus=list((np.min(qplus[jj])/amp**2,np.max(qplus[jj])/amp**2)))
 rr=[]
 for l in [2.7,2.8,2.9]:
  xi=l-T
  W=[]
  for j in range(len(T)):
   Rnow=np.interp(xi[j],x,R);qnow=CubicSpline(x,qminus[:,j])(xi[j])
   W.append(Rnow*qnow/amp**2)
  W=np.array(W);Ip=cumulative_simpson(W,x=T,initial=0)
  rr.append(dict(l=l,min_signed=float(min(Ip)),last=float(Ip[-1]),min_neg=float(min(W))))
 s['rays']=rr
 return s
if __name__=='__main__':
 cases=[(12,42,.02,.05,.025),(20,42,.02,.05,.025),(20,60,.01,.05,.025),(32,48,.016,.05,.025),(20,42,.02,.10,.025),(20,60,.01,.10,.025),(20,42,.02,.16,.025),(20,60,.01,.16,.025),(20,42,.02,.20,.025),(32,42,.02,.10,.025)]
 out=[]
 for a in cases:
  h,r=construction(*a)
  print(a,r,flush=True)
  if h is not None:r['frozen']=frozen(h,a[3],.0125)
  out.append(r)
  Path('preparation.json').write_text(json.dumps(out,indent=2)+'\n')
