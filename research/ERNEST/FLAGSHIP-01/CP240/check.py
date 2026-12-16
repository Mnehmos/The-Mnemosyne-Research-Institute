from prior233 import *
from sys import argv
def run(theta,dx,T=.12):
 x=np.linspace(.05,3.85,round(3.8/dx)+1)
 H,_=make(x,theta,0)
 times=np.arange(round(T/dx)+1)*dx
 ix=np.flatnonzero((x>=1.45-1e-12)&(x<=2.45+1e-12))
 dirs=np.array([-1,1])[:,None]
 K0=round(.20/dx); K1=len(x)-1-K0
 arr=[]; ch=[]; res=[]; marker=[]
 for j,t in enumerate(times):
  out,v=rhs(H,dx,0,True)
  R,S,P,V,Rx,Sx,Px,Rxx,rho,pr,pt,flux,norm,radial=v
  C=np.exp(2*S); F=(Rx**2-P**2)/C
  n=norm.sum(0)
  # Recompute angular bilinear directly from independent complex amplitudes.
  h=H[4:].reshape(2,2,-1)
  q=2*((h[0,0].conj()*h[0,1]).imag-(h[1,0].conj()*h[1,1]).imag)
  a=8*np.pi*G*np.exp(S)/R**2
  geo=C*(1-F)/R
  km=ix+dirs*j
  assert R[km].min()>.1 and km.min()>K0+j and km.max()<K1-j
  opp=P[km]-dirs*Rx[km]
  same=P[km]+dirs*Rx[km]
  arr.append(np.stack((opp,geo[km],(a*q)[km],(a*n)[km],a[km],same,F[km],rho[km])))
  l,r=K0+j,K1-j
  charge=simpson(n[l:r+1],dx=dx)
  fl=(sig[:,0,0]*(radial[:,l]-radial[:,r])-norm[:,r]-norm[:,l]).sum()
  ch.append([charge,fl])
  pg=np.abs(out[2].real-Rxx + geo-a*q)
  mass=R*(1-F)/(2*G); mx=diff(mass,dx)[0]-4*np.pi*R**2*(rho*Rx-flux*P)
  res.append([pg[km].max(),np.abs(mx[km]).max()])
  marker.append((R[km].min(),F[km].max()))
  if j<len(times)-1:
   for _ in range(4):H=step(H,dx/4,dx,0)
 a=np.asarray(arr)
 mom=a[:,0]-a[0,0]+cumulative_simpson(a[:,1],dx=dx,axis=0,initial=0)
 work=cumulative_simpson(a[:,2],dx=dx,axis=0,initial=0)
 ch=np.array(ch); e=rang=np.abs(ch[:,0]-ch[0,0]-cumulative_simpson(ch[:,1],dx=dx,initial=0))
 spend=simpson(np.maximum(mom,0).max(0),dx=dx,axis=-1)
 exactspend=simpson(np.maximum(work,0).max(0),dx=dx,axis=-1)
 loc=simpson(simpson(a[:,3],dx=dx,axis=-1),dx=dx,axis=0)
 N0=ch[0,0]; budget=T*N0*a[:,4].max((0,2))
 assert np.all(exactspend<=loc+1e-12) and np.all(loc<=budget+1e-12)
 two=np.count_nonzero((a[:,0]>0)&(a[:,5]>0))
 return dict(theta=theta,dx=dx,launch_count=len(ix),charge=N0,charge_defect=float(e.max()),cross_ledger_defect=float(np.max(abs(mom-work))),cross_rhs_defect=float(np.max(np.array(res)[:,0])),mass_defect=float(np.max(np.array(res)[:,1])),signed_spend=spend.tolist(),angular_spend=exactspend.tolist(),local_budget=loc.tolist(),charge_budget=budget.tolist(),minR=float(np.min(np.array(marker)[:,0])),maxF=float(np.max(np.array(marker)[:,1])),minF=float(a[:,6].min()),minrho=float(a[:,7].min()),two_way_samples=int(two))
if __name__=='__main__':
 ans=[run(t,d) for t in (0.,.35,.65) for d in (.004,.002,.001)]
 print(json.dumps(ans,indent=2))
