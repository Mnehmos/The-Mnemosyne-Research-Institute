"""Flat radial massive KG with history DtN boundary, independently implemented."""
import numpy as np
from scipy.special import j1
import json
from fractions import Fraction

def solve(R,dx,m,mode,k0=2.5,end=13.,force=True,mass_step=.004):
    # In flat space u=r(phi-phi_background). The imposed uniform source is
    # handled exactly by phi_background, so all exterior residual data are zero.
    n=int(round(R/dx)); r=np.arange(n+1)*dx
    assert abs(n*dx-R)<1.e-12
    nstep=int(np.ceil(end/(.45*dx))); dt=end/nstep
    C=dt/dx
    x=(r-3.55)/.79; z=1-x*x
    mask=z>0
    f=np.where(mask,np.exp(1-1/np.maximum(z,1e-200))*np.cos(k0*(r-3.55)),0.)
    df=np.zeros(n+1)
    df[mask]=(-2*x[mask]/(.79*z[mask]**2))*f[mask]-k0*np.exp(1-1/z[mask])*np.sin(k0*(r[mask]-3.55))
    p=-df
    old=f-dt*p
    old[1:-1]+=.5*dt*dt*(np.diff(f,n=2)/dx**2-m*m*f[1:-1])
    lag=dt*np.arange(nstep+1)
    kr=np.r_[m*m/2,m*j1(m*lag[1:])/lag[1:]]
    tail=np.zeros(nstep+1);tail[0]=f[-1]
    out=np.empty((nstep+1,n+1));out[0]=f
    center_flux=0.
    for i in range(nstep):
      w=2*f-old
      w[1:-1]+=C*C*np.diff(f,n=2)-dt*dt*m*m*f[1:-1]
      if mode in ('sommerfeld','memory','rawSommerfeld'):
        conv=0.
        if mode=='memory' and i:
            conv=dt*(kr[0]*tail[i]/2+kr[i]*tail[0]/2+np.dot(kr[1:i],tail[i-1:0:-1]))
        offset=0.
        # raw Sommerfeld applied to total phi, rather than its residual u:
        # u_r + u_t = -R background_t - background.
        if mode=='rawSommerfeld' and force:
            bg=mass_step*(1-np.cos(m*i*dt))/m**2 if m>0 else mass_step*(i*dt)**2/2
            bgp=mass_step*np.sin(m*i*dt)/m if m>0 else mass_step*i*dt
            offset=-(R*bgp+bg)
        w[-1]=(2*f[-1]-(1-C)*old[-1]+2*C*C*(f[-2]-f[-1])-dt*dt*m*m*f[-1]
              +2*dt*dt/dx*(-conv+offset))/(1+C)
      elif mode=='neumann':
        # physical phi_r=0 implies u_r=u/R, not u_r=0.
        w[-1]+=2*C*C*(f[-2]-f[-1])+2*dt*dt*f[-1]/(R*dx)-dt*dt*m*m*f[-1]
      else:w[-1]=0.
      w[0]=0.
      out[i+1]=w;tail[i+1]=w[-1]
      old,f=f,w
    t=np.arange(nstep+1)*dt
    return r,t,out

def tests():
 rows=[]
 for mass in (0.,1.,3.):
  for N in (120,240,480):
   dx=6/N
   ref=r,t,Z=solve(24.,dx,mass,'dirichlet')
   z=Z[:,:N+1];r=r[:N+1]
   sli=(r>.6)&(r<5.6)
   comps={}
   for mode in ('neumann','sommerfeld','memory','rawSommerfeld'):
    _,_,v=solve(6.,dx,mass,mode)
    norm=np.linalg.norm(v[1:,sli]-z[1:,sli])/np.linalg.norm(z[1:,sli])
    maxi=np.max(abs(v[:,sli]-z[:,sli]))
    comps[mode]=(norm,maxi)
   assert comps['memory'][0]<comps['neumann'][0]
   if mass>0:assert comps['memory'][0]<comps['sommerfeld'][0]
   rows.append(dict(m=mass,N=N,errors=comps))
 return rows

if __name__=='__main__':
 print(json.dumps(tests(),indent=2))
