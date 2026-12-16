import json, numpy as np
from pathlib import Path
from scipy.optimize import brentq
from prior233 import source
G=.1;L=12.;s=4.;E=19.5;t0=.5
kappa=np.pi/L
def coeff(N):
 i=np.arange(1,N+1); h=np.log(N)
 # Two well-separated empirical bands; the proof allows the wider separation
 # e^X..e^(2X) and e^(3X)..e^(4X).
 lo=(i>=max(8,N**.15))&(i<=N**.55)&(i%8==0)
 up=(i>=N**.75)&(i<=N)&(i%8==2)
 a=lo/np.sqrt(i);b=up/np.sqrt(i)
 return a/np.linalg.norm(a),b/np.linalg.norm(b),np.count_nonzero(lo),np.count_nonzero(up)
def window(M,D,beta):
 u=(np.arange(M)+M//2)%M*L/M-L/2
 j=np.arange(1,D+1)
 v=np.pad(1./(j*np.log(j+1.)**beta),(1,M-D-1))
 S=np.fft.ifft(v).imag*M
 raw=np.zeros(M);ok=abs(u)<.2
 raw[ok]=np.exp(1.-1/(1.-(u[ok]/.2)**2))
 chi=np.fft.ifft(abs(np.fft.fft(raw))**2).real
 chi=chi/chi[0]; chi[abs(u)>=.4]=0; chi=np.maximum(0,chi)
 assert min(20+S)>0
 return u,chi,S
def mode(z,M,j,idx_u):
 n=np.arange(1,len(z)+1);k=kappa*n;c=np.sqrt(E)*z/(4*np.pi*np.sqrt(n));r=s-(t0+idx_u)
 def FT(z):return np.fft.fft(np.pad(z,(1,M-len(z)-1)))[j]
 ep=np.exp(1j*n*np.pi/4)
 P=-1j*FT(c*ep); Pdot=-2*FT(k*c*ep); Qval=FT(c*ep/k)-(c/k)@np.exp(-1j*k*s)
 F=P+Qval/(2*r);Fdot=Pdot+P/r+Qval/(2*r*r)
 return F,Fdot,P,Pdot
def direct(z,t):
 n=np.arange(1,len(z)+1);k=kappa*n;c=np.sqrt(E)*z/(4*np.pi*np.sqrt(n)); r=s-t
 Ks=r[:,None]*k
 tphase=np.exp(-1j*t[:,None]*k)*c
 q=np.sin(Ks);v=np.cos(Ks)
 safe=tphase
 eins=lambda w:np.einsum('ij,ij->i',w,safe)
 a=eins(q);b=1j*eins(q/Ks-v)
 ap=eins(k*v);bp=1j*eins(k*q+v/r[:,None]-q/(k*r[:,None]**2))
 H=np.zeros((8,len(t)),complex);D=np.zeros_like(H);H[0]=r
 H[4:]=[a,b,a,-b];D[4:]=[ap,bp,ap,-bp]
 _,rr,pp,_,f,_,_=source(H,D,0.)
 return rr+pp-2*f
def density(z,r=s):
 n=np.arange(1,len(z)+1);k=kappa*n;c=np.sqrt(E)*z/(4*np.pi*np.sqrt(n))
 u=np.sin(k*r);v=np.sin(k*r)/(k*r)-np.cos(k*r)
 return float(4*((c@u)*((k*c)@u)+(c@v)*((k*c)@v))/r**2)
def improve(z,H,target):
 assert H>len(z)
 N=2*H;n=np.arange(1,N+1);k=kappa*n;C=1/(4*np.pi*np.sqrt(n))
 u=C*np.sin(k*s);v=C*(np.sin(k*s)/(k*s)-np.cos(k*s))
 A=np.stack([k*u,k*v],axis=1); x=np.pad(z,(0,N-len(z)))
 q,R=np.linalg.qr(A[H:,:]); x[H:]=-q@np.linalg.solve(R.T,A.T@x)
 x/=np.linalg.norm(x)
 l=np.zeros(N);l[H:]=(u@x)*A[H:,0]+(v@x)*A[H:,1]
 l-=x*(x@l);l/=np.linalg.norm(l)
 tmp=lambda a:np.cos(a)*x+np.sin(a)*l
 get=lambda a:density(tmp(a))-target
 dp=4*E/s**2*((u@x)*(A[:,0]@l)+(v@x)*(A[:,1]@l))
 R=1.05*target/dp
 while get(0)*get(R)>0 and abs(R)<.3:R*=1.3
 aa=brentq(get,*sorted([0,R]),xtol=1e-17);out=tmp(aa)
 assert abs(out@out-1)<1e-13 and abs(density(out)-target)<1e-8
 return out
def experiment():
 out=[]; densitycheck=[]
 for N in [1024,4096,16384,65536,131072]:
  a,b,l,h=coeff(N);M=16*N
  for beta in [.65,.85,1.,1.3]:
   u,ch,ss=window(M,2*N,beta);j=np.flatnonzero(abs(u)<.4);r=s-t0-u[j]
   f,fd,p,pd=mode(a,M,j,u[j]);k,kd,q,qd=mode(b,M,j,u[j])
   mix=lambda u,ud,v,vd: np.real(1j*(u.conj()*vd+v.conj()*ud))/2
   val=-16*np.pi*G*(L/M)
   c0=val*20*np.sum(ch[j]*mix(f,fd,k,kd))
   cx=val*np.sum(ch[j]*ss[j]*mix(f,fd,k,kd))
   pc=val*np.sum(ch[j]*ss[j]*mix(p,pd,q,qd))
   w=ch[j]*(20+ss[j])
   F=(f-k)/np.sqrt(2); Fd=(fd-kd)/np.sqrt(2);
   full=val*np.sum(w*np.real(1j*F.conj()*Fd))
   sample=np.linspace(0,len(j)-1,17).astype(int)
   ds=direct((a-b)/np.sqrt(2),t0+u[j][sample])
   err=float(np.max(abs(ds-4*np.real(1j*F[sample].conj()*Fd[sample])/r[sample]**2)))
   x=dict(N=N,beta=beta,lo_modes=int(l),hi_modes=int(h),cross_even=float(c0),cross_odd=float(cx),principal_cross_odd=float(pc),
          normalized_cross_odd=float(cx/np.log(N)**(1-beta)),total_minus=float(full),tensor_max_error=err)
   assert err<1e-9
   if N<=4096:
    m=np.flatnonzero(a)+1;n=np.flatnonzero(b)+1
    dif=n[:,None]-m[None,:]
    fourier=np.fft.fft(ch*ss)/M
    mt=(n[:,None]+m[None,:])/np.sqrt(n[:,None]*m[None,:])
    alt=-G*E*float(b[n-1]@((np.real(1j*fourier[dif])*mt)@a[m-1]))
    assert abs(alt-pc)<3e-12
    x['independent_matrix_error']=abs(alt-pc)
   out.append(x);print(x,flush=True)
  if N == 1024:
   z=(a-b)/np.sqrt(2)
   for H in [4*N,16*N,64*N]:
    z2=improve(z,H,.12);MM=16*len(z2);u,ch,S=window(MM,len(z2)*2,.65);jj=np.flatnonzero(abs(u)<.4)
    w=ch[jj]*(20+S[jj]);J=[]
    for y in [z,z2]:
     F,Fd,_,_=mode(y,MM,jj,u[jj]);J.append(float(-16*np.pi*G*(L/MM)*np.sum(w*np.real(1j*F.conj()*Fd))))
    d=dict(N=N,tail_H=H,old_density=density(z),new_density=density(z2),energy=E*(z2@z2),perturbation_norm=float(np.linalg.norm(z2-np.pad(z,(0,len(z2)-len(z))))),
           old_J=J[0],new_J=J[1],J_error=J[1]-J[0])
    print(d,flush=True);densitycheck.append(d)
 Path('checks.json').write_text(json.dumps(dict(witnesses=out,densitychecks=densitycheck),indent=2)+'\n')
if __name__=='__main__':experiment()
