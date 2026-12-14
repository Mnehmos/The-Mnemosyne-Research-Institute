import json,math,sys,os
import numpy as np
from numpy.polynomial.legendre import leggauss
from pair_basis import bump,grid,KSTAR,RADIUS,M,I2,I4,S,G,G0,PI
m=1.; K=KSTAR; cz=np.array([0.,0.,1.]); G5=1j*G0@G[0]@G[1]@G[2]
def E(p,m=1):return np.sqrt(np.sum(p*p,axis=-1)+m*m)
def sl(e,p):return e[...,None,None]*G0-np.einsum('...i,ijk->...jk',p,G)
def bar(p):
 e=E(p)
 return np.sqrt(e+1)[...,None,None]*np.concatenate([np.broadcast_to(I2,p.shape[:-1]+(2,2)),-np.einsum('...i,ijk->...jk',p,S)/(e+1)[...,None,None]],axis=-1)
def u(p):return G0@bar(p).swapaxes(-1,-2).conj()
def v(q):
 e=E(q)
 return np.sqrt(e+1)[...,None,None]*np.concatenate([np.einsum('...i,ijk->...jk',q,S)/(e+1)[...,None,None],np.broadcast_to(I2,q.shape[:-1]+(2,2))],axis=-2)
def total2(P,p0,ma,mb,g):
 # Array of totals and CM directions, rotation-free 2-body boost.
 d,w=g; P=np.atleast_2d(P);p0=np.atleast_1d(p0)
 ss=p0*p0-(P*P).sum(axis=-1); root=np.sqrt(ss)
 k=np.sqrt((ss-(ma+mb)**2)*(ss-(ma-mb)**2))/(2*root)
 ea=(ss+ma*ma-mb*mb)/(2*root)
 dp=P@d.T
 p1=k[:,None,None]*d+P[:,None,:]*(ea/root)[:,None,None]+(k/(root*(p0+root)))[:,None,None]*dp[...,None]*P[:,None,:]
 e1=(p0/root*ea)[:,None]+(k/root)[:,None]*dp
 wt=(k/(16*np.pi**2*root))[:,None]*w
 assert np.max(abs(e1-E(p1,ma)))<1e-12
 assert np.max(abs(p0[:,None]-e1-E(P[:,None,:]-p1,mb)))<1e-12
 return p1,e1,wt
def normalization():
 a,w=leggauss(120); rr=(a+1)*RADIUS/2
 f=np.exp(1-1/(1-(rr/RADIUS)**2))**2
 e=np.sqrt(1+rr[:,None]**2+2*K*rr[:,None]*a)
 return float(1/np.sqrt(np.sum((2*np.pi*RADIUS/2)*w[:,None]*w*rr[:,None]**2*f[:,None]/(2*e*(2*np.pi)**3))))
N=normalization()
def first(p,q,g):
 out=[]
 eq=E(q)
 for lo in range(0,len(p),14):
  pp=p[lo:lo+14]; ep=E(pp); tot=pp+q; et=ep+eq
  k1,e1,W=total2(tot,et,M,M,g)
  k2=tot[:,None,:]-k1;e2=et[:,None]-e1
  W*=N*N*bump(k1,K*cz)*bump(k2,-K*cz)
  D1=M*M-2*(ep[:,None]*e1-np.einsum('pji,pi->pj',k1,pp))
  D2=M*M-2*(ep[:,None]*e2-np.einsum('pji,pi->pj',k2,pp))
  assert np.max([D1.max(),D2.max()])<0
  d0=np.sum(W*(e1/D1+e2/D2),axis=1)
  dv=np.sum(W[...,None]*(k1/D1[...,None]+k2/D2[...,None]),axis=1)
  # CP167 first vertex, invariant external-state normalization (global i omitted).
  B=bar(pp)@(4*(W.sum(axis=1)[:,None,None]*I4+sl(d0,dv)))@v(q)
  out.append(B)
 return np.concatenate(out,axis=0)
def elastic(p,ep,k,ek,pf,kf,form='der'):
 Ef=E(pf);EfK=E(kf,M)
 # p_f-k (u exchange) and p_f+k_f (s exchange)
 # external scalar legs all incident momenta (k,-k_f); Feynman i kept.
 km=-kf;em=-EfK
 sp1=pf-k; sp2=np.broadcast_to(pf+kf,p.shape)
 sp10=Ef-ek;sp20=np.broadcast_to(Ef+EfK,ep.shape)
 d1=sp10**2-(sp1*sp1).sum(axis=-1)-1
 d2=sp20**2-(sp2*sp2).sum(axis=-1)-1
 assert d1.max()<-0.90 and d2.min()>2
 L=(1j*(sl(sp10,sp1)+I4))/d1[:,None,None]
 R=(1j*(sl(sp20,sp2)+I4))/d2[:,None,None]
 if form=='der':
  X=sl(ek,k)@G5;Y=sl(em,km)@G5
  return bar(pf)@(X@L@Y+Y@R@X)@u(p)
 # CP170 chiral phase: two linear vertices and the 2-scalar contact.
 return bar(pf)@(4*G5@(L+R)@G5+4j*I4)@u(p)
def second(pf,kf,q,g1,g2,full=False):
 P=pf+kf;p0=E(pf)+E(kf,M)
 k,e,W=total2(P,p0,M,1.,g2);k=k[0];e=e[0]; W=W[0]*N*bump(k,K*cz)
 ok=W>0; k=k[ok];e=e[ok];W=W[ok]
 if len(k)==0:return np.zeros((2,2),complex),0.,0.
 p=P-k;ep=p0-e
 B=first(p,q,g1)
 T=elastic(p,ep,k,e,pf,kf)
 T2=elastic(p,ep,k,e,pf,kf,form='phase')
 err=np.max(abs(T-T2)); assert err<2e-13,err
 R=np.sqrt(2)*np.sum(W[:,None,None]*(T@B),axis=0)
 # Antiparticle-attached subchannel needs E_q+E_final_scalar >= 1+E_scalar_min.
 aGap=1+math.hypot(M,K-RADIUS)-E(q)-E(kf,M)
 return R,float(err),float(aGap)
def fixtures():
 Et=np.hypot(M,.75)
 z=(1-M)*(Et-M)/K
 Q=np.array([np.sqrt(Et*Et-1-z*z),0,z])
 pf=Q+K*cz; q=-Q
 assert abs(E(pf)+M-Et-1)<1e-14
 return pf,q
def summarize():
 Emax=math.hypot(M,K+RADIUS); Emin=math.hypot(M,K-RADIUS)
 vmax=np.sqrt(1-1/(Emax+RADIUS*np.sqrt(1-1/Emax**2))**2)
 vmin=(K-RADIUS)/Emin
 gap=math.atanh(vmin)-math.atanh(vmax)
 ms2=4*(Emax**2-(K-RADIUS)**2)
 # Exact simplification: same cap s <= 4(M²+4Kr)<4.
 assert ms2<4 and abs(ms2-4*(M*M+4*K*RADIUS))<1e-14
 pf,q=fixtures()
 z=np.zeros(3)
 elo,ehi=3*Emin,3*Emax
 assert ehi-elo<2*M and ehi<2+2*M
 alternate=pf-np.array([0.,0.,.75])
 # Alternate third plus packet (+.75) forces internal E=1 and nonzero transverse momentum.
 alt_e=E(pf)+M-math.hypot(M,.75)
 alt_off=alt_e**2-alternate@alternate-1
 assert abs(alt_e-1)<2e-15 and alt_off<-.1
 eps=.10
 coherent_vacuum_pair_null=4*eps*eps-2*np.sqrt(2)*eps*np.sqrt(1-eps*eps)
 assert coherent_vacuum_pair_null<0
 ml=[]
 for n1,n2 in [(44,40),(68,60),(96,88),(128,120)]:
  A,e,ag=second(pf,z,q,grid(n1),grid(n2))
  assert np.linalg.norm(A)>1e-12 and ag>0
  ml.append(dict(n=[n1,n2],matrix_real=A.real.tolist(),matrix_imag=A.imag.tolist(),
                norm=float(np.linalg.norm(A)),anti_energy_gap=ag,elastic_basis_max_error=e))
 # Finite open panel (not an interval certificate) and out-of-support controls
 ge=[grid(n) for n in [64,64]]
 around=[]
 for axis in np.eye(3):
  for d in [-.018,-.007,0.007,.018]:
   A,e,g=second(pf,axis*d,q,*ge)
   around.append(dict(k=(axis*d).tolist(),norm=float(np.linalg.norm(A)),anti_gap=g))
 off,_,_=second(pf,z,q-1.2*cz,*ge)
 assert np.linalg.norm(off)==0
 # Relative rapidity certificate for the first f to third chi(+).
 return dict(normalization=N, M=M, K=K,energy_interval=[elo,ehi],bandwidth=ehi-elo,alt_identical_order_offshell=alt_off,coherent_vacuum_pair_comparator_null=coherent_vacuum_pair_null, same_cap_s_max=ms2, elastic_s_excess_lower=2*M*(np.cosh(gap)-1),pole_p=pf.tolist(),spectator_q=q.tolist(),
             point=ml,finite_slow_panel=around,opposite_spectator_exact_zero=float(np.linalg.norm(off)))
if __name__=='__main__':
 d=summarize();json.dump(d,open('result.json','w'),indent=2);print(json.dumps(d,indent=2))
