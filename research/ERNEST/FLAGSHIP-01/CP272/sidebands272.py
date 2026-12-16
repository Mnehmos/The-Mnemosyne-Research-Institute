"""Second-order solvability and explicit correction on the constant circular reference."""
import numpy as np,json
from pathlib import Path
E=lambda p:np.sqrt(1+p*p)
V=lambda p:np.array([1,(1-1j*p)/E(p)])/np.sqrt(2)
E0=E(1)
def pair(n):
 out={}
 for sign in (-1,1):
  p=1+sign*n
  out[p]=sign/((E0+E(p))*np.vdot(V(1),V(p)))
 return out
def defect(d):return float(sum(abs(a)**2*(E(k)-E0) for k,a in d.items()))
A,B=pair(1),pair(2)
d1,d2=defect(A),defect(B);assert -.0200<d1<-.0199 and d2>0
alpha=np.sqrt(-d1/d2);eta={**A,**{p:alpha*b for p,b in B.items()}}
assert abs(defect(eta))<2e-16
cn={}
for j,a in eta.items():
 for k,b in eta.items():
  n=j-k;cn[n]=cn.get(n,0)+a*b.conjugate()*(E(j)+E(k))/2*np.vdot(V(k),V(j))
correction={1:-sum(abs(a)**2 for a in eta.values())/2}
for n,c in sorted(cn.items()):
 if n>0:correction[1+n]=-2*c/((E0+E(1+n))*np.vdot(V(1),V(1+n)))
x=np.arange(4096)*2*np.pi/4096
wave=lambda d,typ:sum(a*(E(p) if typ else 1)*V(p)[:,None]*np.exp(1j*p*x) for p,a in d.items())
u,v,w=[wave(d,0) for d in ({1:1.},eta,correction)]
hu,hv,hw=[wave(d,1) for d in ({1:1.},eta,correction)]
bil=lambda b,a:np.sum(b.conj()*a,axis=0).real
D1=bil(u,hv)+bil(v,hu)
D2=bil(u,hw)+bil(w,hu)+bil(v,hv)
N2=np.mean(2*bil(u,w)+bil(v,v))
assert max(abs(D1))<1e-14 and max(abs(D2))<2e-14 and abs(N2)<1e-14
out=dict(pair1_defect=d1,pair2_defect=d2,second_pair_scale=float(alpha),density_order1_max=float(max(abs(D1))),
 density_order2_max=float(max(abs(D2))),number_order2=float(N2),eps=[],density_disturbance=[],number_disturbance=[],
 correction={p:[float(z.real),float(z.imag)] for p,z in correction.items()})
for e in (.05,.025,.0125):
 y,hy=u+e*v+e*e*w,hu+e*hv+e*e*hw
 out['eps'].append(e);out['density_disturbance'].append(float(max(abs(bil(y,hy)-E0))));out['number_disturbance'].append(float(abs(np.mean(bil(y,y))-1)))
assert np.allclose(np.array(out['density_disturbance'][:-1])/out['density_disturbance'][1:],8.,rtol=.03)
assert np.allclose(np.array(out['number_disturbance'][:-1])/out['number_disturbance'][1:],8.,rtol=.16)
Path('sidebands272.json').write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
print(out)
