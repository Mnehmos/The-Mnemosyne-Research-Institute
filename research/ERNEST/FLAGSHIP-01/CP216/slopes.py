"""Independent Taylor-jet implementation of the six local Pauli boosts."""
import json, mpmath as m
m.mp.dps=76
N=10
z=m.mpf('0')
one=m.mpf('1')
def f(x):return [m.mpf(x)]+[z]*N
def add(a,b):return [x+y for x,y in zip(a,b)]
def sc(a,b):return [x*b for x in a]
def prod(a,b):return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(N+1)]
def inv(a):
 b=[1/a[0]]
 for i in range(1,N+1):b.append(-sum(a[j]*b[i-j] for j in range(1,i+1))/a[0])
 return b
def sqrt(a):
 b=[m.sqrt(a[0])]
 for i in range(1,N+1):b.append((a[i]-sum(b[j]*b[i-j] for j in range(1,i)))/(2*b[0]))
 return b
def der(a):return [j*a[j] for j in range(1,N+1)]+[z]
def rad(r0):
 r=f(r0)
 for j in range(N):r[j+1]=(add(f(1),sc(inv(r),-2))[j])/(j+1)
 return r
def momentum(v,E):
 p=sqrt(add(f(E**2),sc(prod(v,v),-1)))
 P=list(p);b=sc(prod(der(v),inv(prod(p,p))),-E/2)
 for j in range(6):
  a=sc(prod(b,inv(P)),(-1)**(j+1))
  bnext=sc(prod(der(a),inv(add(f(1),sc(prod(a,a),-1)))),-m.mpf('.5'))
  P=sqrt(add(prod(P,P),sc(prod(b,b),-1)));b=bnext
 return p[0],P[0]
def cases():
 rows=[]
 for k0 in (128,1024,16384,2**20):
  k=m.mpf(k0)
  for r0 in ('2.15','2.72','2.999','3.0','3.001','3.6','5.4','9.8'):
   r=rad(r0);ri=inv(r);v=sc(prod(sqrt(add(f(1),sc(ri,-2))),ri),k);vv=v[0]
   q=k/m.sqrt(27)-vv;U=1+max(0,q);mu=U**(one/3)
   for delta in (4*mu,16*mu,k/8,k,12*k):
    if delta<4*mu:continue
    E=vv+delta;eps=delta*m.mpf('1e-21')
    p,P=momentum(v,E)
    a=momentum(v,E+eps)[1];b=momentum(v,E-eps)[1]
    e=(a-b)/(2*eps)
    slow=vv**2/(p*(E+p));fast=1+E/p
    corr=(e-E/p)/slow
    assert e>1 and abs(corr)<m.mpf('.06') and (1+e)/fast>m.mpf('.94')
    g=E+(delta/4);p2,P2=momentum(v,g);de=g-E
    lead=(p2-p)-de
    cp=(P2-P)-de
    assert cp>0 and abs(cp/lead-1)<m.mpf('.06')
    rows.append(dict(k=k0,r=r0,delta=float(delta),delta_mu=float(delta/mu),slow_ratio=float((e-1)/slow),
     fast_ratio=float((1+e)/fast),relative_correction=float(corr),same_branch_secant_ratio=float(cp/lead),
     gap_scale=float(cp/(de*m.sqrt(k/delta)))))
 return rows
if __name__=='__main__':
 r=cases()
 print(json.dumps(dict(N=len(r),max_slow_relative_correction=max(abs(a['relative_correction']) for a in r),
  min_slow_ratio=min(a['slow_ratio'] for a in r),min_same_branch_secant_ratio=min(a['same_branch_secant_ratio'] for a in r),rows=r),indent=2))
