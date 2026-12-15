"""Independent Taylor-jet implementation of the six local Pauli boosts."""
import json, mpmath as m
m.mp.dps=65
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
rows=[]
for k in [96,384,6144]:
 for r0 in ['2.6','3.05','3.6']:
  r=rad(r0);ri=inv(r);v=sc(prod(sqrt(add(f(1),sc(ri,-2))),ri),k)
  rho=k/m.sqrt(27)-v[0];mu=(1+rho)**(one/3)
  for hi in [8*mu,32*mu,k,100*k,10**8*k]:
   E=v[0]-mu/2;H=v[0]+hi
   p=sqrt(add(f(H**2),sc(prod(v,v),-1)))
   P=list(p);b0=sc(prod(der(v),inv(prod(p,p))),-H/2);b=b0;rat=[]
   for j in range(6):
    a=sc(prod(b,inv(P)),(-1)**(j+1))
    rat.append(abs(a[0]))
    dn=prod(der(a),inv(add(f(1),sc(prod(a,a),-1))))
    bnext=sc(dn,-m.mpf('.5'))
    P=sqrt(add(prod(P,P),sc(prod(b,b),-1)));b=bnext
   gd=(2*E*hi-(E-v[0])**2)/(p[0]+H-E)
   relative=(p[0]-P[0])/gd
   assert max(rat)<.15 and 0<=relative<m.mpf('.1')
   rows.append(dict(k=k,r0=r0,rho=float(rho),detuning_over_mu=float(hi/mu),max_boost_ratio=float(max(rat)),
     correction_over_gap=float(relative),correction_scaled=float(relative*(hi/mu)**3),corrected_gap_over_leading=float(1-relative)))
print(json.dumps(dict(rows=rows,max_boost_ratio=max(r['max_boost_ratio'] for r in rows),max_correction_over_gap=max(r['correction_over_gap'] for r in rows),max_correction_scaled=max(r['correction_scaled'] for r in rows)),indent=2))
