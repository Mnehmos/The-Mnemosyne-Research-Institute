"""Exact-sign local return-to-launch crossing, not a zero of the actual null slope."""
import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent/'cp256'))
from exact import F,P,R,plus,neg,times,exact_integral
s=json.load(open('cp256/mixture_exact.json'))
d=list(map(F,s['widths']));c=[list(map(F,cc)) for cc in s['coefficients']]
L=F(5)
def value(t):
 a=exact_integral(L,t/L,d);q=(0,0)
 for i in range(len(d)):
  for j in range(len(d)):
   q=plus(q,times(R(sum(z[i]*z[j] for z in c)),a[i][j]))
 return q
def conj(a):return (a[0],neg(a[1]))
def add(a,b):return plus(a[0],b[0]),plus(a[1],b[1])
def cm(a,b):
 return plus(times(a[0],b[0]),neg(times(a[1],b[1]))),plus(times(a[0],b[1]),times(a[1],b[0]))
def ctr(k,a):return times(R(k),a[0]),times(R(k),a[1])
def sq(a):
 return (0 if a[0]<=0<=a[1] else min(v*v for v in a)//P,-(-max(v*v for v in a)//P))
def inv(a):
 den=plus(sq(a[0]),sq(a[1]))
 assert den[0]>0
 b=(P*P//den[1],-(-(P*P)//den[0]))
 return times(a[0],b),times(neg(a[1]),b)
def instant(lo,hi):
 t=(R(lo)[0],R(hi)[1]);u=plus(times(R(2),t),R(-L));r=plus(R(L),neg(t))
 D=[inv((R(w),u)) for w in d];A=[inv((R(w),R(L))) for w in d]
 zero=((0,0),(0,0));out=(0,0)
 for v in c:
  U=zero;V=zero
  for e,a,b in zip(v,A,D):
   j=cm(a,cm(b,b))
   U=add(U,ctr(e,j));V=add(V,ctr(e,cm(j,b)))
  out=plus(out,cm(conj(U),V)[0])
 return times(R(64),times(r,out))
q=[]
l=F("2.03292349060");r=F("2.03292349062")
for u in [F("2.02"),l,r,F("2.06")]:
 a,b=value(u);q.append([str(u),a,b])
assert q[0][-1]<0 and q[1][-1]<0 and q[2][1]>0 and q[3][1]>0
a=F("2.02");b=F("2.06")
ls=[instant(a+(b-a)*i/1024,a+(b-a)*(i+1)/1024) for i in range(1024)]
low=min(v[0] for v in ls);top=max(v[1] for v in ls)
assert low>0,(float(F(low,P)),float(F(top,P)))
print(json.dumps(dict(exact_wide_interval=[str(a),str(b)],unique_crossing=[str(l),str(r)],I_values_units_1e34=q,
   I_derivative_units_1e34=[low,top],derivative_decimal=[float(F(low,P)),float(F(top,P))],boxes=len(ls)),indent=2))
