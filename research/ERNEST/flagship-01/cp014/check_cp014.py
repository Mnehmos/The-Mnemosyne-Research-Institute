"""CP014 exact FRW variational controls. Requires SymPy and mpmath."""
from pathlib import Path
import csv
import sympy as S
import mpmath as mp
mp.mp.dps=40
t=S.symbols('t')
a=S.Function('a')(t); N=S.Function('N')(t)
b=S.Function('b')(t); d=S.Function('d')(t); g=S.Function('g')(t)
dt=lambda x,n=1:S.diff(x,t,n)
H=dt(a)/(a*N)
h=dt(H)/N
R=6*(h+2*H**2)
boxd=-(dt(dt(d)/N)/N+3*H*dt(d)/N)
D=dt
# Choose unit local scale factor and H=0. The other scale-factor jets
# are arbitrary; all >second derivatives must cancel from this test.
h0,A2,D4= S.symbols('h0 A2 D4',real=True)
jets={a:1,dt(a):0,dt(a,2):h0,N:1,b:0,dt(b):0,dt(b,2):A2,
      d:0,dt(d):0,dt(d,2):0,dt(d,3):0,dt(d,4):D4}
jets.update({dt(N,k):0 for k in range(1,6)})
def EL(L,q,k):
    return sum((-1)**j*D(S.diff(L,D(q,j)),j) for j in range(k+1))
pieces=[N*a**3*b*R**2,N*a**3*R*boxd,
        -8*a**3*dt(g)*H**3] # gamma*GB after total derivative removed
p_rho=[]
for L in pieces:
    p=S.simplify((EL(L,a,2)/(3*N*a*a)).xreplace(jets))
    rho=S.simplify((-EL(L,N,1)/a**3).xreplace(jets))
    p_rho.append((p,rho))
assert p_rho==[(24*A2*h0,0),(-2*D4,0),(0,0)]
s,z=S.symbols('s z',positive=True)
f1=1/(1+s)-z/(z+s)-S.log((1+s)/(z+s))
f2=(1/(1+s)**2-z**2/(z+s)**2)/2
f3=(1/(1+s)**3-z**3/(z+s)**3)/3
coef=1/(8*S.pi**2)
alpha=coef*(-5*f2/432+7*f3/216)
dc=coef*(-f1/120-f2/12+f3/10)
a2=2*S.diff(alpha,s).subs(s,0)
d4=12*S.diff(dc,s,2).subs(s,0)
assert S.simplify(d4-3*(z*z-1)/(16*S.pi**2*z*z))==0
assert S.simplify(a2-(1-z)/(192*S.pi**2*z))==0
assert S.simplify(S.diff(dc,s).subs(s,0))==0
fn=S.lambdify(z,[a2,d4],modules='mpmath')
y=mp.mpf('.01'); Z=-mp.mpf('.1')*mp.log(y*y)/(8*mp.pi**2)
A,B=fn(y*y)
vcrit=mp.sqrt(Z/(3*abs(B)))
rows=[]
for v in map(mp.mpf,['0','1e-6','1e-5','5e-5','1e-4','3e-4']):
    for w in map(mp.mpf,['0','1e-4','.001']):
        hbase=-w*w/2-Z*v*v/3
        h=(hbase+B*v**4)/(1+12*A*v*v)
        H1=-12*A*v*v*hbase+B*v**4
        assert h<=0
        rows.append([v,w,hbase,h,H1,abs(H1/hbase) if hbase else 0])
with Path(__file__).with_name('cp014_turnaround.csv').open('w',newline='') as f:
    wr=csv.writer(f);wr.writerow(['u_dot','phi_dot','h_two_derivative','h_exact_local','h_first_correction','abs_h1_over_h0']);wr.writerows([[mp.nstr(x,17) for x in r] for r in rows])
print('FRW variational controls',p_rho)
print('Z,A2,D4,vcrit',*[mp.nstr(x,16) for x in [Z,A,B,vcrit]])
print('paper seed rate (diagnostic; not published bounce):',*[mp.nstr(x,14) for x in rows[9]])
