"""CP012 coefficient interval verification (mpmath, SymPy)."""
from pathlib import Path
import csv
from mpmath import iv
import sympy as S
iv.dps=40
s,z=S.symbols('s z')
f1=1/(1+s)-z/(z+s)-S.log((1+s)/(z+s))
f2=(1/(1+s)**2-z**2/(z+s)**2)/2
f3=(1/(1+s)**3-z**3/(z+s)**3)/3
f0=f1+4*f3+8*s*(1/(1+s)**3-z**2/(z+s)**3)
g=s*f1
fn=S.lambdify((s,z),[g,S.diff(g,s),S.diff(g,s,2),f0,S.diff(f0,s)],
              modules=[{'log':iv.ln}])
# Curvature invariants in order (R^2, Ricci^2, Riemann^2, box R).
a,b,c,d=(S.Matrix([[S.Rational(1,288),-S.Rational(1,180),-S.Rational(7,1440),-S.Rational(1,120)],
                   [0,S.Rational(1,36),S.Rational(1,144),S.Rational(1,12)],
                   [S.Rational(1,72),S.Rational(7,180),S.Rational(1,60),S.Rational(1,10)]])
        .T*S.Matrix([f1,-f2,f3]))
decomp=[a+(b+c)/3,b/2+2*c,-b/2-c,d]
ds=[S.simplify(S.diff(k,s).subs(s,0)) for k in decomp]
print(ds); assert all(S.simplify(a-b)==0 for a,b in zip(ds,[(1/z-1)/48,0,0,0]))
pi=iv.pi; L2=iv.mpf('0.1'); zval=iv.mpf('0.0001'); ratio=iv.mpf('0.99999')
A=L2**2/(16*pi**2)
K=A/(3*L2)
P=2/ratio # 4 pi^2/(xi Lambda^2)
smax=iv.mpf('0.000144')
names=['F','Z','F_u_over_u','U_u_over_u','Sigma','Einstein_kinetic']
bounds={n: [float('inf'),-float('inf')] for n in names}
def enclose(lo,hi): return iv.mpf([lo.a,hi.b])
def coeff(v):
    g,gs,gss,f0,f0s=fn(v,zval)
    F=1+K*g
    Z=-2*A*f0/L2; Zs=-2*A*f0s/L2
    Fuou=2*K*gs
    Uuou=2*A*(P-2*(1-zval)+2*v*iv.ln((1+v)/(zval+v)))
    Sig=Z+K*(2*gs+4*v*gss)-2*v*K*gs*Zs/Z
    Ein=Z/F+iv.mpf('1.5')*v*(Fuou/F)**2
    return [F,Z,Fuou,Uuou,Sig,Ein]
N=2048
for i in range(N):
    vv=enclose(smax*i/N,smax*(i+1)/N)
    vals=coeff(vv)
    assert vals[0].a>0 and vals[1].a>0 and vals[2].b<0
    assert all(v.a>0 for v in vals[3:])
    for name,v in zip(names,vals):
        bounds[name][0]=min(bounds[name][0],float(v.a))
        bounds[name][1]=max(bounds[name][1],float(v.b))
# F decreases monotonically; exact endpoints control r_J(b)/r_J(a).
fmin=coeff(smax)[0]
excess=1/iv.sqrt(fmin)-1
assert excess.b<iv.mpf('0.00000014')
here=Path(__file__).resolve().parent
with (here/'cp012_bounds.csv').open('w',newline='') as f:
    writer=csv.writer(f);writer.writerow(['coefficient','lower_outward_rounded','upper_outward_rounded'])
    for name,(a,b) in bounds.items():
        from math import nextafter,inf
        writer.writerow([name,nextafter(a,-inf),nextafter(b,inf)])
print(bounds)
print('F(0.012)',fmin,'radius fractional gain cap',excess)
# Independent exact algebra for the stationary-scale-factor formula.
F,Z,F1,F2,Z1,U1,v,w,h,q=S.symbols('F Z F1 F2 Z1 U1 v w h q')
scalar=Z*q+Z1*v*v/2+U1-3*F1*h
gravity=2*F*h+(Z+F2)*v*v+w*w+F1*q
expected=(2*F+3*F1**2/Z)*h+(Z+F2-F1*Z1/(2*Z))*v*v+w*w-F1*U1/Z
assert S.expand(gravity-F1*scalar/Z-expected)==0
