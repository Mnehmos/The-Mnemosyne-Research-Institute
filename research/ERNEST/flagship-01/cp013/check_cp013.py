"""CP013: mass-shell root exclusion via interval uniform bounds. SymPy and mpmath."""
from pathlib import Path
import csv
from mpmath import iv
import sympy as S
from sympy.printing.pycode import PythonCodePrinter
class RationalPrinter(PythonCodePrinter):
    def _print_log(self, expr):
        return f"log({self._print(expr.args[0])})"
    def _print_Function(self, expr):
        if expr.func == S.log:
            return self._print_log(expr)
        return super()._print_Function(expr)
    def _print_Rational(self, expr):
        return f"R({expr.p},{expr.q})"
from math import inf,nextafter
iv.dps=45
s,z=S.symbols('s z')
f1=1/(1+s)-z/(z+s)-S.log((1+s)/(z+s))
f2=(1/(1+s)**2-z**2/(z+s)**2)/2
f3=(1/(1+s)**3-z**3/(z+s)**3)/3
f0=f1+4*f3+8*s*(1/(1+s)**3-z**2/(z+s)**3)
g=s*f1
vs=[-5*f2/432+7*f3/216,
    -f1/80-f2/36+19*f3/360,
    11*f1/1440+f2/48-13*f3/360,
    -f1/120-f2/12+f3/10]
vs=[q-q.subs(s,0) for q in vs]
# Keep rational constants interval-valued in lambdify.
ls=[g,S.diff(g,s),f0,*vs,S.diff(vs[3],s)]
fn=S.lambdify((s,z),ls,modules=[{'log':iv.ln,'R':lambda p,q:iv.mpf(p)/q}],printer=RationalPrinter())
rl=iv.mpf('0.1')
z0=iv.mpf('0.0001')
imax=iv.mpf('0.000144')
rb=iv.mpf('0.00035')
A=rl**2/(16*iv.pi**2)
K=A/(3*rl)
L=2*A/rl**2
P=2/iv.mpf('0.99999')
def calc(s0):
    g,gs,f0,aa,bb,cc,dd,dds=fn(s0,z0)
    F=1+K*g
    Fu=2*iv.sqrt(s0)*K*gs
    Z=-2*A*f0/rl
    a,b,c,d,du=[L*v for v in [aa,bb,cc,dd,2*iv.sqrt(s0)*dds]]
    ln=iv.ln((1+s0)/(z0+s0))
    Uss=4*A*(ln+s0*(1/(1+s0)-1/(z0+s0)))
    U_s=A*(P-2*(1-z0)+2*s0*ln)
    m=2*U_s+4*s0*Uss  # potential Hessian, not pole mass
    err=(F*abs(m)+12*abs(a)*rl*(Z*rl+abs(m))
         +iv.mpf('1.5')*rl*(abs(Fu)+2*abs(du)*rl)**2)/(F*Z*rl)
    spin=4*abs(b)*rl/F
    W=F+4*a*iv.mpf([-rb.b,rb.b])
    return {'F':F,'Z':Z,'alpha':a,'beta':b,'gamma':c,'d':d,'du':du,'U_uu':m,
            'scalar_rouche_ratio':err,'tensor_correction_ratio':spin,
            'F_aux':W}
bounds={}
N=4096
for i in range(N):
    vv=iv.mpf([(imax*i/N).a,(imax*(i+1)/N).b])
    d=calc(vv)
    assert d['scalar_rouche_ratio'].b<1
    assert d['tensor_correction_ratio'].b<1
    assert d['F_aux'].a>0 and d['Z'].a>0
    assert d['U_uu'].a>0
    for k,v in d.items():
        l,h=bounds.get(k,(inf,-inf))
        bounds[k]=(min(l,nextafter(float(v.a),-inf)),max(h,nextafter(float(v.b),inf)))
Wmin,Wmax=map(iv.mpf,bounds['F_aux'])
gain=iv.sqrt(Wmax/Wmin)-1
assert gain.b<iv.mpf('0.0000004')
here=Path(__file__).resolve().parent
with (here/'cp013_bounds.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['quantity','lower','upper']);w.writerows((k,*v) for k,v in bounds.items())
print(bounds)
for so in [0,'0.0001','0.000144']:
    d=calc(iv.mpf(so))
    print(so, {k:float(d[k].mid) for k in ['alpha','beta','gamma','d','du','U_uu']})
print('Conformal radius gain cap',gain)

xx,F,Z,alpha,Fu,du,mu=S.symbols('xx F Z alpha Fu du mu')
M=S.Matrix([[Z*xx-mu,Fu/2+du*xx],
            [3*xx*(Fu+2*du*xx),-F+12*alpha*xx]])
P=(F-12*alpha*xx)*(Z*xx-mu)+S.Rational(3,2)*xx*(Fu+2*du*xx)**2
assert S.expand(M.det()+P)==0
