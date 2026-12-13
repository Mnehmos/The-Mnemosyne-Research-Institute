"""Evaluate CP133 local anomaly and independently check the curvature variations."""
import json, math
import sympy as s
from pathlib import Path
p=json.loads(Path('input.json').read_text())
r,G,C=[p[k] for k in ['R','G','C']]
g8=8*math.pi*G
q=1/(g8*r*r)
rows=[]
for x in p['inputs']:
    rho,pr,pt,j=[q*k for k in x['target_stress_over_q']]
    R=g8*(rho-pr-2*pt)
    ric2=g8**2*(rho*rho+pr*pr+2*pt*pt-2*j*j)
    Weyl=C/r**2-g8*(rho-pr+pt)/3
    W2=12*Weyl**2
    E4=W2-2*ric2+2*R*R/3
    hnn=(-C/r-g8*r*pr)/2
    hss=(C/r-g8*r*rho)/2
    hns=g8*r*j/2
    kh=(-hnn+hss)/r-g8*pt
    R_direct=2*kh+4*(hnn-hss)/r+2*C/r**2
    riem2=4*kh**2+8*(hnn*hnn+hss*hss-2*hns*hns)/r**2+4*C**2/r**4
    W2_direct=riem2-2*ric2+R_direct**2/3
    E4_direct=riem2-4*ric2+R_direct**2
    assert max(abs(R-R_direct),abs(W2-W2_direct),abs(E4-E4_direct))<1e-17
    T=(W2/20-11*E4/360)/(16*math.pi**2)
    rows.append(dict(radial_step=x['radial_step'],R2_R=r*r*R,
        R4_Ric2=r**4*ric2,R4_W2=r**4*W2,R4_E4=r**4*E4,
        R4_Riem2=r**4*riem2,trace_over_q=T/q,trace=T,
        error_scalar=abs(R-R_direct),error_W2=abs(W2-W2_direct),error_E4=abs(E4-E4_direct)))

# Test the fourth-jet answer in exact product coordinates:
# dx^a = (dT,dS,dY,dZ); metric diag(-1, exp(2 ell), 1, 1).
# R=2(ell_TT + ell_T^2) even if ell also depends on S.
T,S,a,c,b,U,W,al=s.symbols('T S a c b U W alpha',real=True)
ell=b*(a*T+c*S)**4/24
R=2*(s.diff(ell,T,2)+s.diff(ell,T)**2)
g=s.diag(-1,1,1,1)
base=s.diag(-1,1,0,0)
z=s.zeros(4)
for i,xi in enumerate((T,S)):
    for j0,xj in enumerate((T,S)):
        z[i,j0]=s.diff(R,xi,xj).subs({T:0,S:0})
lap=s.trace(g*z)
ER=2*(g*lap-z)
EQ=(base+g)*lap/2-z
EC=s.simplify(2*EQ-s.Rational(2,3)*ER)
f=s.Matrix([a,c,0,0])
want=(s.Rational(2,3)*b*a*a)*((3*base-g)*(c*c-a*a)-2*f*f.T)
assert s.simplify(EC-want)==s.zeros(4)
assert s.simplify(s.trace(g*EC))==0
assert s.simplify(s.trace(g*ER)-6*lap)==0
er=lambda X:s.Matrix([X[0,0]-X[0,1],X[1,1]-X[0,1]])
var=er(EC).subs({a:1+al*U,c:al*W})
D=s.simplify(s.Matrix.hstack(var.subs(al,0),s.diff(var,al).subs(al,0))/b)
assert D==s.Matrix([[0,4*W/3],[-s.Rational(4,3),4*(W-4*U)/3]])
assert s.simplify(D.det())==16*W/9
for aa in range(-3,4):
    for cc in range(-3,4):
        for bb in [s.Rational(-2,5),s.Rational(9,13)]:
            for mat in [EC,ER,EQ]:
                # local Fourier-symbol conservation: w^a ΔE_ab=0.
                v=(f.T*g*mat).subs({a:aa,c:cc,b:bb})
                assert v==s.zeros(1,4)
out=dict(anomaly=rows,CE_sensitivity_matrix=str(D),checks=294,G=G,R_contact=r,q=q)
Path('result.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
