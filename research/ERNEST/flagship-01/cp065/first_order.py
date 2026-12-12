"""Exact Lorentz-matrix audit of the contact sign with attractive EH normalization."""
import itertools,json
import sympy as S
I=S.I
E=S.diag(1,-1,-1,-1)
eye=S.eye(2);zero=S.zeros(2)
sx=S.Matrix([[0,1],[1,0]]);sy=S.Matrix([[0,-I],[I,0]]);sz=S.diag(1,-1)
beta=eye.row_join(zero).col_join(zero.row_join(-eye))
alpha=[zero.row_join(s).col_join(s.row_join(zero)) for s in [sx,sy,sz]]
gamma=[beta,*[beta*a for a in alpha]]
g5=I*gamma[0]*gamma[1]*gamma[2]*gamma[3]
B=S.symbols('B0:4',real=True)
A=S.symbols('A0:4',real=True)
G=S.symbols('G',positive=True);pi=S.pi
C=[S.Matrix(4,4,lambda b,c:sum(S.LeviCivita(a,b,c,d)*B[d]for d in range(4)))for a in range(4)]
Cm=[E*c for c in C]
gram=lambda x,y:sum(E[d,d]*x[d]*y[d]for d in range(4))
R=S.expand(sum(((Cm[a]*Cm[b]-Cm[b]*Cm[a])*E)[a,b]for a,b in itertools.product(range(4),repeat=2)))
assert S.simplify(R-6*gram(B,B))==0
cnx=[sum((C[a][b,c]*gamma[b]*gamma[c]/4 for b,c in itertools.product(range(4),repeat=2)),S.zeros(4))for a in range(4)]
dmat=S.simplify(I/2*sum((ga*W+W*ga for ga,W in zip(gamma,cnx)),S.zeros(4)))
pref=-S.Rational(3,2)
expect=pref*sum((E[i,i]*B[i]*gamma[i]*g5 for i in range(4)),S.zeros(4))
assert S.simplify(dmat-expect)==S.zeros(4)
L=-R/(16*pi*G)+pref*gram(B,A)
Bsol=S.solve([S.diff(L,b)for b in B],B)
assert Bsol==dict(zip(B,[-2*pi*G*a for a in A]))
Leff=S.expand(L.subs(Bsol))
assert S.simplify(Leff-S.Rational(3,2)*pi*G*gram(A,A))==0
# Independent 24-component Cartan solve; axially restricted extrema
# are not assumed to solve the unrestricted variation.
ij=list(itertools.combinations(range(4),2))
xx=S.symbols('c0:24',real=True);idx={k:i for i,k in enumerate(ij)}
CA=[S.Matrix(4,4,lambda b,c:0 if b==c else (1 if b<c else -1)*xx[6*a+idx[tuple(sorted([b,c]))]])for a in range(4)]
CI=[E*c for c in CA]
RC=S.expand(sum(((CI[a]*CI[b]-CI[b]*CI[a])*E)[a,b]for a,b in itertools.product(range(4),repeat=2)))
Bproj=[sum(S.LeviCivita(a,b,c,d)*CA[a][b,c]for a,b,c in itertools.product(range(4),repeat=3))/6 for d in range(4)]
LF=-RC/(16*pi*G)+pref*gram(Bproj,A)
Hess=S.hessian(RC,xx)
assert Hess.rank()==24
full={xx[6*a+k]:-2*pi*G*sum(S.LeviCivita(a,b,c,d)*A[d]for d in range(4)) for a in range(4)for k,(b,c)in enumerate(ij)}
assert all(S.simplify(S.diff(LF,x).subs(full,simultaneous=True))==0 for x in xx)
assert S.simplify(LF.subs(full,simultaneous=True)-Leff)==0
# Independent check of the Reversed-EH coefficient, with exactly the same matter sign.
Lopp=R/(16*pi*G)+pref*gram(B,A)
Bopp=S.solve([S.diff(Lopp,b)for b in B],B)
Leff_opp=S.expand(Lopp.subs(Bopp))
assert S.simplify(Leff_opp+S.Rational(3,2)*pi*G*gram(A,A))==0
# Linearized static Newtonian convention: G_00=2 laplacian(Phi).
t,x,y,z=S.symbols('t x y z')
xyz=(t,x,y,z)
Phi=(x*x+y*y+z*z)/6
h=S.eye(4)*2*Phi
def diff(a,j):return S.diff(a,xyz[j])
Cn=lambda r,m,n:sum(E[r,i]*(diff(h[i,n],m)+diff(h[i,m],n)-diff(h[m,n],i))/2 for i in range(4))
Ric=S.Matrix(4,4,lambda m,n:S.simplify(sum(diff(Cn(a,n,m),a)-diff(Cn(a,a,m),n)for a in range(4))))
Ein=Ric-E*S.trace(E*Ric)/2
assert Ein[0,0]==2
# Prepared timelike families: k=1/2, X0 given in units m=G=1.
cases={}
for key,RR,X0,zt in [('low',S.Rational(200,81),3/(40*pi),S.Rational(10,9)),
                     ('high',S.Integer(72),1/(72*pi),S.Integer(6))]:
    X=S.simplify(X0);g=3*pi/2
    deld=S.simplify(-8*pi*RR*4*g*X**2)
    z=S.simplify(4*pi*RR*S.Rational(3,2)*X)
    assert z==zt and deld==S.Rational(-2,3)
    K=2*(1-z);K0=K-2*deld
    tprime=S.simplify((1-deld)/(8*pi*RR)/(2*X)-S.Rational(3,4))
    cases[key]=dict(mR_squared=str(RR),d_contact=str(deld),z=str(z),phase_slope=str(tprime),K_both=str(K),K_free=str(K0),
                    ntheta_plus=str(2*(z-1)/RR),affine_ingoing_deriv=str((-8-K)/RR))
print(json.dumps(dict(R_C=str(R),L_C_dirac='-3/2 B.A',full_Cartan_Hessian_rank=Hess.rank(),linearized_Newtonian_G00_for_laplace1=str(Ein[0,0]),
                  L_eff_attractive=str(Leff),L_eff_reversed_EH=str(Leff_opp),cases=cases),indent=2))
