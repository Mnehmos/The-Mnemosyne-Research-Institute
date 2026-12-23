# Exact check: for null xi and TT polarisations, s1, s2 (symbols of P_u1, P_u2) are nonzero,
# so free gravitational 7-jets move D_g(t) (NONMINIMAL_NOTE Lemma 2).
# Exact rational certificate: s1, s2 (symbols of P_u1, P_u2) are linearly independent functionals of a
# at a rational Weyl tensor C0, Minkowski metric, rational covector xi. Dual numbers over Q (Fraction).
from fractions import Fraction as F
import itertools, random
random.seed(7)
eta=[-1,1,1,1]
def perm_sign(p):
    s=1;p=list(p)
    for i in range(len(p)):
        for j in range(i+1,len(p)):
            if p[i]>p[j]: s=-s
    return s
R4=range(4)
# tensors as dicts over index tuples; dual number = (a,b) meaning a+b*eps
def T(): return {}
def riem_from(Tr):
    def get(t,i): return t.get(i,0)
    A={}
    for a,b,c,d in itertools.product(R4,repeat=4):
        A[(a,b,c,d)]=Tr[(a,b,c,d)]-Tr[(b,a,c,d)]-Tr[(a,b,d,c)]+Tr[(b,a,d,c)]
    B={k:A[k]+A[(k[2],k[3],k[0],k[1])] for k in A}
    C={(a,b,c,d):B[(a,b,c,d)]-(B[(a,b,c,d)]+B[(a,c,d,b)]+B[(a,d,b,c)])/F(3) for (a,b,c,d) in B}
    return C
def weyl(R):
    Ric={(a,b):sum(R[(a,c,b,d)]*eta[c]*(1 if c==d else 0) for c in R4 for d in R4 if c==d) for a in R4 for b in R4}
    Rs=sum(Ric[(a,a)]*eta[a] for a in R4)
    g=lambda i,j: eta[i] if i==j else 0
    C={}
    for a,b,c,d in itertools.product(R4,repeat=4):
        C[(a,b,c,d)]=R[(a,b,c,d)]-F(1,2)*(g(a,c)*Ric[(b,d)]-g(a,d)*Ric[(b,c)]-g(b,c)*Ric[(a,d)]+g(b,d)*Ric[(a,c)])+Rs/F(6)*(g(a,c)*g(b,d)-g(a,d)*g(b,c))
    return C
pairs=[(a,b) for a in R4 for b in R4 if a<b]
def mat2(C): # endomorphism of 2-forms: M[(ab),(cd)] = C_ab^{cd} (raise with eta, diagonal)
    return [[C[(a,b,c,d)]*eta[c]*eta[d] for (c,d) in pairs] for (a,b) in pairs]
def mm(X,Y): return [[sum(X[i][k]*Y[k][j] for k in range(6)) for j in range(6)] for i in range(6)]
def tr(X): return sum(X[i][i] for i in range(6))
def hodge(C): # (*C)_ab^cd = 1/2 eps_ab^{pq} C_pq^{cd} ; eps with lower indices eps_0123=1, raise p,q
    D={}
    for a,b,c,d in itertools.product(R4,repeat=4):
        s=0
        for p,q in itertools.permutations(R4,2):
            idx=(a,b,p,q)
            if len(set(idx))==4: s+=perm_sign(idx)*eta[p]*eta[q]*C[(p,q,c,d)]
        D[(a,b,c,d)]=s/F(2)
    return D
def invs(C):
    M=mat2(C); M2=mm(M,M); W=tr(M2); c3=tr(mm(M2,M)); sc=tr(mm(mat2(hodge(C)),M))
    return W,c3,sc
xi=[F(1),F(1),F(0),F(0)]  # null covector
Tr={k:F(random.randint(-4,4)) for k in itertools.product(R4,repeat=4)}
C0=weyl(riem_from(Tr))
def sigmaR(a):
    R={}
    for p,q,r,s in itertools.product(R4,repeat=4):
        R[(p,q,r,s)]=F(1,2)*(xi[q]*xi[r]*a[p][s]+xi[p]*xi[s]*a[q][r]-xi[p]*xi[r]*a[q][s]-xi[q]*xi[s]*a[p][r])
    return R
def deriv(fun,C1,h):
    # exact derivative of rational function via polynomial interpolation: u(C0+tC1) rational in t; use symmetric difference at
    # several t and Richardson is inexact -> instead use exact dual-number trick: invariants are polynomials in t of degree<=3
    vals=[invs({k:C0[k]+t*C1[k] for k in C0}) for t in (F(0),F(1),F(-1),F(2))]
    # recover linear coefficients of W,c3,sc (cubic polynomials in t) via Lagrange at t=0 derivative
    ts=[F(0),F(1),F(-1),F(2)]
    def d0(ys):
        # derivative at 0 of interpolating cubic
        tot=F(0)
        for i,ti in enumerate(ts):
            # L_i'(0)
            others=[tj for j,tj in enumerate(ts) if j!=i]
            den=1
            for tj in others: den*= (ti-tj)
            # derivative at 0 of prod (t - tj)
            num=0
            for k in range(3):
                pr=1
                for m,tj in enumerate(others):
                    pr*= 1 if m==k else (0-tj)
                num+=pr
            tot+=ys[i]*num/den
        return tot
    W0,c30,sc0=vals[0]
    dW=d0([v[0] for v in vals]); dc3=d0([v[1] for v in vals]); dsc=d0([v[2] for v in vals])
    du1=(2*c30*dc3*W0**3-c30**2*3*W0**2*dW)/W0**6
    du2=(2*sc0*dsc*W0**2-sc0**2*2*W0*dW)/W0**4
    return du1,du2

# gravitational-wave polarisations for null xi=(1,1,0,0): transverse-traceless in the 2-3 block
def mk(e):
    a=[[F(0)]*4 for _ in R4]
    for (i,j),v in e.items(): a[i][j]=F(v); a[j][i]=F(v)
    return a
pol={'plus':mk({(2,2):1,(3,3):-1}),'cross':mk({(2,3):1})}
W0,c30,sc0=invs(C0); print('W, trC^3, tr*CC at C0:',W0,c30,sc0)
for name,a in pol.items():
    print(name,'(s1,s2) =',deriv(None,weyl(sigmaR(a)),None))
# a pure-gauge mode must give zero
print('gauge xi(x)e2 sym:',deriv(None,weyl(sigmaR(mk({(0,2):1,(1,2):1}))),None))
