# Check genericity for the order-7 skew symbol: are a -> sigma_2(P_u1)(xi)[a] and a -> sigma_2(P_u2)(xi)[a]
# linearly independent functionals on symmetric a, at a random Weyl tensor, Minkowski metric, random xi?
import numpy as np, itertools
rng=np.random.default_rng(1)
eta=np.diag([-1.,1,1,1]); ei=eta.copy()
eps=np.zeros((4,)*4)
for p in itertools.permutations(range(4)):
    eps[p]=np.linalg.det(np.eye(4)[list(p)])
def weyl_part(R):
    Ric=np.einsum('acbd,cd->ab',R,ei); Rs=np.einsum('ab,ab',Ric,ei)
    g=eta
    C=R-(1/2)*(np.einsum('ac,bd->abcd',g,Ric)-np.einsum('ad,bc->abcd',g,Ric)-np.einsum('bc,ad->abcd',g,Ric)+np.einsum('bd,ac->abcd',g,Ric)) \
       +Rs/6*(np.einsum('ac,bd->abcd',g,g)-np.einsum('ad,bc->abcd',g,g))
    return C
def riem_sym(T):  # project random tensor onto algebraic curvature tensors
    R=T-T.transpose(1,0,2,3); R=R-R.transpose(0,1,3,2); R=R+R.transpose(2,3,0,1)
    R=R-(R+R.transpose(0,2,3,1)+R.transpose(0,3,1,2))/3   # first Bianchi
    return R
def up(C): return np.einsum('abcd,ce,df->abef',C,ei,ei)   # C_ab^ef
def trC2(C): Cu=up(C); return np.einsum('abef,efab',Cu,Cu)/4
def trC3(C): Cu=up(C); return np.einsum('abef,efgh,ghab',Cu,Cu,Cu)/8
def dual(C): return 0.5*np.einsum('abmn,mncd->abcd',np.einsum('abpq,pm,qn->abmn',eps,ei,ei),C)
def tr_sC_C(C): return np.einsum('abef,efab',up(dual(C)),up(C))/4
def u1(C): W=trC2(C); return trC3(C)**2/W**3
def u2(C): W=trC2(C); return tr_sC_C(C)**2/W**2
C0=weyl_part(riem_sym(rng.normal(size=(4,)*4)))
xi=rng.normal(size=4)
basis=[]
for i in range(4):
    for j in range(i,4):
        a=np.zeros((4,4)); a[i,j]=a[j,i]=1; basis.append(a)
def sigmaR(a):  # principal symbol of linearised Riemann (lower indices), up to overall constant
    return 0.5*(np.einsum('b,c,ad->abcd',xi,xi,a)+np.einsum('a,d,bc->abcd',xi,xi,a)-np.einsum('a,c,bd->abcd',xi,xi,a)-np.einsum('b,d,ac->abcd',xi,xi,a))
h=1e-6
def grad_fun(f):
    return np.array([(f(C0+h*weyl_part(sigmaR(a)))-f(C0-h*weyl_part(sigmaR(a))))/(2*h) for a in basis])
s1=grad_fun(u1); s2=grad_fun(u2)
print('|s1|,|s2| =',np.linalg.norm(s1),np.linalg.norm(s2))
M=np.vstack([s1/np.linalg.norm(s1),s2/np.linalg.norm(s2)]); print('singular values of [s1;s2]:',np.linalg.svd(M,compute_uv=False))
# conformal direction a=eta must be annihilated (pure trace has zero Weyl symbol)
print('s on a=eta:', (u1(C0+h*weyl_part(sigmaR(eta)))-u1(C0))/h)
