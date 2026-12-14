"""Two tree bases and a physical one-particle pole for 3χ -> χ f fbar."""
import itertools as it
import json
import math
from fractions import Fraction
import numpy as np

M=.75
m=1.
I=np.eye(4,dtype=complex)
I2=np.eye(2,dtype=complex)
Z=np.zeros_like(I2)
S=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
G=np.array([np.block([[I2,Z],[Z,-I2]])]+[np.block([[Z,s],[-s,Z]]) for s in S])
G5=1j*G[0]@G[1]@G[2]@G[3]
PART=[]
for perm in it.permutations(range(4)):
    for mask in range(8):
        Bs=[[perm[0]]]
        for j in range(3):
            if mask&(1<<j):Bs.append([])
            Bs[-1].append(perm[j+1])
        if all(e==sorted(e) for e in Bs):
            PART.append(tuple(map(tuple,Bs)))
assert len(set(PART))==75 and sum(len(v)==4 for v in PART)==24

def dot(q,r):return q[0]*r[0]-np.dot(q[1:],r[1:])
def slash(q):return q[0]*G[0]-np.einsum("i,ijk->jk",q[1:],G[1:])
def sp(p,q):
    wb=np.sqrt(p[0]+m)*np.concatenate((I2,-slash(p)[2:,:2]/(p[0]+m)),axis=1)
    wv=np.sqrt(q[0]+m)*np.concatenate((slash(q)[2:,:2]/(q[0]+m),I2),axis=0)
    # lower-left slash block is +sigma·p
    return wb,wv
def boost(v,P,root):
    E=math.sqrt(root*root+np.dot(P,P))
    return np.r_[(E*v[0]+P@v[1:])/root,
       v[1:]+P*(v[0]/root+(P@v[1:])/(root*(E+root)))]
def fixture(k1,k2,k3,r,ang,phi=0.):
    ks=np.array([k1,k2,k3,-r])
    Q=np.sum(ks,axis=0);s=dot(Q,Q)
    assert s>4*m*m
    j=math.sqrt(s),math.sqrt(s/4-m*m)
    vec=j[1]*np.array([math.sqrt(1-ang*ang)*math.cos(phi),math.sqrt(1-ang*ang)*math.sin(phi),ang])
    p=boost(np.r_[j[0]/2,vec],Q[1:],j[0])
    q=boost(np.r_[j[0]/2,-vec],Q[1:],j[0])
    assert np.max(abs(p+q-Q))<1e-12
    assert max(abs(dot(p,p)-m*m),abs(dot(q,q)-m*m))<1e-12
    assert max(abs(dot(k,k)-M*M) for k in ks)<1e-12
    return ks,p,q

def on(vec):return np.r_[math.hypot(M,np.linalg.norm(vec)),vec]

def calc(ks,p,q,case,alpha=1.,cut=None):
    Ub,V=sp(p,q)
    assert np.max(abs(Ub@(slash(p)-m*I)))<1e-11 and np.max(abs((slash(q)+m*I)@V))<1e-11
    blocks={b:sum(ks[j] for j in b) for L in PART for b in L}
    out=np.zeros((4,4),complex); dd=[]
    for B in PART:
        if case in ('der','no_contact') and len(B)!=4:continue
        R=I.copy();qj=p.copy();seen=set();used=False
        for i,b in enumerate(B):
            if case=='der':R=R@(alpha*slash(blocks[b])@G5)
            else:R=R@((-1j*m)*((2j*alpha)**len(b))*(G5 if len(b)%2 else I))
            if i!=len(B)-1:
                qj=qj-blocks[b];seen.update(b)
                d=dot(qj,qj)-m*m
                dd.append(abs(d))
                if cut is not None and seen==cut:
                    d=1.
                    used=True
                R=R@(1j*(slash(qj)+m*I)/d)
        if cut is None or used:out+=R
    return Ub@out@V, min(dd)

def two(k0,k1,p):
    """Derivative two-leg subamplitude matrix (with Feynman i)."""
    out=np.zeros((4,4),complex)
    for a,b in [(k0,k1),(k1,k0)]:
        r=p-a
        out+=slash(a)@G5@(1j*(slash(r)+m*I)/(dot(r,r)-m*m))@slash(b)@G5
    return out

def cert():
    import sympy as s
    from sympy.physics.matrices import mgamma
    i=s.I;R=s.Rational;I=s.eye(4)
    g=[mgamma(j) for j in range(4)]
    g5=i*g[0]*g[1]*g[2]*g[3]
    K=s.sqrt(7)/4
    ks=[s.Matrix(v) for v in ([1,0,0,K],[1,0,0,-K],[1,0,0,K],[-R(3,4),0,0,0])]
    p=s.Matrix([R(9,8),s.sqrt(10)/8,0,s.sqrt(7)/8]);q=s.Matrix([R(9,8),-s.sqrt(10)/8,0,s.sqrt(7)/8])
    def sl(v):return v[0]*g[0]-sum((v[j]*g[j] for j in range(1,4)),s.zeros(4))
    def norm(v):return v[0]**2-sum(x*x for x in v[1:])
    assert p+q==sum(ks,s.zeros(4,1)) and norm(p)==1 and norm(q)==1
    out=s.zeros(4);mind=None
    for per in it.permutations(range(4)):
        Q=p.copy();A=I
        for j,k in enumerate(per):
            A=A*sl(ks[k])*g5
            if j<3:
                Q-=ks[k];D=norm(Q)-1
                mind=abs(D) if mind is None else min(mind,abs(D))
                A=A*i*(sl(Q)+I)/D
            A=A.applyfunc(s.expand)
        out+=A
    tr=s.simplify(s.trace((sl(p)+I)*out*(sl(q)-I)*g[0]*out.conjugate().T*g[0]))
    assert tr.is_Rational and tr>0
    return str(tr),str(mind),float(tr)

def main():
    K=math.sqrt(7)/4
    kp,on0,km=on(np.array([0.,0.,K])),on(np.zeros(3)),on(np.array([0.,0.,-K]))
    x,p,q=fixture(kp,km,kp,on0,0.)
    b,d=calc(x,p,q,'der');bx,_=calc(x,p,q,'phase');bad,_=calc(x,p,q,'no_contact')
    ss,dd,f=cert()
    assert abs(np.linalg.norm(b)**2/f-1)<3e-12 and abs(float(d)-float(Fraction(dd)))<1e-12, (d,dd,np.linalg.norm(b)**2,f)
    rng=np.random.default_rng(170);errs=[];dds=[]
    for j in range(120):
        a=[on(np.array([0.,0.,t*K])+rng.uniform(-.015,.015,3)) for t in [1,-1,1]]
        r=on(rng.uniform(-.04,.04,3))
        kk,pp,qq=fixture(*a,r,rng.uniform(-.9,.9),rng.uniform(-math.pi,math.pi))
        bb,di=calc(kk,pp,qq,'der',alpha=.41)
        bc,_=calc(kk,pp,qq,'phase',alpha=.41)
        errs.append(np.linalg.norm(bb-bc)/(1+np.linalg.norm(bb)))
        dds.append(di)
    assert max(errs)<1e-9 and np.max(abs(b-bx))<1e-10
    # Opposing incoming scalar collision at E=3/(2sqrt(2)), followed by rescattering.
    a,b0,c=on(np.array([0.,0.,.75])),on(np.array([0.,0.,-.75])),kp
    Q=a+b0+c-on0;s=dot(Q,Q);pstar=math.sqrt(s/4-m*m)
    ca=(Q[0]/2-a[0])*math.sqrt(s)/(Q[3]*pstar)
    kk,pp,qq=fixture(a,b0,c,on0,ca)
    qint=pp-c+on0
    assert abs(dot(qint,qint)-m*m)<1e-12 and qint[0]>0
    assert np.max(abs(qint+qq-a-b0))<1e-12
    cut={2,3}
    res,_=calc(kk,pp,qq,'der',cut=cut)
    res2,_=calc(kk,pp,qq,'phase',cut=cut)
    norm=np.linalg.norm(res)
    assert norm>.1 and np.linalg.norm(res-res2)<1e-10
    ubar,v=sp(pp,qq)
    ubint,_=sp(qint,qq)
    uint=G[0]@ubint.conj().T
    assert np.max(abs(uint@ubint-(slash(qint)+m*I)))<1e-11
    C=ubar@two(c,-on0,pp)@uint
    P=ubint@two(a,b0,qint)@v
    factor_error=float(np.linalg.norm(res-1j*C@P))
    assert factor_error<1e-11
    rows=[]
    for j in [1e-2,1e-3,1e-4,1e-5,1e-6]:
        kk,pp,qq=fixture(a,b0,c,on0,ca+j)
        val,_=calc(kk,pp,qq,'der')
        qint=pp-c+on0
        D=dot(qint,qint)-m*m
        rows.append(dict(delta_angle_cos=j,D=D,residue_relative_error=float(np.linalg.norm(D*val-res)/norm)))
    assert rows[-1]['residue_relative_error']<1e-4
    print(json.dumps(dict(exact_spin_sum=f,exact_rational=ss,exact_min_denominator=dd,
        max_contact_omission_error=float(np.linalg.norm(b-bad)),
        max_relative_basis_error=float(max(errs)),smallest_random_den=float(min(dds)),pole_cos=ca,
        pole_norm=float(norm),pole_factorization_error=factor_error,pole_limits=rows),indent=2))

if __name__=='__main__':main()
