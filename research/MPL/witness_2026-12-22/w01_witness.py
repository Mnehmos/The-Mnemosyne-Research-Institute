"""Independent end-to-end check of the rational witness in the 'Certificate' note.
Builds an actual metric 4-jet with the stated Weyl tensor and gradients, by exact linear solves mod p, then evaluates
J and J*Theta(h) with the full curvature code of c01_jets.py. Also checks the rational Jacobian with SymPy.
Run from this directory: python3 w01_witness.py"""
import sys,os,random,json
sys.argv=['x','5']; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','review_2026-12-21','code'))
import numpy as np, sympy as sp
import c01_jets as c
P,M=c.P,c.M; out={}
# --- rational part
x,y,z=sp.symbols('x y z'); E=sp.Matrix([[x,z,0],[z,y,0],[0,0,-x-y]]); B=sp.Matrix([[1,1,0],[1,-1,1],[0,1,0]]); I=sp.eye(3)
C=sp.BlockMatrix([[E,-B],[B,E]]).as_explicit(); st=sp.BlockMatrix([[sp.zeros(3),-I],[I,sp.zeros(3)]]).as_explicit()
W,A,Pp,L=[sp.expand((m).trace()) for m in (C*C,C**3,st*C*C,st*C**3)]
at={x:1,y:2,z:0}; out['traces']=[int(v.subs(at)) for v in (W,A,Pp,L)]
u=sp.Matrix([A**2/W**3,Pp**2/W**2,L**2/W**3]); Jm=u.jacobian([x,y,z]).subs(at)
out['jacobian']=str(Jm.tolist()); out['det']=str(Jm.det()); vec=Jm.inv()*sp.Matrix([0,1,0]); out['Minv_e2']=str(list(vec))
# --- metric with this curvature: R_{abcd} lowered = C * diag(-I,I) on pairs 01,02,03,23,31,12
low=(C.subs(at)*sp.diag(-1,-1,-1,1,1,1)); R=np.zeros((4,4,4,4),int)
for i,(a,b) in enumerate(c.pairs):
    for j,(d,e) in enumerate(c.pairs):
        v=int(low[i,j])
        for (p,q,s) in((a,b,1),(b,a,-1)):
            for (r,t,s2) in((d,e,1),(e,d,-1)): R[p,q,r,t]=s*s2*v
mon=lambda l:c.idx[tuple(l.count(i) for i in range(4))]
i3=c.inv(3); g=np.zeros((4,4,2,M),int)
for i in range(4):
    g[i,i,0,0]=P-1 if i==0 else 1
    for j in range(4):
        for k in range(4):
            for l in range(4): g[i,j,0,mon([k,l])]=(g[i,j,0,mon([k,l])]-R[i,k,j,l]*i3)%P
def grads(g):
    L_,W_,Rs,*_=c.invariants(g,'poly'); return [[int(f[0,k]) for k in c.lin] for f in L_],L_,int(W_[0,0]),int(Rs[0,0])
_,L0,W0,R0=grads(g); f=lambda n,d:n*c.inv(d)%P
out['metric_W']=W0; out['metric_R']=R0
out['metric_u123_match']=[int(L0[k][0,0])==f(int(sp.fraction(u[k].subs(at))[0]),int(sp.fraction(u[k].subs(at))[1])) for k in range(3)]
rng=random.Random(7)
def solve(g,order,rows,target,n):     # affine solve in random order-`order` coefficients
    base=np.array([grads(g)[0][r] for r in rows]).ravel(); cols=[];dirs=[]
    top=[i for i,e in enumerate(c.exps) if sum(e)==order]
    for _ in range(n):
        d=np.zeros_like(g)
        for a in range(4):
            for b in range(a,4):
                for i in top: d[a,b,0,i]=d[b,a,0,i]=rng.randint(-3,3)
        dirs.append(d); cols.append((np.array([grads((g+d)%P)[0][r] for r in rows]).ravel()-base)%P)
    m=[[int(cols[j][i]) for j in range(n)]+[int((target.ravel()[i]-base[i])%P)] for i in range(len(base))]
    piv=[];r=0
    for q in range(n):
        k=next((k for k in range(r,len(m)) if m[k][q]%P),None)
        if k is None: continue
        m[r],m[k]=m[k],m[r]; iv=c.inv(m[r][q]); m[r]=[v*iv%P for v in m[r]]
        for k in range(len(m)):
            if k!=r and m[k][q]: fac=m[k][q]; m[k]=[(v-fac*w)%P for v,w in zip(m[k],m[r])]
        piv.append(q); r+=1
        if r==len(m): break
    assert r==len(m),'gradient map not onto'
    for k,q in enumerate(piv): g=(g+m[k][-1]*dirs[q])%P
    return g
g=solve(g,3,[0,1,2],np.array([[1,2,0,0],[1,0,2,0],[0,0,0,1]]),14)
g=solve(g,4,[3,4],np.array([[1,0,0,0],[0,0,0,0]]),10)
out['gradients_mod_p']=[[v if v<P//2 else v-P for v in r] for r in grads(g)[0]]
a,b,q=[f(int(4*v.p),int(v.q)) for v in vec]; h=np.zeros((4,4,M),int); i6=c.inv(6); t3=mon([0,0,0])
for (i,j,v) in((1,1,a),(2,2,b),(3,3,(-a-b)%P),(1,2,q),(2,1,q)): h[i,j,t3]=v*i6%P
Dl,Bt,nn,rows=c.readP(c.invariants(c.withh(g,h),'poly')[0]); sg=lambda v:v if v<P//2 else v-P
out['J']=sg(Dl); out['J_Theta_h']=sg(Dl*Bt%P); out['Theta_equals_NN_form']=Bt==nn
# --- one-test nonvariationality input: d^3 Box(X0^5/120) = -xi^3
X=sp.symbols('X0'); out['box_test']=str(sp.diff(-sp.diff(X**5/120,X,2),X,3))
# --- denominator count
dd={'u1':3,'u2':2,'u3':3,'u4':4*4+1,'v':4*3+1}; Jc=sum(dd[k]+1 for k in('u1','u2','u3','u4'))
out['denominators']={'J':Jc,'Ji_max':max(Jc-dd[k]+dd['v'] for k in('u1','u2','u3','u4')),'P_max':max(dd.values())+1}
json.dump(out,open('results/w01.json','w'),indent=1); print(json.dumps(out,indent=1))
