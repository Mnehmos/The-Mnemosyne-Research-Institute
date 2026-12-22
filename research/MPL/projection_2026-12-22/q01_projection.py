"""Checks for PROJECTION_NOTE.md. Run from this directory: python3 q01_projection.py (needs numpy, sympy)."""
import sys,os,random,json
sys.argv=['x','5']; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','review_2026-12-21','code'))
import numpy as np, sympy as sp
import c01_jets as c
P,M=c.P,c.M; out={}
# 1. two oscillators: eliminating y gives a local even (self-adjoint) fourth-order operator
s,a,b,g=sp.symbols('s a b g'); p=sp.expand(sp.Matrix([[s**2+a,g],[g,s**2+b]]).det())
out['eliminated_operator']=str(p); out['self_adjoint']=sp.expand(p-p.subs(s,-s))==0
# exact trajectory satisfies it
t=sp.symbols('t'); A=sp.Matrix([[0,0,1,0],[0,0,0,1],[-3,-1,0,0],[-1,-2,0,0]]); z=sp.Matrix([1,2,-1,3])
x=[(A**k*z)[0] for k in range(5)]; out['trajectory_residual']=str(x[4]+5*x[2]+(6-1)*x[0])
# 2. Lamb string: outgoing wave on y>0 turns into local friction
r,T,m,k=sp.symbols('rho T m k',positive=True); X=sp.Function('X'); y=sp.symbols('y'); v=sp.sqrt(T/r)
u=X(t-y/v); out['wave_eq']=sp.simplify((r*sp.diff(u,t,2)-T*sp.diff(u,y,2)).doit())==0
out['string_force_plus_friction']=str(sp.simplify((T*sp.diff(u,y)).doit().subs(y,0).doit()+sp.sqrt(r*T)*sp.diff(X(t),t)))
# 3. Bateman doubling of the damped oscillator
x1,y1=sp.Function('x')(t),sp.Function('q')(t); ga=sp.symbols('gamma')
L=y1*(sp.diff(x1,t,2)+ga*sp.diff(x1,t)+k*x1); out['bateman']=str(sp.diff(L,y1))
# 4. metrics with a Killing vector: J, J_i and Theta vanish; generic control does not
rng=random.Random(11)
def metric(killing):
    G=np.zeros((4,4,2,M),int)
    for i in range(4):
        for j in range(i,4):
            for n,e in enumerate(c.exps):
                if sum(e)==0: q=(P-1 if i==0 else 1) if i==j else 0
                elif killing and e[0]>0: q=0
                else: q=rng.randint(-9,9)%P
                G[i,j,0,n]=G[j,i,0,n]=q
    return G
def pert():
    h=np.zeros((4,4,M),int)
    for i in range(4):
        for j in range(i,4):
            for n in range(M): h[i,j,n]=h[j,i,n]=rng.randint(-9,9)%P
    return h
def det(m):
    m=[list(map(int,r)) for r in m]; d=1
    for i in range(4):
        k=next((k for k in range(i,4) if m[k][i]%P),None)
        if k is None: return 0
        if k!=i: m[i],m[k]=m[k],m[i]; d=-d
        d=d*m[i][i]%P; iv=c.inv(m[i][i])
        for k in range(i+1,4):
            f=m[k][i]*iv%P; m[k]=[(p-f*q)%P for p,q in zip(m[k],m[i])]
    return d%P
def data(G,h):
    r=c.invariants(c.withh(G,h),'poly')
    if r is None: return None      # W not a square mod p: redraw (says nothing about the claim)
    Ls,W,*_=r
    gr=[[int(f[0,k]) for k in c.lin] for f in Ls]; Pu=[int(f[1,0]) for f in Ls]
    J=det(gr[:4]); Ji=[det([gr[4] if j==i else gr[j] for j in range(4)]) for i in range(4)]
    return int(W[0,0]),J,Ji,(Pu[4]*J-sum(Pu[i]*Ji[i] for i in range(4)))%P
for name,kill in(('stationary',True),('generic_control',False)):
    res=[];red=0
    while len(res)<3:
        q=data(metric(kill),pert())
        if q is None: red+=1; continue
        w,J,Ji,th=q; res.append(dict(W_nonzero=w!=0,J_zero=J==0,Ji_zero=not any(Ji),Theta_zero=th==0))
    out[name]=res; out[name+'_redraws']=red
json.dump(out,open('results/q01.json','w'),indent=1); print(json.dumps(out,indent=1))
