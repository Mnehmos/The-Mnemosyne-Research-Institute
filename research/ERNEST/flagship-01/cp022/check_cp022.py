"""Check CP022 action derivatives and characteristic controls. NumPy and SymPy."""
import csv
from pathlib import Path
import numpy as np
import sympy as s
v, a, ax, axx, b, px, pxx, Y, q = s.symbols('v A Ax Axx B PX PXX Y q', real=True)
pt, ps, ht, hs, eps = s.symbols('pt ps ht hs eps', real=True)
dx=(v+eps*pt)**2-(eps*ps)**2-v*v
yy=Y+(eps*ht)**2-(q+eps*hs)**2+q*q
w=(v+eps*pt)*eps*ht-eps*ps*(q+eps*hs)
lag=px*dx+pxx*dx**2/2+(a+ax*dx+axx*dx**2/2)*yy/2+b*w*w/2
D=px+ax*Y/2
K=2*D+4*v*v*(pxx+axx*Y/2)
Z=a+b*v*v
G=2*D-b*q*q
target=(K*pt**2-G*ps**2+Z*ht**2-a*hs**2)/2-2*ax*v*q*pt*hs-b*v*q*ht*ps
assert s.expand(s.expand(lag).coeff(eps,2)-target)==0
# Rank-one variation of the contravariant metric by k^mu k^nu.
dx=eps*v*v
yy=Y+eps*q*q
w=eps*v*q
lag=px*dx+pxx*dx**2/2+(a+ax*dx+axx*dx**2/2)*yy/2+b*w*w/2
T=2*s.expand(lag).coeff(eps,1)
assert s.expand(T-(v*v*G+Z*q*q))==0

def evaluate(X,A,B,K,D,Ax,Q):
    Z=A+B*X
    G=2*D-B*Q
    mix2=X*(2*Ax+B)**2*Q
    null=2*X*D+A*Q
    coeff=[K*Z,-(K*A+Z*G+mix2),G*A]
    roots=np.roots(coeff)
    assert np.allclose(null,X*G+Z*Q,atol=2e-12,rtol=2e-12)
    return Z,G,null,*sorted(roots,key=lambda x:x.real)

cases=[
 ('canonical',1,1,0,2,.5,0,1),
 ('entrained_causal',1,1,.25,2,.5,0,1),
 ('negative_null',1,1,-.75,2,-.6,0,1),
 ('negative_null_strong_mix',1,1,-.75,2,-.6,3,1),
 ('off_axis_uncoupled',1,1,.25,2,.5,0,0)]
rows=[]
for name,*par in cases:
    Z,G,T,c0,c1=evaluate(*par)
    rows.append([name,Z,G,T,c0,c1,par[1]/Z])
    if name.startswith('negative'):
        assert T<0 and c0<0<c1
    else:
        assert 0<c0<=c1<=1 and 0<par[1]/Z<=1
rng=np.random.default_rng(14022)
count_neg=count_causal=0
for _ in range(12000):
    X,A,K,Q=10**rng.uniform(-1,1,4)
    Z=A*10**rng.uniform(-1,1)
    B=(Z-A)/X
    D,Ax=rng.uniform(-2,2,2)
    Z,G,T,c0,c1=evaluate(X,A,B,K,D,Ax,Q)
    if T<0:
        count_neg+=1
        assert G<0 and c0<0<c1
    if c0>0 and c1<=1 and A/Z<=1:
        count_causal+=1
        assert T>0
with Path(__file__).with_name('cp022_results.csv').open('w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['control','triplet_kinetic_Z','phase_gradient_G','null_stress','coupled_c2_low','coupled_c2_high','transverse_internal_c2'])
    w.writerows(rows)
print('Symbolic action and metric identities passed.')
print(f'Random controls 12000, null-negative {count_neg}, ghost-free causal {count_causal}.')
for row in rows:
    print(*row)
