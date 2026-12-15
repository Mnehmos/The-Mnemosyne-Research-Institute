#!/usr/bin/env python3
"""Independent exact signs and high precision finite-sample scaling diagnostics."""
import json
from itertools import product
import mpmath as m
import sympy as S

X=S.Matrix([[0,1],[1,0]])
Y=S.Matrix([[0,-S.I],[S.I,0]])
Z=S.diag(1,-1)
h=S.symbols('h', real=True)
I=S.eye(2)
def cz(A,B):
    return all(S.simplify(z.rewrite(S.exp))==0 for z in A-B)
for j,old,new in [(1,X,Y),(-1,Y,X)]:
    U=S.cosh(h)*I+S.sinh(h)*new
    Ui=S.cosh(h)*I-S.sinh(h)*new
    assert cz(S.conjugate(U.T)*Z*U,Z)
    assert cz(Ui*(S.I*Z)*U, S.I*Z*S.cosh(2*h)+j*old*S.sinh(2*h))
    assert cz(Ui*old*U, old*S.cosh(2*h)+j*S.I*Z*S.sinh(2*h))

def measure(dps):
    with m.workdps(dps):
        results=[]
        f=lambda r:1-2/r
        w=lambda r:m.sqrt(f(r))/r
        deriv=lambda F,r:f(r)*m.diff(F,r,method='step',addprec=50)
        for k,e,n in product((64,256,1024),(4,16),(0,1,2,4)):
            E=k/m.sqrt(27)+e
            r=3+n*m.sqrt(m.mpf(e)/k)
            theta=lambda r:m.atanh(k*w(r)/E)/2
            p=lambda r:m.sqrt(E**2-(k*w(r))**2)
            b=lambda r:-deriv(theta,r)
            eta=lambda r:-m.atanh(b(r)/p(r))/2
            p1=lambda r:m.sqrt(p(r)**2-b(r)**2)
            b1=lambda r:-deriv(eta,r)
            eta1=lambda r:m.atanh(b1(r)/p1(r))/2
            p2=lambda r:m.sqrt(p1(r)**2-b1(r)**2)
            b2=lambda r:-deriv(eta1,r)
            d=m.mpf(e)/k+(r-3)**2
            vals=[p(r)/(k*m.sqrt(d)),abs(b(r))*m.sqrt(d),abs(b1(r))*k*d**m.mpf('1.5'),
                  abs(b2(r))*k**2*d**m.mpf('2.5'), abs(b(r)/p(r)),abs(b1(r)/p1(r)),
                  abs(p2(r)/p(r)-1)*(k*d)**2]
            results.append([k,e,n]+[float(z) for z in vals])
        return results
a,b=measure(45),measure(75)
err=max(abs(x-y) for A,B in zip(a,b) for x,y in zip(A,B))
assert err < 1e-12
assert all(row[7]<.5 and row[8]<.5 and row[3]>0 for row in b)
print(json.dumps(dict(cases=len(a),precision_comparison_max_abs=err,
    fields=['k','e','n','p_over_k_sqrt_s','b_sqrt_s','b1_k_s_to_1p5','b2_k2_s_to_2p5','b_over_p','b1_over_p1','rel_p2_error_times_ks2'],
    min_scaled_momentum=min(r[3] for r in b), maxima=[max(r[i] for r in b) for i in range(3,10)],
    samples=b,versions=dict(mpmath=m.__version__,sympy=S.__version__)),indent=2))
