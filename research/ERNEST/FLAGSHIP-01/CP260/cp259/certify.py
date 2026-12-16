"""Exact verification: all uses of floats below are presentation only."""
from fractions import Fraction as F
from itertools import product
from functools import cache
import json
from mass import mass_matrix,W
from prior.exact import R,plus,times,neg,P,exact_rho,exact_launch,exact_integral,ldl

n=len(W)
@cache
def M(r):return mass_matrix(r)
@cache
def I(l,y):return exact_integral(l,y,W)
def rational(K):return [[R(k)for k in row]for row in K]
@cache
def K(kind,s,l):
    if kind=='mass':return M(s)
    if kind=='rho':return rational(exact_rho(l,s,W))
    return rational(exact_launch(s,W,kind))

def pos(S):
    U=[[F(a+b,2*P)for a,b in row]for row in S]
    rad=max(F(b-a,2*P)for row in S for a,b in row)
    for j in range(n):U[j][j]-=n*rad
    return min(ldl(U)),rad

CHEAP=F(60)
assert pos(M(CHEAP))[0]>0

def bound(r):
    l,y=map(F,[r['l'],r['y']])
    a=[(k,F(s),F(w))for k,s,w in r['weights']]
    assert all(w>=0 for k,s,w in a)
    S=[x.copy()for x in I(l,y)]
    csum=F(0)
    for kind,s,w in a:
        H=K(kind,s,l); wn=R(w if kind=='mass' else -w)
        if kind=='mass':csum+=w
        for j,k in product(range(n),repeat=2):S[j][k]=plus(S[j][k],times(wn,H[j][k]))
    H=M(CHEAP)
    for p in range(12,1,-1):
        add=F(1,10**p)
        Z=[[plus(S[j][k],times(R(add),H[j][k])) for k in range(n)]for j in range(n)]
        try:
            pivot,error=pos(Z)
            cap=csum+add
            return dict(l=r['l'],y=r['y'],mode=r['mode'],cap=str(cap),cap_display=float(cap), numerical_optimum=r['numeric'],add=str(add),smallest_pivot=float(pivot),verification_error_bound=float(n*error),n_nonzero_duals=len(a),prior_cp256_sampled=float(r['mix_at_sampled_cap']))
        except AssertionError:continue
    raise RuntimeError((r['l'],r['y'],r['mode'],p))
if __name__=='__main__':
 d=json.load(open('designs.json')); rows=__import__('loadrows').loadrows()
 assert len(rows)==3*sum(map(len,d['rays'].values()))
 for r in rows:
    assert r['y'] in d['rays'][r['l']]
    for kind,s,w in r['weights']:
        if kind=='mass':assert s in d['radii']
        elif kind in ('pt0','q0'):assert s in d['launch_dec_radii'] and r['mode']!='mass'
        else:assert kind=='rho' and 0<F(s)<=F(r['y']) and r['mode']=='onray'
 out=[bound(r) for r in rows]
 json.dump(out,open('certificates.json','w'),sort_keys=True,indent=2)
 for mode in ('mass','DEC','onray'):
    u=[r for r in out if r['mode']==mode];mx=max(u,key=lambda r:r['cap_display']); x=next(r for r in u if r['l']=='5' and r['y']=='.38')
    print(mode,'central',x,'max',mx)
