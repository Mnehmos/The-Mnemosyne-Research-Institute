"""Constant rescaling g -> k g: W -> k^-2 W, du_i unchanged, P_F(h) -> k^-1 P_F(h). Exact mod p, 3 random metrics.
Hence sqrt|g| D_g(w)^{ab} scales as k^(-3-2K) for w fixed. Run from this directory."""
import sys,os,random,json
sys.argv=['x','5']; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','review_2026-12-21','code'))
import numpy as np, c01_jets as c
P,M=c.P,c.M; rng=random.Random(5); out=[]
orig=c.det_adj
def raw(G,h,k=1):
    # c01's inverse assumes g0 = eta. For k*g use (kg)^-1 = g^-1/k, det(kg) = k^4 det g; everything else is computed from k*g itself.
    def da(m):
        Y,dt=orig(c.inv(k)*m%P); return c.inv(k)*Y%P,pow(k,4,P)*dt%P
    c.det_adj=da
    r=c.invariants(c.withh(G,h),'poly')
    if r is None: return None
    L,W,Rs,*_=r
    return int(W[0,0]),int(Rs[0,0]),[[int(f[0,k]) for k in c.lin] for f in L],[int(f[1,0]) for f in L]
while len(out)<3:
    g=c.rnd_metric(rng); h=np.array([[c.rser(rng) for _ in range(4)] for _ in range(4)]); h=(h+h.transpose(1,0,2))%P
    k=rng.randint(2,50); a=raw(g,h); b=raw(k*g%P,h,k)
    if a is None or b is None: continue
    ik=c.inv(k); out.append(dict(k=k,W=b[0]==a[0]*ik*ik%P,R=b[1]==a[1]*ik%P,gradients=b[2]==a[2],P=b[3]==[x*ik%P for x in a[3]],P_nonzero=any(a[3])))
json.dump(out,open('results/s01.json','w'),indent=1); print(out)
