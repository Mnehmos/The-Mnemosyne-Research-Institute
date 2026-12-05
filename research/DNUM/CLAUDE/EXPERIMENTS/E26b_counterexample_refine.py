import sys, json, numpy as np, mpmath as mp
sys.path.insert(0,'CLAUDE/EXPERIMENTS')
mp.mp.dps=40
def y_of_a(a): return mp.sqrt(2+2*mp.cos(mp.mpf(2)/3*mp.acos(-a)))
def r_isco(a):
    z1=1+(1-a*a)**(mp.mpf(1)/3)*((1+a)**(mp.mpf(1)/3)+(1-a)**(mp.mpf(1)/3)); z2=mp.sqrt(3*a*a+z1*z1)
    return 3+z2-mp.sqrt((3-z1)*(3+z1+2*z2))
res={}
for a,fac in [(mp.mpf('0.95'),mp.mpf('1.0005')),(mp.mpf('0.9'),mp.mpf('1.0005'))]:
    re_=r_isco(a)*fac; x=mp.sqrt(re_); y=y_of_a(a); lc=a+y**3; rp=1+mp.sqrt(1-a*a)
    for dl in ['1e-3','1e-5','1e-8']:
        lam=lc-mp.mpf(dl); q=mp.mpf(0)
        R=lambda r:(r*r+a*a-a*lam)**2-(r*r-2*r+a*a)*(q+(lam-a)**2)
        # min of R on (r+, re): sample densely + local refinement
        rs=[rp+(re_-rp)*mp.mpf(i)/4000 for i in range(1,4001)]
        Rmin=min(R(r) for r in rs)
        g=mp.sqrt(x**3*(x**3-3*x+2*a))/(x**3+a-lam)
        res[f'{float(a)}|{dl}']=dict(r_e=float(re_),stable=bool(re_>r_isco(a)),Rmin=float(Rmin),captured=bool(Rmin>0),g=float(g))
print(json.dumps(res,indent=1))
json.dump(res,open('DATA/E26b_counterexample_refine.json','w'),indent=1)
