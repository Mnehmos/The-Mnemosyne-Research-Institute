import json
from math import atan, asinh, pi, sqrt
from audit import grid, optimal
def bound(L):
    return sqrt(9*asinh(L)**2-atan(L)**2)/(4*pi*pi)
out=[]
for L in (.5,1,2,4):
    B=bound(L)
    C=sqrt(asinh(L)**2-atan(L)**2)/(8*pi*pi)
    samples={}
    for R,n in ((30,384),(100,640),(400,2600),(1200,7200)):
        c=R**2*optimal(R,grid(n,L,1))[0]
        assert c<B
        samples[str(R)]=c
    assert abs(samples['1200']/C-1)<0.012
    out.append(dict(Lambda_over_m=L,R2C_upper_all_R=B,R2C_asymptote=C,observed=samples,K_ceiling_all_R_eps_0p1_mass_ratio_1=6*pi*pi*(B/.9)**2))
print(json.dumps(out,indent=2))
