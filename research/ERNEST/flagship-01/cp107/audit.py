"""Independent result checks: matched domains, affine residuals and Einstein-radius turning sphere."""
import csv,json,numpy as np
from scipy.optimize import brentq
from evolve import initial,interp,ROOT
data=json.load(open('results.json'))
fine=[x for x in data if x['kind']=='screen' and x['N']==2401]
base=[x for x in data if x['kind']=='screen' and x['N']==1201 and x['w']==.15 and x['cfl']==.34][0]
c=lambda x:np.array(x['history'][-1]['local_y'])
for r in data[-2:]:
    assert np.max(abs(c(r)-c(base)))<9e-10
    assert abs(r['interpolated_first_grid_trap']-base['interpolated_first_grid_trap'])<1e-7
out=[]
for x in fine:
    N=x['N'];l=np.linspace(x['lo'],x['hi'],N);h=l[1]-l[0]
    y,D,c0,rB,A2=initial(l,x['w'],x['excess'])
    G=y[2];i=np.flatnonzero((G[:-1]>0)&(G[1:]<0))[0]
    lstar=brentq(lambda u:interp(G,u,l,h),l[i],l[i+1])
    r,U,G,B,S,f,p,q=interp(y,lstar,l,h)
    V=1.5*np.expm1(-2*f/ROOT)**2
    assert lstar<rB-x['w'] and abs(G)<1e-12
    Udot=-1/(2*r)-r*q*q/2+r*V
    assert Udot<-.40
    budgets=np.asarray(x['history'][-1]['running_affine_budget'])
    assert budgets.max()<-.05
    assert abs(x['early'][0]['ratio']/A2-1)<.06
    assert x['max_grid_min_slope']<-.009
    assert x['max_affine_residual_over_diagnostics']<4e-8
    out.append(dict(w=x['w'],first_EF_marginal_coordinate=lstar,EF_radius=r,
       EF_normal_Udot=Udot,EF_core_end=rB-x['w'],budget_by_direction=[[b.min(),b.max()] for b in budgets],
       early_A2_ratio=x['early'][0]['ratio']/A2))
json.dump(out,open('audit.json','w'),indent=2)
print(json.dumps(out,indent=2))
