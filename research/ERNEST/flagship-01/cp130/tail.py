"""Extend the identical covariance to a radius where an absolute tail bound is useful."""
import json
from pathlib import Path
import numpy as np
# Reuse definitions, not the two-grid driver at the end of run.py.
src=Path('run.py').read_text()
exec(src.rsplit('\nans=[]\nfor step,nn,end',1)[0])
old=np.load('profiles.npz')
from scipy.special import erfcx
from math import exp,pi,sqrt
rr0=old['radius']; pf0=old['stress']
ans=[]
for h,nn in [(.5,172),(.25,220)]:
    ext=np.arange(180+h,360+h/2,h)
    pf,tn,te=profile(ext,nn)
    rr=np.r_[rr0,ext]
    tab=np.vstack([pf0,pf])
    z1=test(rr,tab,tn,te)
    for row in z1.get('rows',[]):
        D=z1['tail_abs_bound']
        width_d=row["width"]; u=(rr[-1]-R)/width_d; pref=exp(-u*u); dust=8*pi*z*d["q"]*z1["reserve_frac"]*pref*width_d*((R*R+width_d**2/2)*sqrt(pi)/2*erfcx(u)+R*width_d+width_d**2*u/2); D+=dust
        flu=CubicSpline(rr,tab[:,0]+tab[:,2]); row["C_second_at_R"]=2/R**2+8*pi*z*R*float(flu(R,1))
        row['tail_rC_interval']=[row['rC_end']-D,row['rC_end']+D]
        row['tail_bootstrap_passes']=bool(0<row['rC_end']-D<=row['rC_end']+D<rr[-1])
    z1.update(end=rr[-1],quadrature_exterior=nn,dr_exterior=h)
    ans.append(z1)
    print(json.dumps(z1),flush=True)
    Path('tail.json').write_text(json.dumps(ans,indent=2)+'\n')
