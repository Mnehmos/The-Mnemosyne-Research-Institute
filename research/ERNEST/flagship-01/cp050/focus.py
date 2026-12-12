"""Targeted continuum controls on the shallow dip identified by the coarse scan."""
from verify import *
from scipy.optimize import minimize_scalar
with open("dip.csv","w",newline="") as f:
    fo=open("dip_rays.csv","w",newline=""); o=csv.writer(fo);o.writerow(["R","N","v","entry_t","total_optical","Dirac_optical"])
    w=csv.writer(f);w.writerow(["R","N","r","t_min","max_total_Tkk","total_density","Dirac_Tkk_in","Dirac_Tkk_out","M_eff","center_identity_error"])
    for R,N in [(36,144),(36,232),(36,318),(45,400)]:
        P=Model(R,N,1.5,.5,4e-11); P.run()
        for r in (0.,.025,.05,.10,.15,.25):
            res=minimize_scalar(lambda t:max(P.stress(t,r)[:2]),bounds=(9.28,9.76),method="bounded",options={"xatol":2e-12})
            S=P.stress(res.x,r)
            Id=(4*S[6]-C*S[5]*S[9])/3+S[8]**2 if r==0 else np.nan
            w.writerow([R,N,r,res.x,res.fun,S[4],S[2],S[3],S[5],Id-S[0]])
        for v in (9.4,9.5,9.6):
            for t0 in (0.,9.35):
                o.writerow([R,N,v,t0,*P.optics(v,t0)])
        fo.flush()
        f.flush()
