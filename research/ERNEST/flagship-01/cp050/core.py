"""Small-radius and density-constrained audit near the coarse center dip."""
from verify import *
from scipy.optimize import minimize_scalar
with open("core.csv","w",newline="") as f:
    w=csv.writer(f);w.writerow(["R","N","radius","min_total_nullmax","time","density_at_min","rho_positive_constrained_min","last_sample_negative_rho"])
    for R,N in [(36,144),(36,232),(45,400)]:
        P=Model(R,N,1.5,.5,4e-11);P.run()
        r=np.r_[0.,.00025,.0005,.001,.002,.003,.004,.006,.01,.015,.02]
        tstar=minimize_scalar(lambda t: max(P.stress(t,0)[:2]),bounds=(9.28,9.76),method="bounded").x
        t=np.linspace(tstar-.035,tstar+.035,321)
        z=P.stress(t[:,None],r[None,:]); T=np.maximum(z[0],z[1])
        for k,x in enumerate(r):
            i=np.argmin(T[:,k]); dense=T[z[4,:,k]>0,k]; nr=t[z[4,:,k]<0]
            w.writerow([R,N,x,T[i,k],t[i],z[4,i,k],np.min(dense) if dense.size else np.nan,nr[-1] if nr.size else np.nan])
        f.flush()
