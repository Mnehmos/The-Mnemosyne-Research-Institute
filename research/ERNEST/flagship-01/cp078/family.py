"""Search within a small smooth, disjoint-support packet family (not a general ceiling)."""
import json
import numpy as np
from scipy.optimize import differential_evolution
from scipy.signal import fftconvolve
from scipy.integrate import simpson
from rays import wave_spec,full_support,exact_integrals,coeff,optimal,combined,norm_bump,bump,c0
m=.25;E0=.995*np.hypot(m,1)
x,w,f=norm_bump(180,1.)
ib=w@f
def par(v):
    lo,delta,b,s=v
    hi=lo+delta
    mx=np.sqrt(max(0.,min(2*E0*lo-lo*lo-m*m,2*E0*hi-hi*hi-m*m)))
    bc=b*mx/np.sqrt(2)
    room=s*mx
    dw=(room-bc-.01*mx)/2
    if dw<=0: return None
    dc=room-dw
    dy=.995*mx*np.sqrt(1-s*s)
    return lo,hi,bc,dc,dw,dy
def crude(v):
    p=par(v)
    if p is None or p[2]<=0:return 0.
    lo,hi,bc,dc,dw,dy=p
    w=np.linspace(lo,hi,1401);ds=w[1]-w[0]
    h=bump((2*w-hi-lo)/(hi-lo));h/=np.sqrt(simpson(h*h,x=w))
    F=fftconvolve(h,h)*ds;J=fftconvolve(h/w,h/w)*ds
    bm=bc*ib**2
    dm=np.sqrt(2)*dc*np.sqrt(dw*dy)*ib**2
    A=8*np.pi*c0**2*bm*bm*simpson(w*h*h,x=w)
    C=16*np.pi*c0**4*bm*bm*dm*dm*ds*np.dot(F,J)
    return C*C/A
if __name__=='__main__':
    q=differential_evolution(lambda v:-1e8*crude(v),[(.041,.8),(.04,1.),(.15,.95),(.3,.995)],
                             popsize=10,maxiter=65,tol=1e-7,seed=7805,polish=True)
    lo,hi,bc,dc,dw,dy=par(q.x)
    S=wave_spec(hc=(lo+hi)/2,hw=(hi-lo)/2,bc=bc,dc=dc,dw=dw,dy=dy)
    E,p=full_support(S,m);ef,cc=exact_integrals(S)
    t=np.linspace(-450,450,30001)
    tt=coeff(S,m,t)
    vals=simpson(tt,x=t,axis=1)
    assert abs(vals[0]/ef-1)<1e-5
    o=optimal(vals,.5,.01)
    neg=simpson(np.maximum(0.,-combined(tt,o['q'],.5,.01)),x=t)
    print(json.dumps(dict(negative_part=float(neg),idealized_radius_needed=float(1/(4*np.pi*.01*neg)),parameters={k:S[k] for k in ('hc','hw','bc','dc','dw','dy')},
                          Emax=E,pmax=p,cutoff_zeta=.01,coeffs=vals.tolist(),frequency_cross=cc,
                          free_coefficient_exact=ef,q_positive=o,n_evaluated=q.nfev),indent=2))
