import json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from matplotlib import pyplot as plt
R0=.39;mu=.25;Q=.8;H=.1
fi=lambda r:1-H**2*r*r
b0=(2-Q*Q/R0-H*H*R0**3+mu*mu/R0)/(2*mu)
u0=np.sqrt(b0*b0-fi(R0))
g0=b0-u0-mu/R0
assert .11<g0<.13
def geom(r,g):
    s=mu/r;b=s+g;f=fi(r); u=(f/b-b)/2
    fo=g*(f/b-s)
    Mass=r/2*(1+Q*Q/(r*r)-fo)
    Mr=(1-Q*Q/(r*r))/2-g/2*(f/b-s)-r*g/2*(-2*H*H*r/b+f*s/(r*b*b)+s/r)
    B=b*Mr/mu;c=4*b/mu
    return u,Mass,B,c,fo
def go(eta,p,alt=False):
    def ep(v):return -np.inf if not eta else np.log(eta*(p-1))-p*np.log1p(v)
    def rhs(v,Y):
        r,L,t=Y
        if alt:
            # subtracted variable w/j in a tail, or direct log w for vacuum.
            lw=L+ep(v) if eta else L
        else:lw=L
        g=np.exp(lw/2)
        u,_,B,c,_=geom(r,g)
        d=2*B+c*np.exp(ep(v)-lw)
        if alt and eta:d+=p/(1+v)
        return [u*g,d,g]
    def stop(v,Y):return Y[0]-.43
    stop.terminal=True;stop.direction=1
    z0=np.log(g0*g0)-(ep(0) if alt and eta else 0.)
    out=solve_ivp(rhs,(0,3000),[R0,z0,0.],events=stop,rtol=2e-12 if alt else 3e-10,
        atol=2e-13 if alt else 3e-11,dense_output=True,max_step=1. if alt else 2.,method='LSODA')
    assert out.success
    tv=out.t[-1]
    t=np.r_[0,np.geomspace(.03,tv,530)]
    r,L,proper=out.sol(t)
    es=np.array([ep(v) for v in t])
    lw=L+es if alt and eta else L
    g=np.exp(lw/2)
    v,Mass,B,c,fo=geom(r,g)
    inc=np.exp(es-lw)/(4*np.pi*r*r)
    assert np.all((g>=0)&(g<=.13)&(r>=R0-1e-10)&(r<=.43+1e-9)&(v>0))
    if eta:
        assert np.max(np.diff(Mass))<1e-8
        bal=-2*B[-1]/(4*np.pi*r[-1]**2*c[-1])
    else:bal=0.
    return dict(eta=eta,p=p,v_end=float(tv),radius=float(r[-1]),u_end=float(v[-1]),proper_time=float(proper[-1]),
        mass_end=float(Mass[-1]),flux_end=float(inc[-1]),balance_flux=float(bal),left_box=bool(len(out.t_events[0])),
        g_end=float(g[-1])),(t,r,v,inc)
def main():
    rows=[];fig,ax=plt.subplots(1,2,figsize=(7.8,2.55),layout='constrained')
    for eta,p in [(0.,3.),(1e-5,1.4),(1e-5,2.),(1e-5,2.5),(1e-5,3.),(1e-5,4.),(1e-7,2.5)]:
        a,curves=go(eta,p); b,_=go(eta,p,True)
        assert a['left_box']==b['left_box']
        for k in ['radius','u_end','mass_end','proper_time','v_end']:
            assert abs(a[k]-b[k])<3e-6*max(1,abs(b[k])),(k,a,b)
        if eta:
            assert abs(a['flux_end']-b['flux_end'])<1e-6
            assert abs(a['flux_end']-a['balance_flux'])<.02
        a['alt']=b;rows.append(a)
        t,r,u,I=curves
        label='vacuum' if eta==0 else f'p={p:g}, dose={eta:g}'
        for aa,z in zip(ax,(r,I)):aa.plot(1+t,z,label=label)
    for aa,y in zip(ax,['Areal radius R','Local incident energy density']):
        aa.set(xscale='log',xlabel='1 + adapted advanced time',ylabel=y)
    ax[0].legend(fontsize=6)
    fig.savefig('mirror.png',dpi=195)
    with open('result.json','w') as f:json.dump(rows,f,indent=2);f.write('\n')
    for a in rows:print(*(a[k] for k in ('eta','p','v_end','radius','u_end','mass_end','flux_end','balance_flux','left_box')))
if __name__=='__main__':main()
