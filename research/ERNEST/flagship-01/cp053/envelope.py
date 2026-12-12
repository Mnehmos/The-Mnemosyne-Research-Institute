"""Shape-free outer bound with analytic mesh margins (non-interval roundoff)."""
import csv,sys,math
import numpy as np
from cp052_wave import modes,bump
from scipy.integrate import trapezoid
from math import comb
pi=np.pi
def spec(R,l,h):
    x=pi/R*np.arange(1,int(R*h/pi)+1)
    p=x[(x>l)&(x<h)]; e=np.hypot(1,p)
    u=np.sqrt((e+1)/(2*e)); v=u*p/(e+1)
    C=bump((2*p-l-h)/(h-l))[0];C/=np.linalg.norm(C)
    return p,e,C,u,v
def deriv(R):
    X=[]
    for a,b in ((.22,.85),(1.03,1.7)):
        p,e,C,u,v=spec(R,a,b);n=np.sqrt(2/R)
        g=np.array([n*np.sum(C*u*p**j) for j in range(7)])
        h=np.array([n*(1+1/(j+1))*np.sum(C*v*p**j) for j in range(7)])
        ge=np.array([n*np.sum(C*u*e*p**j) for j in range(7)])
        he=np.array([n*(1+1/(j+1))*np.sum(C*v*e*p**j) for j in range(7)])
        X.append((p,e,g,h,ge,he))
    (p,e,g,h,ge,he),(P,E,j,k,je,ke)=X
    AA=[(j,ge),(k,he),(g,je),(h,ke)]
    BB=[(j,h[1:]),(k,g[1:]),(g,k[1:]),(h,j[1:])]
    def total(rows,l,divide=False):
        return .5*sum(sum(comb(l,a)*f[a+int(divide)]/(a+1 if divide else 1)*v[l-a] for a in range(l+1)) for f,v in rows)
    a2,a4=[total(AA,l) for l in [2,4]]
    z0,z2,z4=[total(AA+BB,l,True) for l in [0,2,4]]
    r2=.5*(z0+total(AA+BB,1))
    op=(e.max()+E.max())/2+(p.max()+P.max())/4
    t2=op*(E.max()-e.min())**2
    return a2,a4,z2,z4,r2,t2
def cum(y,h):
    ans=np.zeros_like(y); a,b,c=y[:-2:2],y[1:-1:2],y[2::2]
    ans[2::2]=np.cumsum(h/3*(a+4*b+c))
    ans[1::2]=ans[:-1:2]+h/2*(a+b)
    return ans
def run(T,R,dh,dt,nph=144,W=None):
    r=np.linspace(0,R,2*int(np.ceil(R/(2*dh)))+1);h=r[1]
    t=np.linspace(-T,T,2*int(np.ceil(T/dt))+1);q=t[1]-t[0]
    e,a,g,b,gp,bp=modes(r,R,.22,.85)
    E,c,j,k,jp,kp=modes(r,R,1.03,1.7)
    # compute batches in angle grid: 144 x nr
    ph=np.exp(-2j*pi*np.arange(nph)/nph)
    ans=np.zeros(nph); width=0.; prev=None
    for ti,x in enumerate(t):
        yl=a*np.exp(-1j*e*x); yh=c*np.exp(1j*E*x)
        gg,bb,gpg,bpb=[F@yl for F in (g,b,gp,bp)]
        jj,kk,jpj,kpk=[F@yh for F in (j,k,jp,kp)]
        LA=.5*(jj*(g@(e*yl))+kk*(b@(e*yl))+(j@(E*yh))*gg+(k@(E*yh))*bb)
        LB=.5*(jj*bpb-kk*gpg+kpk*gg-jpj*bb)
        z=np.divide(LB-LA,r,out=np.zeros_like(LA),where=r>0)
        u=-1j*(r/2*cum(z[::-1],h)[::-1]-cum(LA,h))
        # This real product avoids an unnecessary 2x complex memory temporary per row.
        v=np.max(ph.real[:,None]*u.real-ph.imag[:,None]*u.imag,axis=1)
        cur=np.maximum(0,v)
        if prev is not None:
            near=max(0.,min(abs(t[ti-1]),abs(x))-q)
            wt=1. if W is None or near<=2*W else W/(near-W)
            ans+=q*wt*(cur+prev)/2
            width+=q*wt
        prev=cur
    a2,a4,z2,z4,rr,tt=deriv(R)
    ha=R*h**4*a4/180+h**3*a2/12
    hz=R*h**4*z4/180+h**3*z2/12
    eq=R*hz/2+ha
    er=h*h*rr/8;et=q*q*tt/8
    raw=max(ans)/np.cos(pi/nph)
    upper=(max(ans)+width*(eq+er+et))/np.cos(pi/nph)
    return [T,R,h,q,nph,raw,a2,a4,z2,z4,rr,tt,eq,er,et,upper,.05*upper]
if __name__=='__main__':
    configs=[(32,128,.04,.04),(32,128,.02,.02),(40,152,.025,.025)]
    out='envelope.csv'
    if len(sys.argv)>1 and sys.argv[1]=='long':
        configs=[(56,180,.025,.025),(72,220,.025,.025)]; out='long_envelope.csv'
    if len(sys.argv)>1 and sys.argv[1]=='compact':
        configs=[(72,220,.025,.025,144,6.)]; out='compact_envelope.csv'
    with open(out,'w',newline='') as f:
        w=csv.writer(f);w.writerow('T R dr dt nphase raw A2 A4 Z2 Z4 Kr2 Kt2 quad_err radial_interp time_interp upper amplitude_at_eps05'.split())
        for c in configs:
            a=run(*c);w.writerow(a);f.flush();print(a,flush=True)
