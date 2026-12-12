"""Direct continuum quadrature cross-check of alias/kernel and tail controls."""
import csv,sys
import numpy as np
from scipy.special import roots_legendre
from scipy.integrate import simpson
from cp052_wave import bump,modes
from finite_box import cum
from bridge import bridge,interval_pack,G,H
pi=np.pi
def cont(r,lo,hi,N):
    q,w=roots_legendre(N)
    p=(q+1)*(hi-lo)/2+lo; w=w*(hi-lo)/2
    b=bump(q)[0]; c=np.sqrt(2/pi)*w*b/np.sqrt(w@b**2)
    E=np.hypot(1,p); u=np.sqrt((E+1)/(2*E));d=p/(E+1)*u
    z=r[:,None]*p
    sn=np.sin(z);co=np.cos(z);si=np.sinc(z/pi)
    ds=np.divide(co-si,z,out=np.zeros_like(z),where=z!=0)
    return E,c,sn*u,(co-si)*d,co*(u*p),(-sn-ds)*(d*p)
def four(t,Q,sgn=1):
    E,c,g,h,gp,hp=Q
    a=c*np.exp(-1j*sgn*E*t)
    return g@a,h@a,gp@a,hp@a,g@(E*a),h@(E*a)
def kk(r,lo,hi,t):
    g,h,gp,hp,ge,he=four(t,lo)
    j,k,jp,kp,je,ke=four(t,hi,-1)
    a=.5*(j*ge+k*he+je*g+ke*h)
    b=.5*(j*hp-k*gp+kp*g-jp*h)
    z=np.divide(b-a,r,out=np.zeros_like(a),where=r>0)
    return -1j*(r/2*cum(z[::-1],r[1])[::-1]-cum(a,r[1]))
def checks(R,N,h):
    r=np.linspace(0,R,2*int(np.ceil(R/(2*h)))+1)
    r2=np.linspace(0,2*R,4*int(np.ceil(R/(2*h)))+1)
    lowB=modes(r,R,*G);hiB=modes(r,R,*H)
    low=cont(r2,*G,N);hi=cont(r2,*H,N)
    a=[]; mx=0.
    for t in [0.,1.,6.,12.,32.,72.,100.,128.]:
        bs=kk(r,lowB,hiB,t)
        rs=kk(r2,low,hi,t)[:len(r)]
        mask=abs(r-t)<=6.1
        d=np.max(abs(bs[mask]-rs[mask])); mx=max(mx,d)
        a.append([R,N,h,t,d,np.max(abs(bs[mask])),np.max(abs(rs[mask]))])
    theoretical=bridge(128,R,6)[4]
    assert mx<theoretical
    return a
def tail_control(N,step):
    rows=[]
    for t in [72.,96.,128.,160.,200.]:
        start=t-6
        r=np.linspace(start,start+550,int(550/step)+1)
        z=[]
        for B,n in [(G,3),(H,2)]:
            g,h,gp,hp,ge,he=four(t,cont(r,*B,N))
            norm=lambda s,k: np.sqrt(simpson(abs(s)**2+abs(k)**2,x=r))
            v=(norm(g,h),norm(ge,he),norm(gp,hp))
            bound=interval_pack(B,t,start,n)
            assert np.all(np.array(v)<=bound)
            z.extend(v)
            z.extend(bound)
        rows.append([N,step,t,*z])
    return rows
if __name__=='__main__':
    with open('continuum_controls.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow('R p_nodes radial_step t max_kernel_difference box_max continuum_max'.split())
        for R in [300,360]:
            for N,h in [(220,.04),(420,.022)]:
                w.writerows(checks(R,N,h));f.flush()
    with open('exterior_controls.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow('p_nodes radial_step t L_norm L_E L_D L_bound L_Ebound L_Dbound H_norm H_E H_D H_bound H_Ebound H_Dbound'.split())
        for N,h in [(240,.05),(440,.035)]:
            w.writerows(tail_control(N,h));f.flush()
