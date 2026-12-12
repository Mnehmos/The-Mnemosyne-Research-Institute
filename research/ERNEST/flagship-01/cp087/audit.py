import json,math
import numpy as np
from scipy.integrate import quad

ETA=np.diag([-1.,1.,1.,1.]); eps=.10

def g_comp(f,g,H):
    X=g@ETA@g;D=np.trace(ETA@H)
    return -2*f*H+4*np.outer(g,g)+ETA*(2*f*D-X)

def independent(f,g,H):
    w=g/f; dw=H/f-np.outer(w,w)
    eye=np.eye(4); ch=np.zeros((4,4,4)); d=np.zeros((4,4,4,4))
    for A,B,C in np.ndindex(ch.shape):
        ch[A,B,C]=eye[A,B]*w[C]+eye[A,C]*w[B]-ETA[B,C]*(ETA@w)[A]
        for i in range(4):
            d[i,A,B,C]=eye[A,B]*dw[i,C]+eye[A,C]*dw[i,B]-ETA[B,C]*(ETA@dw[i])[A]
    R=np.zeros((4,4))
    for u,v in np.ndindex(R.shape):
        R[u,v]=sum(d[p,p,u,v]-d[v,p,u,p] for p in range(4))
        R[u,v]+=sum(ch[p,p,q]*ch[q,u,v]-ch[p,v,q]*ch[q,u,p]
                    for p,q in np.ndindex(4,4))
    return f*f*(R-ETA*np.trace(ETA@R)/2),np.trace(ETA@R)/(f*f)

def coord_jet(t,r):
    # Regular outgoing/incoming harmonic radial wave. Exp(-s²) is rapidly
    # decreasing, and the odd radial numerator removes the center singularity.
    u=t-r;v=t+r
    f=lambda x:np.exp(-x*x)
    d=lambda x:-2*x*f(x)
    dd=lambda x:(4*x*x-2)*f(x)
    q=f(u)-f(v);qu=d(u);qv=-d(v);quu=dd(u);qvv=-dd(v)
    P=1+eps*q/r
    U=eps*(qu/r+q/(2*r*r));V=eps*(qv/r-q/(2*r*r))
    UU=eps*(quu/r+qu/(r*r)+q/(2*r**3))
    UV=eps*((qv-qu)/(2*r*r)-q/(2*r**3))
    VV=eps*(qvv/r-qv/(r*r)+q/(2*r**3))
    gt,gr=U+V,-U+V
    Htt=UU+2*UV+VV; Hrr=UU-2*UV+VV; Htr=-UU+VV
    return P,np.array([gt,0.,0.,gr]),np.array([[Htt,0.,0.,Htr],[0.,gr/r,0.,0.],[0.,0.,gr/r,0.],[Htr,0.,0.,Hrr]])

def values(r,u=0):
    t=r+u;f,g,H=coord_jet(t,r); Guu=np.array([1.,0.,0.,-1.])/2; Gvv=np.array([1.,0.,0.,1.])/2
    x=g_comp(f,g,H)/f**2
    y,R=independent(f,g,H)
    assert np.max(abs(y-x*f*f))<1e-11 and abs(R)<1e-12
    guu=float(Guu@x@Guu); guv=float(Guu@x@Gvv)
    # With R=0, H3_uu=R_u^a R_au = -4 Ω^(-2) R_uu R_uv for spherical null coordinates.
    anom=-4*guu*guv/f**2
    J=lambda n,s:math.factorial(n)*s**(-n-1)
    N=np.sqrt(2**7/(4*np.pi*math.factorial(6)))
    S=1+1j*u;P=1+1j*(u+2*r)
    A=J(2,S)-J(2,P)
    F=N*(-1j*J(3,S)/r+A/(2*r**2))
    DuF=N*(-J(4,S)/r-1j*J(3,S)/r**2+A/(2*r**3))
    M=np.real(F.conjugate()*1j*DuF)/np.pi
    return dict(r=r,u=u,Guu=guu,Tuu_two_spin_free=float(M),H3uu=anom,rGuu=r*guu,r2Tuu=float(r*r*M),
                derivative_trace=R)

def energy():
    out=[]
    for t in [0.,.65,1.7,4.]:
        def integ(r,mode):
            f,g,H=coord_jet(t,r)
            if mode==0:return (g_comp(f,g,H)[0,0])*r*r*4*np.pi
            return 3*(g[0]**2+g[3]**2)*r*r*4*np.pi
        E0=quad(lambda r:integ(r,0),.0001,t+15,epsabs=1e-10)[0]
        E1=quad(lambda r:integ(r,1),.0001,t+15,epsabs=1e-10)[0]
        out.append([t,E0,E1,abs(E0-E1)])
    assert max(x[-1] for x in out)<2e-11
    return out

def angle_measure():
    rng=np.random.default_rng(8701)
    k=rng.uniform(1,2,1_500_000);j=rng.uniform(1,2,1_500_000)
    c=rng.uniform(-1,1,1_500_000)
    s=2*k*j*(1-c);t=2*k*j*(1+c)
    o=[]
    for d in [1.,.3,.1,.03,.01,.003]:
        analytic=d*np.log(2.)**2/4
        P=float(np.mean(s<d));Q=float(np.mean(t<d))
        sigma=np.sqrt(analytic*(1-analytic)/len(k))
        assert max(abs(P-analytic),abs(Q-analytic))<5*sigma
        o.append([d,analytic,P,Q])
    return o

def main():
    rng=np.random.default_rng(8700);x=[];scalar=[]
    for i in range(128):
        f=rng.uniform(.7,2.)
        g=rng.normal(size=4)
        h=rng.normal(size=(4,4));h=(h+h.T)/2
        y,R=independent(f,g,h)
        x.append([float(np.max(abs(y-g_comp(f,g,h)))),abs(R+6*np.trace(ETA@h)/f**3)])
        # Improved on-shell scalar stress for chi=Omega on a trace-free jet:
        h[0,0]=np.sum(np.diag(h)[1:])
        D2=2*(f*h+np.outer(g,g))
        T=np.outer(g,g)-ETA*(g@ETA@g)/2+(ETA*np.trace(ETA@D2)-D2)/6
        scalar.append(float(np.max(abs(6*T-g_comp(f,g,h)))))
    out=dict(improved_scalar_control_max=max(scalar),max_matrix_errors=np.max(x,axis=0).tolist(),null_infinity=[values(r,u) for u in [0.,.2] for r in [10.,30.,100.,300.,1000.,3000.,10000.]],energy=energy(),measure=angle_measure())
    assert max(out['max_matrix_errors'])<1e-12 and max(scalar)<1e-12
    z=out['null_infinity'][6]
    assert abs(z['rGuu']-.4)<1e-5 and abs(z['r2Tuu']-6.4/np.pi**2)<1e-5
    return out
if __name__=='__main__':print(json.dumps(main(),indent=2))
