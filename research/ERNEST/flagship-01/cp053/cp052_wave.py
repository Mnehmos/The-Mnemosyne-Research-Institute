"""Spherical first-order Dirac probe of a conserved scalar shell."""
import csv,sys
import numpy as np
from scipy.integrate import cumulative_simpson,simpson
from scipy.special import spherical_jn,roots_legendre
from numpy import pi
def bump(x):
    q=np.abs(x)<1; v=x[q]; den=1-v*v
    b=np.zeros_like(x); d=np.zeros_like(x)
    b[q]=np.exp(1-1/den);d[q]=-2*v/den**2*b[q]
    return b,d
class Wave:
    def __init__(self,W):
        self.W=W
        X,w=roots_legendre(180)
        self.A=(4*pi*(w@bump(X)[1]**2)/W)**(-.5)
    def fields(self,t,r):
        W=self.W; b,d=bump((t+r)/W); c,e=bump((t-r)/W)
        u=(b-c)*self.A/r
        pt=(d-e)*self.A/(r*W)
        pr=((d+e)*self.A/W-u)/r
        return pt,pr
    def metric(self,t,r):
        dt,dr=self.fields(t,r)
        # r starts at a tiny positive cutoff; extrapolate missing O(r^3) mass.
        mass=cumulative_simpson(2*pi*r*r*(dt*dt+dr*dr),x=r,initial=0.)
        mass+=2*pi/3*r[0]**3*(dt[0]**2+dr[0]**2)
        P=.5*(dt*dt+dr*dr)
        q=mass/r**2+4*pi*r*P
        rev=-cumulative_simpson(q[::-1],x=-r[::-1],initial=0.)[::-1]
        return rev-mass[-1]/r[-1],mass/r,mass,dt,dr
    def optic(self,t0,r0,T):
        x,w=roots_legendre(800)
        out=[]
        for wing in [-1,1]:
            d=t0+T if wing==-1 else r0
            lag=(x+1)*d/2
            r=r0-wing*lag
            pt,pr=self.fields(t0-lag,r)
            out.append(-4*pi*d/2*(w@(r*(pt+wing*pr)**2)))
        return out
def modes(r,R,lo,hi):
    pp=np.arange(1,int(hi*R/pi)+1)*pi/R
    p=pp[(pp>lo)&(pp<hi)]; E=np.sqrt(1+p*p)
    n=np.sqrt(2/R); z=r[:,None]*p
    U=n*np.sin(z); Ur=n*p*np.cos(z)
    V=-n*z*spherical_jn(1,z)
    Vr=-n*p*(spherical_jn(1,z)+z*spherical_jn(1,z,derivative=True))
    up=np.sqrt((E+1)/(2*E)); down=p/(E+1)*up
    c=bump((2*p-lo-hi)/(hi-lo))[0];c=c/np.linalg.norm(c)
    return E,c,U*up,V*down,Ur*up,Vr*down
def radial(W,T,R,dr,dt,offset):
    wv=Wave(W)
    # Simpson quadrature with a negligible central omission, avoiding point divisions by zero.
    r=np.linspace(1e-5,R,2*int(np.ceil(R/(2*dr)))+1)
    wr=np.ones_like(r); wr[1:-1:2]=4; wr[2:-1:2]=2; wr*=((r[1]-r[0])/3)
    assert T+W<R
    L,l,g,h,gp,hp=modes(r,R,.22,.85)
    H,c,j,k,jp,kp=modes(r,R,1.03,1.7)
    # With spinor radial components (g,h), the symmetrized kinetic matrix uses
    # 1/2[(-j h'+k g')+(-k' g+j' h)]. The factor A multiplies the full H0.
    JT,KT,JPT,KPT=[(x.T*wr).copy() for x in (j,k,jp,kp)]
    def calc(t,A,B):
        z=l*np.exp(-1j*L*(t-offset))
        G=g@z;HH=h@z;Gp=gp@z;Hp=hp@z
        AG=A*G;AH=A*HH;F=A-B
        out=.5*(JT@(-F*Hp)+KT@(F*Gp)-KPT@(F*G)+JPT@(F*HH))+JT@(AG-AH/r)+KT@(-AH-AG/r)
        stress=.5*(JT@(A*(g@(L*z)))+KT@(A*(h@(L*z)))+H*(JT@AG+KT@AH))
        stress-=.5*(JT@(-B*Hp)+KT@(B*Gp)-KPT@(B*G)+JPT@(B*HH))
        return out, float(np.max(abs(out-stress)))
    ts=np.linspace(-T,T,2*int(np.ceil(T/dt))+1)
    op=[]; cap=[]; defects=[]; Eerr=[]; werr=[]; lapse_tail=[]
    for t in ts:
        A,B,M,pt,pr=wv.metric(t,r)
        amp,ce=calc(t,A,B)
        # Only use constant-lapse as independent off-diagonal control; never subtract a physical profile.
        op.append(np.exp(1j*H*(t-offset))*amp)
        cap.append((np.max(abs(A)),np.max(B)))
        defects.append(ce)
        Eerr.append(abs(M[-1]-1))
        if len(op)%43==1:
            M1=wv.metric(t+.0003,r)[2]
            M0=wv.metric(t-.0003,r)[2]
            werr.append(np.max(abs((M1-M0)/.0006-4*pi*r*r*pt*pr)))
    op=np.array(op); cap=np.array(cap); K=cap.max()
    born=-1j*simpson(op,x=ts,axis=0); z=c@born
    int_action=simpson(np.linalg.norm(op,axis=1),x=ts)
    tail=np.linalg.norm(op[0])+np.linalg.norm(op[-1])
    assert np.linalg.norm(born)<=int_action+1e-8
    const=np.linalg.norm(calc(0,np.ones_like(r),np.zeros_like(r))[0])
    assert const<1e-8
    raw=[*np.max(cap,axis=0),max(Eerr),max(werr),max(defects),const,float(z.real),float(z.imag),np.linalg.norm(born),int_action,tail,
         abs(z)*.05/K,(np.linalg.norm(born)*.05/K)**2,.250635*K/abs(z)]
    return [W,T,R,dr,dt,offset,*raw,*[x for t0,r0 in [(0,.1),(1,.1),(2,.3)] for x in wv.optic(t0,r0,T)]]
HEADER='W T R dr dt offset max_lapse max_a Eerr Herr stress_agree const_lapse envelope_Re envelope_Im high_norm action_bound endpoints envelope_abs_eps05 high_probability_eps05 eps_linear_point25 optical_in_0 optical_out_0 optical_in_1 optical_out_1 optical_in_2 optical_out_2'.split()
if __name__=='__main__':
    refine=len(sys.argv)>1
    cfg=[(W,16,72,.040,.040,o) for W in [1.,2.,4.] for o in [-2.,0.,2.]]
    if refine:
        with open('scan.csv') as f: d=list(csv.DictReader(f))
        x=max(d,key=lambda x:float(x['envelope_abs_eps05']))
        cfg=[(W,T,R,dr,dt,o) for W,o in [(1.,0.),(2.,0.),(4.,0.),(float(x['W']),float(x['offset']))] for T,R,dr,dt in [(18,76,.025,.025),(24,100,.020,.020),(32,128,.0125,.0125)]]
        cfg=list(dict.fromkeys(cfg))
    with open('refine.csv' if refine else 'scan.csv','w',newline='') as f:
        c=csv.writer(f); c.writerow(HEADER)
        for p in cfg:
            a=radial(*p); c.writerow(a);f.flush()
            print(*[float(z) for z in a],flush=True)
