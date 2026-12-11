"""Run with OPENBLAS_NUM_THREADS=1 python verify.py (Python 3.12, NumPy, SciPy)."""
import csv, numpy as np
from scipy.special import roots_legendre,spherical_jn
PREF=1/(2*np.pi)

def q(lo,hi,n):
    a,b=roots_legendre(n)
    return (lo+hi)/2+(hi-lo)*a/2,(hi-lo)*b/2

def bump(p,lo,hi):
    x=(2*p-hi-lo)/(hi-lo)
    return np.exp(1-1/(1-x*x))

class Packet:
    def __init__(self,n=100,m=1,ratio=.125):
        self.m=m
        self.bands=[(.22,.85),(1.03,1.7)]
        p0,w0=q(*self.bands[0],n);p1,w1=q(*self.bands[1],n)
        self.p=p=np.r_[p0,p1]; self.w=w=np.r_[w0,w1]
        self.E=E=np.sqrt(p*p+m*m)
        self.N=N=np.sqrt(2/np.pi)*p*np.sqrt((E+m)/(2*E))
        self.mask=np.arange(len(p))<n
        coeff=np.r_[bump(p0,*self.bands[0]),bump(p1,*self.bands[1])]
        test=(E-ratio*m)*w*N
        b=-np.dot(test[:n],coeff[:n])/np.dot(test[n:],coeff[n:])
        coeff[n:]*=b
        self.c=coeff/np.sqrt(np.dot(w,coeff**2))
    def center(self,t,mask=None):
        a=self.w*self.c*self.N*np.exp(-1j*self.E*t)
        if mask is not None:a=a*mask
        x=np.sum(a);y=np.sum(self.E*a)
        rho=PREF*np.real(x.conj()*y)
        pr=(rho-PREF*self.m*abs(x)**2)/3
        return np.array([rho,pr,0.,pr])
    def stress(self,t,r,mask=None):
        t,r=np.broadcast_arrays(t,r)
        if r.ndim==0 and r==0:return self.center(t,mask)
        p,E,m=self.p,self.E,self.m
        A=self.c*self.w*self.N*np.exp(-1j*t[...,None]*E)
        if mask is not None:A=A*mask
        z=r[...,None]*p
        # U=g/r, V=h/r are the regular physical radial components.
        gu=spherical_jn(0,z);gv=-p*spherical_jn(1,z)/(E+m)
        u=np.sum(A*gu,axis=-1);v=np.sum(A*gv,axis=-1)
        ut=np.sum(-1j*E*A*gu,axis=-1); vt=np.sum(-1j*E*A*gv,axis=-1)
        ur=np.sum(-p*A*spherical_jn(1,z),axis=-1)
        vr=np.sum(-p*p*A*spherical_jn(1,z,derivative=True)/(E+m),axis=-1)
        rho=-PREF*np.imag(u.conj()*ut+v.conj()*vt)
        pr=PREF*np.real(v.conj()*ur-u.conj()*vr)
        # Tangential formula independently follows from angular derivatives
        # and on-shell trace; here implement trace for conservation testing.
        jo=.5*PREF*(np.real(u.conj()*vt-v.conj()*ut)+np.imag(u.conj()*ur+v.conj()*vr))
        po=.5*(rho-pr-m*PREF*(abs(u)**2-abs(v)**2))
        return np.array([rho,pr,jo,po])
    def totals(self,t,R,n):
        r,w=q(0,R,n)
        z=r[:,None]*self.p
        a=self.w*self.c*self.N*np.exp(-1j*t*self.E)
        u=spherical_jn(0,z)@a
        v=spherical_jn(1,z)@(-self.p*a/(self.E+self.m))
        dens=4*np.pi*self.stress(t,r)[0]*r*r
        return np.dot(w*r*r*4*np.pi*PREF,abs(u)**2+abs(v)**2),np.dot(w,dens)

def ray(P,v,ui,uf,n):
    u,w=q(ui,uf,n); r=(v-u)/2; t=(v+u)/2
    rho,pr,flux,_=P.stress(t,r); npull=(rho+pr+2*flux)/4
    return -8*np.pi*np.dot(w,r*npull)

def run():
    with open("results.csv","w",newline="") as dst:
        w=csv.writer(dst);w.writerow(["test","parameters","values..."])
        def rec(k,p,v):w.writerow([k,":".join(map(str,p)),*map(lambda x:f"{x:.15g}",v)])
        P=Packet(); density,pressure,*_=P.center(0)
        assert density>0 and density+pressure<0
        for t in (0,.2,.9):
            a=P.center(t); b=P.stress(t,.0005)
            assert np.max(abs((a-b)[[0,1,3]]))<1e-8 and abs(b[2]-2*P.stress(t,.00025)[2])<1e-10
            rec("center_exact_and_r_small",[t],[*a,*b])
        for r in (.04,.1,.2,.3,.6,1.):
            a=P.stress(0,r); b=P.stress(0,r,P.mask)+P.stress(0,r,~P.mask)
            rec("coherent_and_dephased",[r],[*a,*b])
            if r<=.2: assert a[0]>0 and a[0]+a[1]+2*abs(a[2])<0 and b[0]+b[1]>0
        for t,r in ((0,.1),(.3,.2),(.7,.5),(1.,1.)):
            h=1e-5
            a=P.stress(t,r)
            dt=(P.stress(t+h,r)-P.stress(t-h,r))/(2*h)
            dr=(P.stress(t,r+h)-P.stress(t,r-h))/(2*h)
            res=[dt[0]+dr[2]+2*a[2]/r,dt[2]+dr[1]+2*(a[1]-a[3])/r,
                 a[3]-PREF*np.real(np.sum(P.w*P.c*P.N*np.exp(-1j*t*P.E)*spherical_jn(0,P.p*r)).conjugate()*np.sum(-P.w*P.c*P.N*np.exp(-1j*t*P.E)*P.p*spherical_jn(1,P.p*r)/(P.E+P.m)))*(-1/r)]
            rec("Ward_and_independent_angular",[t,r],res)
            assert max(map(abs,res))<1e-8
        exact=2*np.dot(P.w,P.c**2*P.E)
        for t in (0,.7):
            for R in (60,110,180):
                number,energy=P.totals(t,R,680)
                rec("spatial_number_energy",[t,R],[number,energy,exact])
                if R==180: assert max(abs(number-2),abs(energy-exact))<2e-7
        for v in (.12,.3,.55):
            for ui in (-6,-2,-.3):
                x=ray(P,v,ui,v,100); y=ray(Packet(150),v,ui,v,160)
                rec("flat_ingoing_optical_coefficient",[v,ui],[x,y])
                assert abs(x-y)<2e-11
        for m in (0.,.25,1.,2.):
            px,wx=q(0,1.7,180); E=np.hypot(px,m); N2=(2/np.pi)*px**2*(E+m)/(2*E)
            a,b,c=[np.dot(wx,N2*E**i) for i in range(3)]
            bound=-(PREF*m/3)*(a-b*b/c)
            for ratio in (0,.05,.125,.25):
                Z=ratio*m
                X2=(a*c-b*b)/(c-2*b*Z+a*Z*Z)
                got=PREF*(4*Z-m)*X2/3
                assert got>=bound-1e-16
                rec("sharp_center_cutoff",[m,ratio],[bound,got,PREF*Z*X2])
        for lam in (.025,.05,.1,50,200,800):
            p,wp=q(0,lam,240); E=np.sqrt(1+p*p)
            v=np.sqrt(wp*(2/np.pi)*p*p*(E+1)/(2*E)); ew=E*v
            opt=v-ew*np.dot(v,ew)/np.dot(ew,ew)
            opt/=np.linalg.norm(opt)
            X=np.dot(v,opt);Y=np.dot(ew,opt)
            val=PREF*(4*X*Y-X*X)/3
            pred=-(lam**7/(525*np.pi**2) if lam<1 else lam**3/(288*np.pi**2))
            rec("sharp_optimizer_and_asymptotes",[lam],[np.linalg.norm(opt),Y,val,pred,val/pred])
            if lam in (.025,800): assert abs(val/pred-1)<.02
if __name__=="__main__":run()
