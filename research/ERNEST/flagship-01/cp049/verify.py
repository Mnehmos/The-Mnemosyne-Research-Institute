"""CP049: Python 3.12 NumPy/SciPy; archived CP048 reference."""
import csv,numpy as np
from scipy.optimize import brentq
from cp048_reference import Packet,q

def data(P):
    x=[]; e=[]; prob=[]
    for z in (P.mask,~P.mask):
        c=np.abs(P.c[z]); w=P.w[z]; N=P.N[z]; E=P.E[z]
        prob.append(np.dot(w,c*c))
        x.append(np.dot(w,c*N)/np.sqrt(prob[-1]))
        e.append(np.dot(w,c*N*E)/np.dot(w,c*N))
    return np.array(x),np.array(e),np.array(prob)
def cos_thresholds(t,e,m):
    L=-(e[0]+e[1]*t*t)/((e[0]+e[1])*t)
    U=-((4*e[0]-m)+(4*e[1]-m)*t*t)/((4*(e[0]+e[1])-2*m)*t)
    return L,U
def center(P,z,phi):
    F=np.where(P.mask,1.0,-z*np.exp(1j*phi))
    c=P.c*F
    c/=np.sqrt(np.dot(P.w,abs(c)**2))
    X=np.dot(P.w*P.N,c);Y=np.dot(P.w*P.N*P.E,c)
    rho=np.real(X.conj()*Y)/(2*np.pi)
    return rho,(4*rho-P.m*abs(X)**2/(2*np.pi))/3
def windowed(Pord,T,off=False):
    p,w=q(.22,.85,Pord); r,v=q(1.03,1.7,Pord); x,z=q(0,1,Pord)
    p=p[:,None,None];r=r[None,:,None];x=x[None,None,:]
    E=np.sqrt(1+p*p);F=np.sqrt(1+r*r)
    q0=r-p; q1=r+p
    k=q0+(q1-q0)*x
    ab=((p*p+r*r-k*k)/(2*p*r))*p*r/((E+1)*(F+1))
    W=w[:,None,None]*v[None,:,None]*z[None,None,:]*(q1-q0)*k
    W*= (1-ab)*np.exp(-((k-.55)/.3)**2)
    if off: freq=np.full_like(k,np.hypot(1,1.055)-np.hypot(1,.80))
    else: freq=k
    delta=F-E
    add=np.exp(-.5*T*T*(delta-freq)**2)+np.exp(-.5*T*T*(delta+freq)**2)
    return np.sum(W*add)/(2*np.sum(W))
def amp(p,r,m=1):
    """Collinear massless scalar scattering. Compare covariant and Hamiltonian propagators."""
    E,F=np.hypot(m,p),np.hypot(m,r)
    K,L=(r-p+F-E)/2,(r-p-F+E)/2
    assert K>0 and L>0
    b=np.diag([1.,-1.]); a=np.array([[0.,1.],[1.,0.]])
    I=np.eye(2); gm=b@a
    u=lambda P,W:np.sqrt(W+m)*np.array([1.,P/(W+m)])
    ui,uf=u(p,E),u(r,F)
    inv=lambda w,j: np.linalg.inv(w*I-j*a-m*b)
    h=uf@b@(inv(E+K,p+K)+inv(E-L,p+L))@b@ui
    slash=lambda w,j:w*b-j*gm
    cv=uf@b@((slash(E+K,p+K)+m*I)/((E+K)**2-(p+K)**2-m*m)
             +(slash(E-L,p+L)+m*I)/((E-L)**2-(p+L)**2-m*m))@ui
    cons=[E+K-F-L,p+K-r+L]
    return K,L,h,cv,max(map(abs,cons))

def run():
    with open("results.csv","w",newline="") as dst:
        wr=csv.writer(dst);wr.writerow(["test","params","values..."])
        def rec(k,p,v):wr.writerow([k,":".join(map(str,p)),*map(lambda x:f"{x:.16g}",v)])
        P=Packet();x,e,pro=data(P);t=x[1]/x[0]*np.sqrt(pro[1]/pro[0])
        tN=(4*e[0]-P.m)/(4*e[1]-P.m);tE=e[0]/e[1]
        prob=lambda t:t*t/(t*t+(x[1]/x[0])**2)
        L,U=cos_thresholds(t,e,P.m)
        dev=np.arccos(-U)
        rec("fixed_envelope_thresholds",[],[*x,*e,tN,tE,t,prob(tN),prob(tE),pro[1],dev,np.arcsin(np.sqrt(prob(tN)))])
        rng=np.random.default_rng(4901)
        for _ in range(3000):
            p=rng.uniform(.005,.35);phi=rng.uniform(0,2*np.pi)
            z=np.sqrt((p/(1-p))/(pro[1]/pro[0]))
            rho,K=center(P,z,phi)
            L,U=cos_thresholds(x[1]/x[0]*np.sqrt(p/(1-p)),e,P.m)
            assert (L<np.cos(phi)<U)==(rho>0 and K<0)
        for N in (64,100,160):
            P=Packet(N)
            tc=brentq(lambda s: sum(P.center(s)[:2]),.05,.8,xtol=1e-14)
            r=.1
            tr=brentq(lambda s: sum(P.stress(s,r)[:2])+2*abs(P.stress(s,r)[2]),.02,.7,xtol=1e-14)
            rec("free_dispersion_half_windows",[N],[tc,tr])
        gap=(1.03-.85)-(np.hypot(1,1.03)-np.hypot(1,.85))
        for T in (4,8,16,32,64,120):
            a=windowed(100,T);b=windowed(128,T);off=windowed(128,T,True)
            bound=np.exp(-T*T*gap*gap/2)
            assert b<=bound and abs(a-b)<2e-9*max(b,1e-30)
            rec("on_shell_finite_window_vs_off_shell",[T],[gap,a,b,bound,off])
        for p,r in ((.4,1.25),(.65,1.4),(.84,1.04),(.23,1.69)):
            K,L,a,b,d=amp(p,r)
            assert abs(a-b)<2e-12 and d<2e-14
            rec("second_order_scalar_scattering",[p,r],[K,L,a,b,d])
if __name__=="__main__":run()
