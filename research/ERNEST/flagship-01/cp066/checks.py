"""Independent matrix/occupation evaluation and analytic comparator checks."""
import json
from fractions import Fraction as F
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import roots_legendre
from scipy.integrate import quad

pmax=1.
def analytic_free(m):
    if m==0:return 1/(3*np.pi),0.
    def moments(a):
        d=quad(lambda p:p**3/np.hypot(p,m),a,1,epsabs=2e-13)[0]
        e=quad(lambda p:p**2*np.hypot(p,m),a,1,epsabs=2e-13)[0]
        return d,e
    b=min(m,1)*(1-1e-10)
    def level(a):
        d,e=moments(a)
        return (a*a+m*m)*d/a-2*e
    a=brentq(level,b*1e-10,b,xtol=2e-14)
    d,e=moments(a)
    return 3/(4*np.pi)*d*d/e,a

def nonparametric_free(m,n=4000):
    x,w=roots_legendre(n);p=(1+x)/2;w*=p*p/2
    e=np.hypot(p,m);a=p/e
    cost=e/a
    order=np.argsort(cost)
    d=np.cumsum((w*a)[order]);e=np.cumsum((w*e)[order])
    return float(3/(4*np.pi)*max(d*d/e))

def pauli_scan():
    rows=[]
    for m in [0,.02,.05,.1,.25,.5,1.,2.,5.,10.]:
        z,a=analytic_free(m);zn=nonparametric_free(m)
        assert abs(z-zn)<3e-7 and z<=1/(3*np.pi)+1e-12
        rows.append(dict(m_over_cut=m,coefficient_of_zeta=z,lower_p_filled=a,discrete=zn))
    return rows

sx=np.array([[0,1],[1,0]],complex)
sz=np.diag([1.,-1.])
def check_random():
    rng=np.random.default_rng(66073)
    p,wp=roots_legendre(64);p=(p+1)/2; wp*=p*p/2
    w=np.tile(wp,(2,1));h=np.array([1,-1])[:,None]
    all_rows=[];emax=0.;emax_r=0.;min_sec=1e30;max_supp=0.
    for k in range(260):
        mm=10**rng.uniform(-2,1)
        zeta=10**rng.uniform(-3,3)
        # with cut=1, species=1 for convenience; nonthermal arbitrary
        f=rng.uniform(0,.22,size=(2,len(p)));f[0]+=rng.uniform(.05,.77)
        f=np.clip(f,0,1)
        gg=1.5*np.pi*zeta
        d=lambda b:np.sum(w*f*(h*p-b)/np.hypot(h*p-b,mm))/(2*np.pi**2)
        D0=d(0)
        assert D0>0
        b=brentq(lambda b:b-2*gg*d(b),0.,1.,xtol=2e-14)
        D=d(b)
        W=w*f/(2*np.pi**2); x=h*p-b; ep=np.hypot(x,mm)
        e=np.sum(W*ep)
        pk=np.sum(W*p*h*x/ep)/3
        rho=e+gg*D**2;P=pk-gg*D**2
        rpn=np.sum(W*(ep+x*x/(3*ep)))+b*D/3
        sec=np.sum(W*(ep+x*x/ep))
        assert rho+P>0 and rho+3*P>0 and D<=D0+1e-13
        assert b<=zeta/(2*np.pi)*(1-b**3)+1.e-12
        em=np.max(abs(np.array([rho+P-rpn,rho+3*P-sec])))
        emax=max(emax,em);min_sec=min(min_sec,sec);max_supp=max(max_supp,(D0-D)/D0)
        for ip in [0,19,43,63]:
            for ih,hi in enumerate([1,-1]):
                HH=(hi*p[ip]-b)*sx+mm*sz
                vv,U=np.linalg.eigh(HH);v=U[:,-1]
                occ=np.vdot(v,sx@v).real
                vir=np.vdot(v,hi*sx@v).real*p[ip]
                er=np.vdot(v,(hi*p[ip]*sx+mm*sz)@v).real
                emax_r=max(emax_r,abs(vv[-1]-ep[ih,ip]),abs(occ-x[ih,ip]/ep[ih,ip]),
                    abs(vir-p[ip]*hi*x[ih,ip]/ep[ih,ip]),abs(er-ep[ih,ip]-b*occ))
        if k<6:all_rows.append(dict(m=mm,zeta=zeta,b=b,D=D,Dfree=D0,rho=rho,P=P))
    return dict(cases=260,matrix_max_error=emax_r,stress_identity_max_error=emax,
                min_tested_SEC=min_sec,max_observed_axial_suppression=max_supp,example_rows=all_rows)

def angular_counterexample(m):
    pp=[(1.02,1.10,.10,.10**2/3),(.90,.98,.05,(1+.95+.95**2)/3)]
    B=1.
    # signs fixed by mass-independent p-b; all are h=+ positive dressed modes.
    D=rho_eps=ps=psc=piso=0.
    for a,b,f,t2 in pp:
        fun=lambda p:(p-1)/np.hypot(p-1,m)
        D+=f*quad(lambda p:p*p*fun(p),a,b,epsabs=1e-13)[0]/(2*np.pi**2)
        rho_eps+=f*quad(lambda p:p*p*np.hypot(p-1,m),a,b,epsabs=1e-13)[0]/(2*np.pi**2)
        proj=f*quad(lambda p:p**3*fun(p),a,b,epsabs=1e-13)[0]/(2*np.pi**2)
        ps+=proj*t2;psc+=proj*(1-t2)/2;piso+=proj/3
    assert D>0
    G=B/(3*np.pi*D);g=1.5*np.pi*G;ct=g*D**2
    assert abs(2*g*D-1)<1e-12
    assert rho_eps+ps<0 and rho_eps+piso>0 and rho_eps+psc>0
    return dict(m_over_b=m,zeta=G*1.1**2,eta=G,A0=D,b=B,rho=rho_eps+ct,
                axial_NULL=rho_eps+ps,transverse_NULL=rho_eps+psc,
                isotropized_NULL=rho_eps+piso,spatial_A=0.,J=0.)

def dressed_ratio():
    def ratio(y):return 2*(y**3-1)/(3*(y**4-1))
    def pol(y):return 3*y**4-5*y**3+2
    a,b=F(144,100),F(145,100)
    assert pol(a)<0<pol(b)
    y=brentq(pol,float(a),float(b),xtol=1e-14)
    z=2*np.pi*y*y/(y**3-1)
    assert abs(ratio(y)-.4)<1.e-13
    # Exactly saturating massless upper-shell occupations.
    shell=[]
    for scale in [.05,.2,.5,.7,.9]:
        cut=1.;b=scale; y0=cut/b
        D=(cut**3-b**3)/(6*np.pi**2)
        G=b/(3*np.pi*D);g=1.5*np.pi*G
        rho_k=(cut**4-b**4)/(8*np.pi**2)
        R=g*D*D/rho_k
        assert abs(R-ratio(y0))<1e-13
        shell.append(dict(b_over_cut=b,zeta=G,ratio=R))
    return dict(y40=y,zeta40=z,undressed_floor=6*np.pi/5,exact_massless_shell_controls=shell)
def bounds():
    # root encased with exact rational arithmetic; display is not used as proof.
    def poly(x):return 54*x**4-36*x**3-1
    a,b=F(7169,10000),F(7170,10000)
    while not poly(a)<0<poly(b):
        a-=F(1,10000);b+=F(1,10000)
    assert a>F(1,2)
    root=brentq(lambda c:float(poly(c)),float(a),float(b),xtol=1e-14)
    chi=9*root**3-2
    eta=2*np.pi/chi
    z=eta*(1+2*np.pi/eta)**(2/3)
    return dict(c_interval=[str(a),str(b)],c=float(root),chi=chi,eta_star=eta,
                zeta_sufficient=z,exact_rounded_safe_zeta=float(np.floor(z*1000)/1000),
                interpretation="sufficient nonnegative directional NEC for the zero-flux timelike model, not universal necessity")

if __name__=='__main__':
    print(json.dumps(dict(free=pauli_scan(),iso=check_random(),
        anisotropic=[angular_counterexample(m) for m in [0.,.01,.05,.10]],bounds=bounds(),dressed=dressed_ratio()),indent=2))
