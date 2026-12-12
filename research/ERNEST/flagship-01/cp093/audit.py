import itertools,json,numpy as np
from scipy.integrate import quad,solve_ivp
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss
V=lambda f,w:f*f*(3-2*f)+w*f*f*(1-f)**2
def constraint(R,W,gam,barrier,tol):
    def f(z):
        return 1-10*z**3+15*z**4-6*z**5,-30*z*z*(1-z)**2/W
    def rhs(z,y):
        r=R+W*z;phi,dr=f(z); h=y[0]
        return W/r*(1-h)-3*W*r*V(phi,barrier)-gam*W*r*h*dr**2,
    def hit(z,y):return y[0]
    hit.terminal=True;hit.direction=-1
    s=solve_ivp(rhs,[0.,1.],[1-R*R],events=hit,rtol=tol,atol=tol/80,dense_output=True,method='DOP853')
    z=np.linspace(0.,s.t[-1],251);p=s.sol(z)[0];radius=R+W*z
    old=1-R*R
    # Independent integrating-factor evaluation on each substep of wall coordinate.
    # The new local contribution uses the exact quadrature for the linear ODE.
    nn,ww=leggauss(12)
    def prim(z):
        # dCHI/dz=A(z)-B(z)CHI; integral B = log(r)+gam*int r(fz)^2/W.
        cs=(0,0,0,0,900,-3600,5400,-3600,900)
        return np.log(R+W*z)+gam/W*sum(c*(R*z**(i+1)/(i+1)+W*z**(i+2)/(i+2)) for i,c in enumerate(cs))
    errors=[]
    for i in range(1,len(z)):
        a,b=z[i-1],z[i];zz=a+(b-a)*(nn+1)/2
        r=R+W*zz
        v=(1/r-3*r*V(f(zz)[0],barrier))*W
        old=old*np.exp(prim(a)-prim(b))+(b-a)/2*((v*np.exp(prim(zz)-prim(b)))@ww)
        errors.append(abs(old-p[i]))
    # Integrate the analytic profile-independent obstruction over maximal
    # connected high-V segment starting at the false vacuum.
    bound=0.;fs=1.
    if 3*R**2>1:
        fs=brentq(lambda f: 3*R*R*V(f,barrier)-1,0.,1.)
        bound=np.sqrt(gam)*quad(lambda f:np.sqrt(max(0.,3*R*R*V(f,barrier)-1)),fs,1,epsabs=1e-12)[0]
    initial=np.sqrt(1-R*R)
    regular=len(s.t_events[0])==0 and min(p)>0
    assert not (regular and bound>initial+1e-10)
    return dict(R=R,W=W,gamma=gam,barrier=barrier,tol=tol,regular=bool(regular),stop_fraction=float(z[-1]),
                max_2Gm_over_r=float(1-min(p)),M_final_or_stop=float(radius[-1]*(1-p[-1])/2),
                initial_slope=float(initial),bound=float(bound),phi_star=float(fs),
                necessary_gate_fails=bool(bound>=initial),independent_residual=float(max(errors)))
def domain():
    out=[]
    t=np.linspace(0,14.,1001)
    eta=np.arctan(np.sinh(t))
    for R in (.1,.4,.6,.8,.92,.98,.995,.9999,1.):
        chi=np.arcsin(R)
        margin=np.pi/2-chi
        ts=np.arcsinh(np.tan(chi)) if R<1 else np.inf
        # Inventory: throughout the untouched domain the maximum eta+chi_event
        # is the original boundary angle; max radius shrinks under the incoming light front.
        inside=eta<=chi
        chie=chi-eta[inside]
        frac=eta[inside]+chie
        rr=R-np.sqrt(1-R*R)*np.sinh(t[inside])
        assert max(frac)<=np.pi/2+1e-14 and max(rr)<=R+1e-12
        if R<1:assert abs(np.cos(chi)-np.sqrt(1-R*R))<1e-14
        out.append(dict(R=R,max_Hr=float(max(rr)),conformal_gap=float(margin),central_influence_time=float(ts) if np.isfinite(ts) else None,
                        min_margin=float(min(np.pi/2-frac))))
    return out
def hybrid():
    # Symbolic form tested by two C1 profiles on a flat-radius ray comparator;
    # no geometry sourced from these test function profiles.
    rows=[]
    for D,L,R,power in itertools.product([.1,.5],[.02,.2,1.],[.8,1.],[1,2,4]):
        rho=lambda t:R+.15*t
        lhs=quad(lambda t:rho(t)*(D*power/L*(t/L)**(power-1))**2,0,L)[0]
        rhs=D*D/quad(lambda t:1/rho(t),0,L)[0]
        assert lhs+1e-12>=rhs
        rows.append(dict(Delta=D,L=L,R=R,power=power,lhs=lhs,rhs=rhs,ratio=lhs/rhs))
    return rows
if __name__=='__main__':
    p=list(itertools.product([.4,.6,.8,.92,.98,.995,.999],[.01,.03,.07,.15,.3],[.001,.03,.12,.3],[4.,12.]))
    rows=[constraint(*t,3e-10) for t in p]
    assert max(x['independent_residual'] for x in rows)<2e-8
    loose=[x for x in rows if x['necessary_gate_fails']]
    assert len(loose)>0 and all(not x['regular'] for x in loose)
    checks=[constraint(*t,3e-13) for t in [( .8,.07,.03,4),(.98,.01,.12,12),(.999,.01,.3,12),(.92,.03,.12,4)]]
    print(json.dumps(dict(slices=rows,convergence=checks,domain=domain(),wall_integral=hybrid()),indent=2))
