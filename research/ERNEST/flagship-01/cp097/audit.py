import itertools,json,numpy as np
from scipy.special import roots_legendre,jv
from scipy.integrate import quad
def form(q):
    ret=np.ones_like(q,dtype=complex)
    good=abs(q)>1e-3
    x=q[good];ret[good]=3*(np.sin(x)-x*np.cos(x))/x**3
    x=q[~good];ret[~good]=1-x*x/10+x**4/280
    return ret
def bessel(n,k,e,a=1,N=64):
    z,w=roots_legendre(N)
    y=(z+1)/2
    B=k*a*e*y[:,None]*z[None,:]
    rho=np.hypot(n*e,B)
    d=np.arctan2(B,n*e);J=jv(n,rho)
    X=J-e/2*(np.exp(1j*d)*jv(n+1,rho)+np.exp(-1j*d)*jv(n-1,rho))
    return np.sum((3/4*y[:,None]**2*w[:,None]*w[None,:])*np.exp(1j*(n*d-k*a*y[:,None]*z[None,:]))*X)
def contour(n,k,e,v,a=1,N=1024,press=False,sigma=None):
    Q=e*np.sqrt(1+(k*a/n)**2)
    if sigma is None:
        sigma=np.arccosh(1/Q)*.88
    x=2*np.pi*np.arange(N)/N+1j*sigma
    R=a*(1-e*np.cos(x))
    W=form(k*R)
    if press:
        y,wt=roots_legendre(44);y=(y+1)/2
        # Leading pressure trace correction evaluated on the Newtonian flow.
        press_factor=1-3*v*v*a*a*(1-e*e)/(2*R[:,None]**2)*(1-y[None,:]**2)
        W=(np.sinc((k*R[:,None]*y[None,:])/np.pi)*press_factor)@(1.5*wt*y*y)
    return np.mean(R/a*np.exp(1j*n*(x-e*np.sin(x)))*W)
def calc_bound(e,v,z,press=False):
    Q=e*np.sqrt(1+v*v)
    B=np.arccosh(1/Q)*(0.88 if press else 1.)
    g=B-Q*np.sinh(B)
    factor=1+e*np.cosh(B)
    if press:factor*=1+3*v*v*(1-e*e)/(2*(1-e*np.cosh(B))**2)
    n=int(np.floor(z))+1;x=np.exp(-2*g)
    S=x**n*(n*n/(1-x)+2*n*x/(1-x)**2+x*(1+x)/(1-x)**3)
    return g,4*np.pi*v*factor**2*S/3
def fluid(e,v):
    th=np.linspace(0.,2*np.pi,128)
    d=1-e*np.cos(th);r=d;u=v*e*np.sin(th)/d;C=v*v*(1-e*e)
    a_num=v*v*e*(np.cos(th)-e)/d**3
    eq=-v*v/r**2+C/r**3
    energy=3/10*(u*u+C/r**2-2*v*v/r)
    dlogrho=-3*u/r;dlogp=-5*u/r
    return dict(e=e,v=v,accel_error=float(max(abs(eq-a_num))),
                energy_residual=float(max(abs(energy+3*v*v/10))),
                entropy_residual=float(max(abs(dlogp-5*dlogrho/3))),
                surface_velocity=float(max(abs(u))),
                sound_speed_squared_peak=5*C/(6*(1-e)**2))
def spectrum(e,v,z,N):
    w=[]
    start=int(z)+1
    for n in range(start,start+N):
        k=v*np.sqrt(n*n-z*z)
        c=contour(n,k,e,v)
        b=bessel(n,k,e)
        p=contour(n,k,e,v,press=True)
        bound=np.exp(-n*calc_bound(e,v,z)[0])*(1+e/np.sqrt(e*e*(1+v*v)))
        assert abs(c-b)<2e-13 and abs(c)<=bound*(1+1e-11)
        w.append((n,abs(c),abs(p),abs(c-b),abs(c-contour(n,k,e,v,N=1500)),bound))
    n,c,p,err,qerr,bd=np.array(w).T
    F=4*np.pi*v/3*n*np.sqrt(n*n-z*z)
    end=max(int(n[-1]),300) if e>.75 else int(n[-1])
    rest=np.arange(int(n[-1])+1,end+1)
    f2=4*np.pi*v/3*rest*np.sqrt(rest*rest-z*z)
    y2=[contour(i,v*np.sqrt(i*i-z*z),e,v,N=720) for i in rest]
    p2=[contour(i,v*np.sqrt(i*i-z*z),e,v,N=720,press=True) for i in rest]
    g,bnd=calc_bound(e,v,z);g2,tail=calc_bound(e,v,end)
    _,ptail=calc_bound(e,v,end,press=True)
    return dict(e=e,v=v,m_over_omega=z,decay=g,flux_fraction_sum=float(F@(c*c)+f2@np.abs(y2)**2),
      pressure_only_correction_fraction_sum=float(F@(p*p)+f2@np.abs(p2)**2),proved_upper_estimate=bnd,truncated_tail_upper_estimate=tail,pressure_tail_upper_estimate=ptail,max_harmonic=end,
      max_bessel_comparison=float(max(err)),max_contour_comparison=float(max(qerr)),harmonics=w)
if __name__=='__main__':
    fl=[fluid(e,v) for e,v in itertools.product([.4,.65,.82],[.04,.08])]
    rows=[spectrum(e,v,z,40) for e,v,z in itertools.product([.4,.65,.82],[.04,.08],[5.4,20.4,50.4,100.4])]
    zc=[abs(contour(n,0.,.65,.08)) for n in range(1,9)]
    assert max(zc)<1e-14
    print(json.dumps(dict(fluid=fl,spectra=rows,mass_conservation_zero_k_harmonics=zc),separators=(',',':')))
