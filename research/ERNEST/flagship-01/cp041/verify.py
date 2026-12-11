"""CP041 finite axial amplitude, continuum and Wilson tests."""
import sys,csv
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from math import pi,hypot,asinh,log,sqrt

def z_of_s(s,m):
    return sqrt(max(0,(s-m)*(s+m)))

def end_int(fun, low, high, m):
    if high<=max(low,m):
        return 0.
    return quad(lambda z:fun(hypot(z,m)),z_of_s(max(low,m),m),z_of_s(high,m),
                epsabs=2e-12,epsrel=2e-12)[0]

def raw(b,mu,m):
    def tent(c):
        return 2*(end_int(lambda s:max(0,b-abs(s-c))**3,c-b,c,m)
                  +end_int(lambda s:max(0,b-abs(s-c))**3,c,c+b,m))
    # Include the edge derivative due to a jump of 3*mu in g second derivative.
    def edge(c):
        return 2*(end_int(lambda s:max(0,b-abs(s-c))**2,c-b,c,m)
                  -end_int(lambda s:max(0,b-abs(s-c))**2,c,c+b,m))
    return tent(mu)+tent(-mu)+1.5*mu*(edge(mu)-edge(-mu))

def rem(b,mu,m):
    return (raw(b,mu,m)-b**4)/(12*pi*pi)

def mat(b,mu,m):
    O=n=0.
    for sig in (-1,1):
        center=-sig*b
        lo=max(m,center-mu)
        hi=center+mu
        for l,h in [(lo,min(center,hi)),(max(lo,center),hi)]:
            def u(s): return max(0,mu-abs(s-center))
            O-=end_int(lambda s:u(s)**2*(mu+2*abs(s-center))/6,l,h,m)/(2*pi*pi)
            n+=end_int(lambda s:u(s)*(mu+abs(s-center))/2,l,h,m)/(2*pi*pi)
    return O,n

def eval_state(b,p,m,phi,mref,Z=1.,species=2):
    EF=hypot(p,m); nt=p**3/(3*pi*pi)
    mu0=EF if nt else 0.
    K=4*Z*phi**2+species*m*m/pi**2*log(mref/(EF+p))
    if nt:
        muc=brentq(lambda u:mat(b,u,m)[1]-nt,0,m+b+mu0+1,xtol=1e-13)
        o0=mat(0,mu0,m)[0]; o1=mat(b,muc,m)[0]
        reocc=o1-o0+nt*(muc-mu0)
        slack=o1-mat(b,mu0,m)[0]+nt*(muc-mu0)
    else:
        muc=mu0; reocc=0.;slack=0.
    vacquad=(m*m/(2*pi*pi))*log(mref/m)*b*b
    direct=2*Z*phi**2*b*b+species*(vacquad+rem(b,0,m)+reocc)
    via=.5*K*b*b+species*(rem(b,mu0,m)+slack)
    Zedge=z_of_s(mu0+b,m)-z_of_s(max(mu0,m),m)
    bound=.5*K*b*b-species*(b**4+3*mu0*b*b*Zedge)/(12*pi*pi)
    assert abs(direct-via)<2e-9*max(1,abs(direct))
    assert direct>=bound-1e-10 and slack>=-1e-11
    if b<=mu0-m:
        assert direct>=.5*K*b*b-1e-11
    return direct,K,bound,muc,slack

def lat(a,r,m,bvals,N):
    k=(np.arange(N)+.5)*2*pi/N-pi
    X=np.sin(k[:,None])/a;Y=np.sin(k[None,:])/a
    pp=X*X+Y*Y
    C0=r*(3-np.cos(k[:,None])-np.cos(k[None,:]))/a
    db=np.array(bvals)
    cb=np.cos(a*db); sb=np.sin(a*db)
    out=np.zeros(len(db)+1)
    for kz in k:
        sn,c=np.sin(kz),np.cos(kz)
        A=sn/a; C=C0-r*c/a
        d2=pp+A*A
        E=np.sqrt(d2+(C+m)**2);F=np.sqrt(d2+(C-m)**2)
        U2=2*(c*c+r*r*sn*sn-sn*sn+C*r*a*c)
        ZZ=(A*c+C*r*sn)**2+C*r*a*c*m*m+c*c*m*m
        out[-1]-=np.sum(U2*(1/E+1/F)-8*ZZ/((E+F)*E*F))
        for j in range(len(db)):
            Aa=A*cb[j]; B=c*sb[j]/a; W=C0-r*c*cb[j]/a; D=r*sn*sb[j]/a
            U=pp+Aa*Aa+B*B+W*W+D*D+m*m
            H=np.sqrt((Aa*B+W*D)**2+(W*m)**2+(B*m)**2)
            e=np.sqrt(np.maximum(U+2*H,0));f=np.sqrt(np.maximum(U-2*H,0))
            out[j]-=2*np.sum((e-E)+(f-F))
    out/=(N*a)**3
    return out[:-1]-.5*out[-1]*db**2,out[-1]

rows=[]
rng=np.random.default_rng(41014)
max_err=0.
for _ in range(250):
    m,p,b=np.exp(rng.uniform(-2.5,1.5,3))
    mu=hypot(m,p)
    massless=raw(b,mu,0)
    e=abs(massless-b**4)
    max_err=max(e,max_err)
    assert e<2e-10*max(1,b**4)
    direct,K,bound,nux,gap=eval_state(b,p,m,2*m/1.2,1.2)
    rows.append(['finite_n',m,p,b,direct,bound,K,nux,gap])
print('250 finite density controls; maximum massless raw-b^4 error:',max_err)

for m,p,phi in [(.65,.8,2*.65/1.2),(.65,2,2*.65/1.2),(1.2,0,2),(.05,1.,2*.05/1.2)]:
    vals=[]
    for b in np.geomspace(.001,8,80):
        z=eval_state(b,p,m,phi,1.2)
        vals.append(z[0]/b**2)
        rows.append(['scan',m,p,b,*z])
    assert min(vals)>0
    print('fixed number scan m,p; min ΔF/b²',m,p,min(vals))

m=.65
for a,N in [(.24,84),(.14,144),(.08,224),(.05,336)]:
    bs=np.array([.35,.60,.65,.75,1.05,1.5])
    val,cur=lat(a,.85,m,bs,N)
    ref=2*np.array([rem(b,0,m) for b in bs])
    e=max(abs(val-ref))
    print('Wilson a,N, max error, b=.60 and 1.5',a,N,e,val[1],ref[1],val[-1],ref[-1])
    for b,v,f in zip(bs,val,ref):
        rows.append(['vacuum_Wilson',m,0,b,v,f,cur,a,N])
    if a==.05:
        assert e < .0012
        assert max(abs(val[:3]-ref[:3]))<.0002

z=eval_state(.8,0,1.,1.,1.,Z=.001)
assert z[0]<0 and z[1]>0
_,cur=lat(.12,.85,1.,[],160)
bare=4*.001-cur
print('formal tuned vacuum: ΔF,K0,4Zbare',z[0],z[1],bare)
assert bare<0
rows.append(['inadmissible_tuning',1,0,.8,z[0],z[2],z[1],bare,0])

with open(sys.argv[1] if len(sys.argv)>1 else 'checks.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['test','m','pF','b','energy_or_measured','lower_or_expected','K_or_curvature','mu_or_a','slack_or_grid'])
    w.writerows(rows)
