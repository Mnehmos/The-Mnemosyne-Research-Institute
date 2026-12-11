"""CP044 exact Gaussian CFT and spherical-annulus ray controls."""
import csv,sys
from math import exp,erf,pi,sqrt
import numpy as np
from scipy.integrate import quad,solve_ivp
from scipy.optimize import brentq,minimize_scalar

def I(x):return sqrt(pi)*(1+erf(x))/4-x*exp(-x*x)/2
def H(x,A):return A*A*x*x*exp(-x*x)-A*(1-x*x)*exp(-x*x/2)
def J(x,A):return A*A*I(x)-A*x*exp(-x*x/2)
def z(A):return brentq(lambda x:1-x*x-A*x*x*exp(-x*x/2),0,1,xtol=1e-14)
def fluence(A):
    x=z(A)
    return J(-x,A)-J(x,A)
def drop(A):return max(0,-J(z(A),A))
def k(x):return x*exp(-x*x/2)
Acrit=brentq(lambda A:J(z(A),A),.01,8)
opt=minimize_scalar(lambda x:-k(x)/I(x),bounds=(1e-8,3),method='bounded',options={'xatol':1e-12})
assert abs(-opt.fun-Acrit)<1e-10
Dopt=minimize_scalar(lambda x:-k(x)**2/(4*I(x)),bounds=(1e-8,3),method='bounded',options={'xatol':1e-12})
xm=Dopt.x;Am=k(xm)/(2*I(xm));M=-Dopt.fun
assert abs(drop(Am)-M)<1e-10
print('Python',sys.version.split()[0],'NumPy',np.__version__)
print('precursor screening threshold:',Acrit)
print('maximum net drawdown, optimizer A,x, simple upper bound:',M,Am,xm,exp(-1)/sqrt(pi))
rows=[]
err=0.
for A in np.geomspace(.001,1e4,100):
    x=z(A);n=fluence(A);D=drop(A)
    num=-quad(lambda s:H(s,A),-x,x,epsabs=1e-11)[0]
    T=quad(lambda s:H(s,A),-np.inf,np.inf,epsabs=1e-11)[0]
    E=A*A*sqrt(pi)/2
    err=max(err,abs(num-n)/(1+n),abs(T-E)/(1+E))
    assert D<=M+1e-10 and min(T,n)>0
    rows.append(['gaussian',A,x,n,E,D,0,0])
assert err<1e-10
print('100 analytic/quadrature controls, max scaled error:',err)
print('large-A negative area/sqrt(A), expected 4/3:',fluence(1e4)/100)

def compact_gauss(x,A):
    s=max(0.,min(1.,abs(x)-8))
    def smooth_step(v):return exp(-1/v) if v>0 else 0.
    cut=smooth_step(1-s)/(smooth_step(s)+smooth_step(1-s))
    return -A*exp(-x*x/2)*cut
def beta(x):return exp(1-1/(1-x*x)) if abs(x)<1 else 0.
def dbeta(x):return -2*x*beta(x)/(1-x*x)**2 if abs(x)<1 else 0.
lost=-quad(lambda x:np.expm1(2*compact_gauss(x,Am)),-9,9,points=[-8,8],epsabs=1e-12)[0]
Q=quad(lambda x:dbeta(x)**2,-1,1,epsabs=1e-12)[0]
e=[]
for W in (3.,12.,48.,192.):
    q=lambda B:W*quad(lambda x:np.expm1(2*B*beta(x)),-1,1)[0]-lost
    B=brentq(q,0,1,xtol=1e-15)
    energy=B*B*Q/W
    e.append(energy)
    assert abs(q(B))<1e-10
    rows.append(['compact_closure',Am,W,B,energy,q(B),0,0])
assert e[-1]<1e-4*e[0]
print('compact closure extra derivative-square energy at widths 3 and 192:',e[0],e[-1])

def ray(A,gamma,entry,u):
    def turn(x,y):return y[1]
    turn.terminal=True;turn.direction=1
    def stop(x,y):return y[0]-.5
    stop.terminal=True;stop.direction=-1
    s=solve_ivp(lambda x,y:(y[1],-gamma*H(x,A)/y[0]),(entry,z(A)),(1.,-u/2),
                events=(turn,stop),rtol=2e-11,atol=2e-14,max_step=.025)
    return bool(s.t_events[0].size)
for gamma in (1e-4,1e-5,1e-6):
    for entry,A,D in [(-8.,Am,drop(Am)),(-z(Am),Am,fluence(Am)),
                      (-8.,2*Acrit,0.),(-z(2*Acrit),2*Acrit,fluence(2*Acrit))]:
        if D>0:
            low=ray(A,gamma,entry,1.97*gamma*D)
            hi=ray(A,gamma,entry,2.03*gamma*D)
            assert low and not hi
            rows.append(['ray_proxy',A,entry,D,gamma,0,int(low),int(hi)])
        else:
            assert not ray(A,gamma,entry,.1*gamma)
            rows.append(['screened_proxy',A,entry,D,gamma,0,0,0])
print('12 annular ray proxy controls passed')
with open(sys.argv[1] if len(sys.argv)>1 else 'checks.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['test','A','root_or_entry_or_width','negative_area_or_D','total_or_energy_or_gamma','drawdown_or_residue','control_lo','control_hi'])
    w.writerows(rows)
