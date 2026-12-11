"""Python 3.12, mpmath 1.3.0. Uses CP045 source as independent check."""
import csv
import mpmath as m
from cp045_reference import source as direct_source
from compact import chi,bump

m.mp.dps=33
one=m.mpf(1)

def g(x): return -m.exp(-x*x/2)*chi(x)
def sorted_breaks(a,b):
    return sorted([a,b]+[x for x in (-9,-8,-4,-2,-1,0,1,2,4,8,9) if a<x<b])
def Q(fn,a,b,deg=6):
    return m.quadgl(fn,sorted_breaks(m.mpf(a),m.mpf(b)),maxdegree=deg)
def local(a,v,L, deg=5):
    f=lambda x:a*g(x)
    S=lambda x:(m.diff(f,x)**2-m.diff(f,x,2))/(12*m.pi)
    D=lambda s:(m.log1p(Q(lambda x:m.expm1(2*f(x)),max(v-s,-9),v,5)/s)-f(v-s)-f(v))/(2*m.pi)
    s0=v+9
    zmax=s0 if L==m.inf else min(s0,L)
    I=Q(lambda s:S(v-s)/s-D(s)/s**3,0,zmax,deg)
    if L>zmax:
        mass=Q(lambda x:m.expm1(2*f(x)),-9,v)
        I-=Q(lambda w:w*(m.log1p(mass*w)-f(v))/(2*m.pi),1/L,1/s0,deg)
    return -4*(S(v)-(0 if L==m.inf else D(L)/L**2)+I)
def linear(v,L):
    if L==m.inf:return m.diff(g,v,2)/(18*m.pi)
    i=v-L
    return (m.diff(g,v,2)/6-m.diff(g,i)/L-(5*g(i)+3*g(v))/L**2+8*Q(g,i,v)/L**3)/(3*m.pi)
def n(x): return m.nstr(x,16)
def run():
    with open("results.csv","w",newline="") as f:
        w=csv.writer(f);w.writerow(["test","params","values..."])
        def emit(k,p,vs): w.writerow([k,":".join(map(n,p)),*map(n,vs)]);f.flush()
        for v,L in [(1,m.mpf(".5")),(1,7),(m.mpf("1.5"),m.mpf("7.5")),(0,6)]:
            a=m.mpf(".5")
            d=Q(lambda s:-4*m.pi*s*direct_source(v-s/2,s/2,a)[0],0,L)
            z=local(a,v,L)
            assert abs(z-d)<m.mpf("5e-15")
            emit("CP045_direct_and_reduced",[a,v,L],[d,z,z-d])
        for v in map(m.mpf,("0","1","1.5")):
            for L in (m.mpf(2),m.mpf(10),m.inf):
                a=m.mpf("1e-6"); b=m.mpf("-1e-6")
                z1,z2=local(a,v,L),local(b,v,L)
                lim=(z1-z2)/(a-b)
                theory=linear(v,L)
                assert abs(lim-theory)<m.mpf("5e-12")
                emit("linear_exact_difference",[v,L],[theory,lim,lim-theory])
        B=Q(lambda x:m.diff(g,x)**2,-9,9)/(12*m.pi)
        W=8
        H=Q(lambda x:m.diff(bump,x)**2,-1,1)/(12*m.pi*W)
        E0=m.mpf(".001")
        # Remote compensating bump lives to the right of the sampled endpoint.
        for e in map(m.mpf,("1",".25",".0625",".015625",".00390625",".0009765625")):
            def closure(a):
                deficit=-e*Q(lambda x:m.expm1(2*a*g(x)),-9,9,5)
                return m.findroot(lambda b:W*Q(lambda x:m.expm1(2*b*bump(x)),-1,1,5)-deficit,(0,deficit/W))
            ac=m.sqrt(E0*e/B)
            a=m.findroot(lambda a:B*a*a/e+H*closure(a)**2-E0,(ac*m.mpf(".98"),ac))
            clos=closure(a)
            z=local(a,0,12/e)/e**2
            asym=m.sqrt(E0/B)/(18*m.pi)
            z2=local(a,0,12/e,6)/e**2
            assert abs(z-z2)<m.mpf("4e-9")*max(1,abs(z))
            emit("fixed_full_energy_finite_entry",[e],[a,clos,B*a*a/e+H*clos**2,z,z2,z*e**m.mpf("1.5"),asym])
        W0=Q(lambda x:-g(x),-9,9)
        for ell in map(m.mpf,(".5","1","2","4")):
            window=lambda x:-g(x/ell)/(W0*ell)
            N2=Q(lambda y:(m.diff(g,y)/(W0*ell**2))**2*ell,-9,9)
            c=m.sqrt(12*m.pi*E0/N2)
            actual=c/(18*m.pi)*ell*Q(lambda y:window(ell*y)*m.diff(g,y,2)/(W0*ell**3),-9,9)
            bound=m.sqrt(12*m.pi*E0*N2)/(18*m.pi)
            assert abs(actual-bound)<m.mpf("2e-20")
            emit("smooth_window_sharp_linear",[ell],[actual,bound,actual*ell**m.mpf("1.5")])
if __name__=="__main__":run()
