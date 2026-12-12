"""Interval verification of candidate *local* stress signs. Not a mass-ODE certificate."""
from fractions import Fraction as F
from math import factorial
import json,sys
from quadrature import iv,I,gauss_grid
iv.dps=35

def hull(a,b):return iv.mpf([I(a).a,I(b).b])
def evaluate(data,R):
    n=data['n'];x=[F(str(c)) for c in data['x']]
    cy=[iv.mpc(I(x[k]),I(x[n+k]))*iv.sqrt(I(F(2*k+1,4))) for k in range(n)]
    cy_bound=sum((I(abs(x[k])+abs(x[n+k]))*iv.sqrt(I(F(2*k+1,4)))*3**k for k in range(n)),I(0))
    pp=[]
    for p,w in gauss_grid(F(4),96):
        z=p/2-1
        pn=I(1);po=I(0);val=cy[0]
        for k in range(1,n):
            pn,po=((2*k-1)*z*pn-(k-1)*po)/k,pn
            val+=cy[k]*pn
        E=iv.sqrt(1+p*p)
        ar=val*w*iv.sqrt((E+1)/iv.pi)/E
        br=val*w*p/E/iv.sqrt(iv.pi*(E+1))
        pp.append((p,ar,br,E))
    lam=hull(F('.998'),F('1.002'))
    norm=lam*I(sum(a*a for a in x));glob=[]
    for j in range(20):
        a=R-F(1,200)+F(j,2000);b=a+F(1,2000)
        r=hull(a,b)
        y=[iv.mpc(0) for k in range(10)]
        for p,A,B,E in pp:
            z=p*r;sn=iv.sin(z);co=iv.cos(z);v=co-sn/z
            dg=p*co;dh=-p*(sn+v/z)
            g=A*sn;h=B*v;gp=A*dg;hp=B*dh
            vals=[g,h,E*g,E*h,gp,hp,E*gp,E*hp,-p*p*g,B*p*p*(-v+2*v/z**2)]
            for k,w in enumerate(vals):y[k]+=w
        # On p disks of radius 1/3, |p/2-1|<=7/6 and |P_k(p/2-1)|<=3^k
        # by the magnitude recurrence, since 2*(7/6)+1/3 < 3.
        # The largest kernel in the ten is h''; direct cos-integral derivatives bound
        # every kernel by 120 exp(r/3), independently of removable zeros.
        M=cy_bound*120*iv.exp(I(b)/3)
        # Cauchy factor 12!, exact composite Gauss6 scalar formula.
        err=4*M*I(F(factorial(6)**4,13*factorial(12)**2))*I(F(12,96))**12
        e=iv.mpf([-err.b,err.b])
        g,h,ge,he,gp,hp,gep,hep,gpp,hpp=[w+iv.mpc(e,e) for w in y]
        c=lambda v:iv.mpc(v.real,-v.imag)
        d=2*lam*(c(g)*ge+c(h)*he).real
        jcur=2*lam*(c(g)*gp+c(h)*hp).imag
        zeta=lam*((c(g)*g-c(h)*h).real-2*(c(g)*h).real/r)
        der=2*lam*((c(gp)*ge+c(hp)*he+c(g)*gep+c(h)*hep).real-(c(g)*gpp+c(h)*hpp).imag)
        pp_r=d-2*zeta
        glob.append((zeta,d,jcur,der,d+pp_r-2*jcur,d+pp_r+2*jcur,err))
    vs=list(zip(*glob))
    res=[]
    for label,v in zip(['z','d','j','d-j derivative','outgoing null','ingoing null','momentum error'],vs):
        res.append((label,[float(min(x.a for x in v)),float(max(x.b for x in v))]))
    assert min(x.a for x in vs[0])>1
    assert max(x.b for x in vs[3])<0
    assert max(x.b for x in vs[4])<0
    assert min(x.a for x in vs[5])>0
    assert norm.b<(I(F(data['L']))*I(R-F(1,200))).a
    print(json.dumps(dict(R=str(R),band_radius=[float(R-F(1,200)),float(R+F(1,200))],
         amplitude_sq=[.998,1.002],norm_upper=float(norm.b),outward_null_negative=True,ingoing_null_positive=True,
         range_display=res),indent=2))
if __name__=='__main__':
    d=json.load(open(sys.argv[1]));evaluate(d,F(d['R']))
