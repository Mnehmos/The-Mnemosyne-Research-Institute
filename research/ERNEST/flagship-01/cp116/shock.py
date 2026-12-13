"""Taub jump controls, rho*=1. n/rho ->1 at vacuum. Python 3 NumPy/SciPy."""
from dataclasses import dataclass
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.interpolate import PchipInterpolator
import json
from pathlib import Path

@dataclass
class Cold:
    k:float
    b:float
    def p(self,r):
        z=self.b*np.asarray(r)
        return self.k/self.b*np.where(z<1e-4,z*z*(.5-z/3+z*z/4-z**3/5),z-np.log1p(z))
    def c2(self,r):
        return self.k*self.b*r/(1+self.b*r)
    def __post_init__(self):
        # ell=log(n), u=log(rho/n), recovery via 1st law.
        ell=np.linspace(-17.,9.,52001)
        z=np.exp(ell[0]); u0=.5*self.k*self.b*z
        deriv=lambda l,u: self.p(np.exp(l+u))/np.exp(l+u)
        self.u=PchipInterpolator(ell,solve_ivp(deriv,(ell[0],ell[-1]),[u0],t_eval=ell,
                        rtol=3e-13,atol=1e-14).y[0],extrapolate=False)
    def rho(self,n): return n*np.exp(self.u(np.log(n)))
    def n(self,r):
        def f(z):
            zz=np.exp(z)
            return float(self.p(zz)/zz/(1+self.p(zz)/zz))
        return r*np.exp(-quad(f,-38,np.log(r),epsabs=1e-12)[0])
    def state(self,n,y=0.):
        rc=self.rho(n); pc=self.p(rc); w=rc+pc
        return rc+3*y,pc+y,(w+4*y)/n,(self.c2(rc)*w+4*y/3)/(w+4*y)

def jump(eos,n,r,y1=0.):
    n2=r*n
    d1,p1,h1,s1=eos.state(n,y1); dc,pc,hc,sc=eos.state(n2,y1*r**(4/3))
    # y is additional pressure due to entropy production, not total heat.
    x1=h1/n; xc=hc/n2; dp=pc-p1
    # Negative of cold Hugoniot residual using positive integral of curvature.
    # Avoid subtracting nearly equal endpoint terms when r -> 1.
    def differential(z):
        N=n*np.exp(z); yc=y1*(N/n)**(4/3)
        rc=eos.rho(N); pc0=eos.p(rc); w=rc+pc0; C=eos.c2(rc); f=w/(w+4*yc)
        _,P,H,S=eos.state(N,yc)
        Cdot=eos.k*eos.b/(1+eos.b*rc)**2*w
        Sdot=f*Cdot+f*(1-f)*(C-1/3)**2
        # x_pp dp/d(log n)
        return P,(Sdot/S**2+2*(1/S-1))/N**2
    C0=quad(lambda z:(lambda P,Q:(P-p1)*(pc-P)*Q)(*differential(z)),0,np.log(r),
            epsabs=0.,epsrel=2e-7)[0]
    b=7*xc-x1-4*dp/n2**2
    root=np.sqrt(b*b+48*C0/n2**2)
    y=2*C0/(b+root) if b>=0 else (root-b)*n2**2/24
    y2=y+y1*r**(4/3)
    d2,p2,h2,s2=eos.state(n2,y2)
    x2=h2/n2; j2=(p2-p1)/(x1-x2); j=np.sqrt(j2)
    v1=j/np.sqrt(n*n+j2); v2=j/np.sqrt(n2*n2+j2)
    # independent energy-momentum velocity formula
    v1alt=np.sqrt((p2-p1)/(d2-d1)*(d2+p1)/(d1+p2))
    v2alt=np.sqrt((p2-p1)/(d2-d1)*(d1+p2)/(d2+p1))
    def flux(N,D,P,V):
        g2=1/(1-V*V)
        return np.array([N*V*np.sqrt(g2),(D+P)*g2*V,(D+P)*g2*V*V+P])
    f1=flux(n,d1,p1,v1); f2=flux(n2,d2,p2,v2)
    return {k:float(v) for k,v in dict(n1=n,n2=n2,r=r,y1=y1,y2=y2,EXTRA=y,rho1=d1,rho2=d2,
         p1=p1,p2=p2,trace1=d1-3*p1,trace2=d2-3*p2,v1=v1,v2=v2,cs1=np.sqrt(s1),cs2=np.sqrt(s2),
         gap1=v1-np.sqrt(s1),gap2=np.sqrt(s2)-v2,cold_deficit=C0,
         cold_direct=(hc**2-h1**2)-dp*(x1+xc),x_gap=x1-x2,
         velocity_res=max(abs(v1-v1alt),abs(v2-v2alt)),
         flux_res=np.max(np.abs(f2-f1)/f1)).items()}

def main():
    rows=[]
    for tag,k,b in [('switch',2/3,1.),('control',1/3,2.)]:
        eos=Cold(k,b)
        for rc in (.025,.10,.5,1.,2.,2.5,3.6,8.,25.):
            n=eos.n(rc)
            for ysh in (0.,.01,.20,1.):
                for r in (1.0001,1.001,1.01,1.03,1.1,1.25,1.5,2,3,5,10,34):
                    rows.append(dict(family=tag,rho_cold_up=rc,**jump(eos,n,r,rc*ysh)))
    for row in rows:
        assert (row['EXTRA']>0 and row['gap1']>0 and row['gap2']>0 and row['x_gap']>0),row
        assert row['flux_res']<3e-7 and row['velocity_res']<3e-7,row
    Path("taub.json").write_text(json.dumps(rows,indent=1)+"\n")
    for k in ('EXTRA','gap1','gap2','x_gap','flux_res','velocity_res'):
        print(k,min(d[k] for d in rows),max(d[k] for d in rows))
    print("rows",len(rows),"trace crossing",sum(d['trace1']>0>d['trace2'] for d in rows))
    for d in rows:
        if d['family']=='switch' and d['rho_cold_up']==2 and d['y1']==0 and d['r'] in (1.0001,1.001,1.01,2,5):
            print({k:d[k] for k in ('r','EXTRA','rho1','rho2','p1','p2','trace1','trace2','v1','v2','cs1','cs2','flux_res')})
if __name__=="__main__": main()
