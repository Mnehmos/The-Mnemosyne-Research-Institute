"""Direct finite-mass mode convergence and noncommuting-limit controls."""
import json
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre
from scipy.integrate import solve_ivp
from derive import S, k, mz, C1, B2, A4, B4, rho, pressure, Qr, Qp, aa, H, H1, H2, H3

eta=S.symbols('eta',real=True)
af=S.exp(S.Rational(3,5)*S.exp(-1/(1-eta**2)))
ajf=S.lambdify(eta,[S.diff(af,eta,i) for i in range(5)],'numpy',cse=True)
afast=S.lambdify(eta,[af,S.diff(af,eta)],'numpy',cse=True)
def jets(t):
    return np.array(ajf(t) if abs(t)<1 else [1.,0.,0.,0.,0.],float)
def fast(t):
    return afast(t) if abs(t)<1 else [1.,0.]
ct=S.lambdify([k,*mz],[C1,B2,A4,B4],'numpy',cse=True)
geo=S.lambdify(mz,[rho,pressure],'numpy',cse=True)
t_eval=[-.6,-.25,0.,.25,.6,1.2]
def nodes(m,K,n=42):
    # explicitly resolve the k~m signal, and ordinary k~1 pulse frequencies.
    e=[0.,.2*m,m,3*m,12*m,48*m,1.,2.,4.,8.,16.,32.,64.]
    e=sorted({x for x in e if x<K}|{K})
    x,w=roots_legendre(n)
    return np.concatenate([(hi+lo)/2+(hi-lo)/2*x for lo,hi in zip(e,e[1:])]),np.concatenate([(hi-lo)/2*w for lo,hi in zip(e,e[1:])])
def integrate(m,K,n=42,tol=2e-10):
    kk,ww=nodes(m,K,n)
    def rhs(t,y):
        sc,s1=fast(t)
        MM=m*sc;M1=m*s1;W=np.hypot(kk,MM)
        th=-kk*M1/(W*W)
        da,bb,cc=y.reshape(3,-1)
        return np.array([th*bb,-th*(1+da)-2*W*cc,2*W*bb]).ravel()
    sol=solve_ivp(rhs,(-1,t_eval[-1]),np.zeros(3*len(kk)),t_eval=t_eval,
                  method='DOP853',atol=tol/1000,rtol=tol,max_step=.035)
    assert sol.success
    results=[]
    for t,y in zip(t_eval,sol.y.T):
        sc,*aj=jets(t)
        MM,m1,m2,m3,m4=m*np.r_[sc,aj]
        dA,B,C=y.reshape(3,-1)
        W=np.hypot(kk,MM)
        err=np.max(abs((1+dA)**2+B**2+C**2-1))
        assert err<2e-8
        # Retain the directly integrated A-1 also for modes with A<=0.
        mask=dA>-.95
        dA[mask]=-(B[mask]**2+C[mask]**2)/(1+np.sqrt(np.maximum(0,1-B[mask]**2-C[mask]**2)))
        c1,b2,a4,b4=ct(kk,MM,m1,m2,m3,m4)
        diff=dA+c1*c1/2
        wt=ww*kk**2/(np.pi**2*sc**4)
        rem=np.array([-np.dot(wt,W*diff),
                      -np.dot(wt,kk/3*(kk/W*diff+MM/W*(B-b2)))])
        a4_num=np.array([np.dot(wt,W*a4),
                         np.dot(wt,kk/3*(kk/W*a4+MM/W*b4))])
        geom=np.array(geo(MM,m1,m2,m3,m4))/(np.pi**2*sc**4)
        # Sum the exact local integral after integration of the only state-dependent remainder.
        results.append(dict(t=t,geom=geom.tolist(),fourth_quad=a4_num.tolist(),
                            remainder=rem.tolist(),ren=(geom+rem).tolist(),norm_error=float(err)))
    return dict(mass=m,cutoff=K,n=n,rtol=tol,rows=results)
if __name__=='__main__':
    vals=[integrate(m,24.) for m in [.25,.1,.04,.015,.006,.002]]
    vals.extend([integrate(m,48.,48,6e-11) for m in [.04,.002]])
    # analytically independent beta-integral vs increasing mode cutoffs.
    largest=max(abs(np.array(r['fourth_quad'])-r['geom']).max() for r in vals[-1]['rows'])
    eta_scale=max(abs(np.array(r['geom'])).max() for r in vals[-1]['rows'])
    assert largest<eta_scale*1e-5
    asmall=max(abs(np.array(r['remainder'])).max() for r in vals[-1]['rows'])
    assert asmall<eta_scale*.0004,(asmall,eta_scale)
    for x in vals:
        err=max(abs(np.array(r['remainder'])).max() for r in x['rows'])
        print(x['mass'],x['cutoff'],'max remainder',err,'late energy',x['rows'][-1]['ren'][0])
    out=dict(cases=vals, max_small_mass_remainder=asmall, finite_anomaly_scale=eta_scale,
             fourth_numeric_error=largest)
    Path('result.json').write_text(json.dumps(out,indent=2)+'\n')
