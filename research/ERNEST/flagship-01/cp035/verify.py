"""CP035 numeric controls; python verify.py [output.csv]."""
import csv
import sys
import numpy as np
import mpmath as mp
import scipy
from scipy.integrate import quad
from scipy.optimize import brentq

P = np.pi
zero = np.zeros((2, 2))
I = np.eye(2)
sig = [np.array(x, complex) for x in ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]])]
alpha = [np.block([[zero, s], [s, zero]]) for s in sig]
beta = np.diag([1, 1, -1, -1])
g5 = np.block([[zero, I], [I, zero]])

def matter(b, mu, m):
    out = np.zeros(2)
    for s in [-1, 1]:
        if mu <= m+s*b:
            continue
        lim = np.sqrt((mu-s*b-m)*(mu-s*b+m))
        assert abs(b)<m
        def con(p):
            c = np.hypot(p, m)+s*b
            u = mu-c
            return (u*u*(mu+2*c)/6, u*(mu+c)/2)
        out += [quad(lambda p:con(p)[i], 0, lim, epsabs=1e-14, epsrel=1e-12)[0] for i in range(2)]
    return -out[0]/(2*P**2), out[1]/(2*P**2)

def at_fixed_density(b, p, m):
    n = p**3/(3*P**2)
    E = np.hypot(p,m)
    mu = brentq(lambda mu:matter(b,mu,m)[1]-n, max(0,E-2*b-1e-6), E+2*b+1e-6, xtol=5e-15)
    return matter(b,mu,m)[0]+n*mu

def cutoff_normalized(m, L):
    q = mp.sqrt(m*m + L*L)
    # [vacuum(m)-vacuum(0)]/m², multiplied by pi²; stable rationalization.
    return mp.asinh(L/m)-L/(3*(L+q))-2*L/(3*q)

rng=np.random.default_rng(35014)
err=0.
for i in range(500):
    x,y,z=rng.normal(size=3)
    m,b=np.exp(rng.uniform(-6,3,size=2))
    spec=np.linalg.eigvalsh(x*alpha[0]+y*alpha[1]+z*alpha[2]+m*beta-b*alpha[2]@g5)
    E=np.hypot(np.hypot(x,y),np.hypot(m,z)+np.array([-b,b]))
    err=max(err,np.max(np.abs(spec-np.sort(np.r_[-E,E]))))
assert err<1e-12
print('Python',sys.version.split()[0],'NumPy',np.__version__,'SciPy',scipy.__version__,'mpmath',mp.__version__)
print('500 eigenspectrum comparisons; max abs error:',err)
rows=[]
for m,p in [(0.1,1.),(.4,1.),(1.,1.),(2.,1.),(.3,2.),(1.2,.2),(1.,.05)]:
    E=np.hypot(p,m)
    analytic=-m*m*np.arcsinh(p/m)/P**2
    bulk=2/(3*P**2)*quad(lambda q:q**4/np.hypot(q,m)**3,0,p,epsabs=1e-15)[0]
    surface=-p*(m*m+p*p/3)/(P**2*E)
    assert bulk>0 and abs(bulk+surface-analytic)<1e-13
    # Steps tied to both mass and occupied kinetic depth.
    scale=min(m, p*p/(E+m))
    F0=at_fixed_density(0,p,m)
    G0=matter(0,E,m)[0]
    errs=[]
    for rel in (.08,.04,.02,.01):
        h=scale*rel
        fixed_n=2*(at_fixed_density(h,p,m)-F0)/h**2
        fixed_mu=2*(matter(h,E,m)[0]-G0)/h**2
        errs.append(max(abs(fixed_n/analytic-1), abs(fixed_mu/analytic-1)))
        rows.append(('medium',m,p,rel,analytic,fixed_n,fixed_mu,bulk,surface))
    assert errs[-1]<1e-3 and errs[-1]<errs[0]
    print('medium m,p',m,p,'relative errors:',*[round(e,9) for e in errs])

mp.mp.dps=65
m0=mp.mpf('1.3')
for p_str in ('0','0.4','2'):
    p=mp.mpf(p_str)
    vals=[]
    for m_str in ('1.2','0.4','0.01','1e-5','1e-20'):
        m=mp.mpf(m_str)
        E=mp.sqrt(p*p+m*m)
        exact=mp.log(m0/(p+E))
        errors=[]
        proper_errors=[]
        for L in map(mp.mpf,('20','200','2000','20000')):
            measured=cutoff_normalized(m,L)-cutoff_normalized(m0,L)-mp.asinh(p/m)
            errors.append(abs(measured-exact))
            proper=(mp.e1((m/L)**2)-mp.e1((m0/L)**2))/2-mp.asinh(p/m)
            proper_errors.append(abs(proper-exact))
            rows.append(('proper_time_match',m_str,p_str,str(L),str(exact),str(proper),'','',''))
            rows.append(('vacuum_match',m_str,p_str,str(L),str(exact),str(measured),'','',''))
        assert errors[-1]<mp.mpf('1e-8') and errors[-1]<errors[0]
        assert proper_errors[-1]<mp.mpf('1e-8') and proper_errors[-1]<proper_errors[0]
        vals.append(exact)
    assert all(x<y for x,y in zip(vals,vals[1:]))
    if p:
        assert abs(vals[-1]-mp.log(m0/(2*p)))<mp.mpf('1e-38')
    else:
        assert vals[-1]>40
    print('matched pi^2 curvature/m^2 at p=',p_str,':',*[mp.nstr(v,12) for v in vals])
with open(sys.argv[1] if len(sys.argv)>1 else 'checks.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['control','mass','pF','relative_step_or_cutoff','analytic','numeric_fixed_n_or_matched','numeric_fixed_mu','frozen_bulk','surface'])
    w.writerows(rows)
