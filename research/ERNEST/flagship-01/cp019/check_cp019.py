"""CP019 independent spectral and phase-space checks. Python 3, NumPy, SciPy."""
import csv
from pathlib import Path
import numpy as np
from scipy.integrate import quad

spin = [np.array([[0,1],[1,0]]), np.array([[0,-1j],[1j,0]]), np.diag([1,-1])]
alpha = [np.kron(spin[0], s) for s in spin]
beta = np.kron(spin[2], np.eye(2))
sz = np.kron(np.eye(2), spin[2])
rng = np.random.default_rng(14019)
slack = np.full(2, np.inf)
maxerr = 0.
negative = 0
for i in range(12000):
    m, b = 10**rng.uniform(-2, 1.3, 2)
    p = rng.normal(size=3)
    p *= rng.random()**(1/3)/np.linalg.norm(p)
    L = min(b, 1.)
    H = sum(p[j]*alpha[j] for j in range(3)) + m*beta - b*sz
    vals, vecs = np.linalg.eigh(H)
    w, r = np.hypot(m,p[2]), np.linalg.norm(p[:2])
    for j, eta in enumerate((-1,1)):
        u = vecs[:,j+2]
        s = np.vdot(u,sz@u).real
        t = vals[j+2] + p[2]*np.vdot(u,alpha[2]@u).real
        E = np.hypot(w+eta*b,r)
        maxerr = max(maxerr,abs(E-vals[j+2]),abs(s+eta*(w+eta*b)/E))
        slack[j] = min(slack[j],t-L*s/2-(r-L/2 if eta==-1 else 0))
        negative += (t<0)
assert min(slack)>-1e-10 and maxerr<1e-10 and negative>0

# Set Lambda=1. Independently integrate in cylindrical and axial-first order.
def cylinder(L):
    return quad(lambda r:r*(L/2-r)/(2*np.pi**2),0,L/2,epsabs=1e-15)[0]
def sphere(L):
    return quad(lambda r:r*(L/2-r)*np.sqrt(1-r*r)/(2*np.pi**2),0,L/2,epsabs=1e-15)[0]
def sphere_axial(L):
    k=L/2
    def integrand(z):
        r=min(k,np.sqrt(max(0,1-z*z)))
        return (k*r*r/2-r**3/3)/(2*np.pi**2)
    return quad(integrand,0,1,points=[np.sqrt(1-k*k)],epsabs=1e-15)[0]
for L in np.geomspace(1e-2,1,41):
    assert np.isclose(cylinder(L),L**3/(96*np.pi**2),rtol=1e-12,atol=0)
    assert np.isclose(sphere(L),sphere_axial(L),rtol=1e-10,atol=1e-15)
    assert sphere(L)<=cylinder(L)
assert all(np.diff([sphere(L)/L**2 for L in np.linspace(.01,1,100)])>0)
loose = 16*np.pi
finite = 1/(6*np.pi*sphere(1))
assert finite>loose
rows = [('eigenvectors',24000),('max_energy_spin_error',maxerr),
        ('minus_bound_minimum_slack',slack[0]),('plus_bound_minimum_slack',slack[1]),
        ('fixed_field_negative_modes',negative),('unit_ball_weight_at_b_equal_cutoff',sphere(1)),
        ('cylinder_lower_threshold_NGcutoff2',loose),
        ('finite_ball_lower_threshold_NGcutoff2',finite),
        ('massless_gravity_tree_NGcutoff2_comparator',2.5)]
with Path(__file__).with_name('cp019_results.csv').open('w',newline='') as f:
    out=csv.writer(f); out.writerow(['check','value']); out.writerows(rows)
for k,v in rows: print(k,v)
