"""CP005 numerical falsifiers of the sharp cutoff inequality; Python + NumPy."""
import csv
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss

def integral(fun,a,b,N):
    z,w=leggauss(N)
    x=a+(b-a)*(z+1)/2
    return np.dot(w,fun(x))*(b-a)/2
def bound(t,N):
    x=np.sqrt(max(0,t-1))
    n=x+integral(lambda a:(t/(1+a*a))**3,x,1,N)
    j=.75*(x+x**3/3+integral(lambda a:(1+a*a)*(t/(1+a*a))**4,x,1,N))
    return n,j,j/n**2,2*j-t*n
ts=np.linspace(.05,2,1001)
arr=np.array([bound(t,16) for t in ts])
fine=np.array([bound(t,32) for t in ts])
assert np.max(abs(arr-fine))<1e-10
assert np.min(fine[:,2])>=1-1e-13 and np.all(np.diff(fine[:,2])<0)
assert np.min(fine[:,3])>=-1e-13
z,w=leggauss(32); u=(z+1)/2; w=w/2
rng=np.random.default_rng(14005)
minr=np.inf
for i in range(256):
    # Anisotropic occupations included in the kinetic bound; no flux claims for them.
    R=np.clip(.6+np.polynomial.legendre.legval(2*u-1,rng.normal(0,.2,6)),.05,1)
    f=rng.uniform(.3,1,len(z))
    n=w@(f*R**3)
    j=.75*(w@(f*(1+u*u)*R**4))
    minr=min(minr,j/n**2)
assert minr>1
X=F(11,10)
assert 1-X<0 and F(3,4)-X/2>0
c2=(F(1,3)-X)/(1-X)
assert c2==F(23,3)
r=[('sublevel_threshold_scan_count',len(ts)),('max_16_vs_32_node_residual',np.max(abs(arr-fine))),
   ('minimum_normalized_J_over_n_squared',fine[:,2].min()),
   ('minimum_random_occupation_ratio',minr),('massless_example_x',X),
   ('massless_example_null_over_n_Lambda',1-X),
   ('massless_example_energy_over_n_Lambda',F(3,4)-X/2),
   ('massless_example_c_sound_squared',c2)]
with Path(__file__).with_name('cp005_results.csv').open('w',newline='') as out:
    q=csv.writer(out);q.writerow(['check','value']);q.writerows(r)
print(*r,sep='\n')
