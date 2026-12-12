"""Independent scalar kinetic cost check at a point, no field evolution."""
import numpy as np
rng=np.random.default_rng(5142)
N=20000
a,b=np.exp(rng.uniform(-4,4,(2,N)))  # sqrt(-K_D,minus/plus)
rhoD=rng.normal(size=N)
pD=-(a*a+b*b)/2-rhoD
src=rng.normal(size=N)
delta=1e-5
x=rng.uniform(-1,1,N)*a
z=rng.uniform(-1,1,N)*b
pt,pr=(z+x)/2,(z-x)/2
rhoS=(pt*pt+pr*pr)/2
sup=(rhoD-pD)/2
assert np.all(rhoD+rhoS<sup)
assert np.all(abs(src*pt)<=abs(src)*(a+b)/2)
# Saturate both suprema together with x,z on the same-sign corner.
pt=(1-delta)*(b+a)/2; pr=(1-delta)*(b-a)/2
rhoS=(pt*pt+pr*pr)/2
assert np.max(abs(4*rhoS/(a*a+b*b)-(1-delta)**2))<2e-15
assert np.all(-a*a+(pt-pr)**2<0)
assert np.all(-b*b+(pt+pr)**2<0)
print("20,000 configurations: kinetic headroom and work limit; analytic suprema approached from inside.")
# Signature (-,+,+,+) check of the anticommutator in the curved appendix.
I=np.eye(2)
sx=np.array([[0,1],[1,0]])
sy=np.array([[0,-1j],[1j,0]])
sz=np.diag([1,-1])
gamma=[1j*np.kron(sz,I), *[1j*np.kron(1j*sy,s) for s in [sx,sy,sz]]]
for a in range(4):
    for b in range(4):
        (lhs,rhs)=(gamma[a]@gamma[b]+gamma[b]@gamma[a],2*np.diag([-1,1,1,1])[a,b]*np.eye(4))
        assert np.max(abs(lhs-rhs))<1e-15
for j in [2,3]:
    for A in [0,1]:
        Om=gamma[j]@gamma[A]
        assert np.max(abs(gamma[j]@Om+Om@gamma[j]))<1e-15
print("Four curved diagonal gamma-connection anticommutators vanish.")
