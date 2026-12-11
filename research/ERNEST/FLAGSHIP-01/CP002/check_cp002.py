"""CP002: upper-component classical ECD doublet; c=hbar=G=m=1."""
import csv
import math
import sys
import numpy as np
from scipy.integrate import quad
from scipy.special import expit

I=np.eye(2); Z=np.zeros((2,2))
sigma=[np.array(k,complex) for k in ([[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]])]
B=np.block([[I,Z],[Z,-I]])
gam=[np.block([[Z,s],[-s,Z]]) for s in sigma]
al=[B@x for x in gam]
g5=1j*B@gam[0]@gam[1]@gam[2]
Sz=al[2]@g5
C=3*math.pi/2
R=.25
amp=math.sqrt(3/(16*C))
def S(t):
    if t<=0.: return 0.,0.
    if t>=1.: return 1.,0.
    z=1/(1-t)-1/t
    return expit(z),expit(z)*expit(-z)*(1/t**2+1/(1-t)**2)
def profile(x):
    u,du=S((x-.15)/.2); v,dv=S((x-.65)/.35)
    f=amp*(1-v); fx=-amp*dv/.35
    return f, f*u, fx/R, (fx*u+f*du/.2)/R
def density(r):
    f,g,*_=profile(r/R)
    return 2*(f*f+g*g)-C*(4*f*g)**2
def mass(r):
    return 4*math.pi*quad(lambda s:s*s*density(s),0,min(r,R),points=[y*R for y in (.15,.35,.65) if y*R<r],epsabs=1e-14)[0]
def calc(r,C2=C):
    f,g,df,dg=profile(r/R)
    F=1-2*mass(r)/r
    psi=np.vstack([f*I+g*sigma[2],Z])
    # At the z axis. Smooth spherical orthonormal Cartesian triad; zero extrinsic curvature.
    s=(1-math.sqrt(F))/r
    D=[]
    for k in range(2):
        dp=np.vstack([g/r*sigma[k],Z])
        D.append(dp+(s/2)*(gam[k]@gam[2])@psi)
    D.append(math.sqrt(F)*np.vstack([df*I+dg*sigma[2],Z]))
    bil=lambda x:np.trace(psi.conj().T@x@psi).real
    az=bil(Sz); E=bil(B)
    assert abs(az-4*f*g)<1e-14 and abs(bil(g5))<1e-14
    # iD_t psi = -i alpha^i D_i psi + (m beta - 2 C A_r Sigma_r) psi.
    it=-1j*sum(a@d for a,d in zip(al,D))+(B-2*C2*az*Sz)@psi
    ip=[it]+[1j*d for d in D]
    ga=[np.eye(4)]+[-a for a in al]
    K=np.array([[np.trace(psi.conj().T@(ga[a]@ip[b]+ga[b]@ip[a])/2).real
                 for b in range(4)] for a in range(4)])
    assert np.max(abs(K-np.diag([E-2*C2*az**2,0,0,0])))<1e-13
    L=K[0,0]-E+C2*az**2
    T=K-L*np.diag([1,-1,-1,-1])
    ks=[np.array([1,0,0,n]) for n in (-1,1)]
    nulls=[float(k@T@k) for k in ks]
    assert abs(T[0,0]-(E-C2*az**2))<1e-13
    return 2*mass(r)/r, T[0,0],*nulls, -2*F/r**2-8*math.pi*nulls[0]
if __name__=="__main__":
    out=csv.writer(sys.stdout,lineterminator="\n")
    out.writerow(["r_over_R","2M_over_r","rho","T_kk_in","T_kk_out","initial_theta_prime"])
    for x in [.05,.2,.35,.5,.65,.82,.99]:
        v=calc(x*R)
        assert 0<=v[0]<1 and v[1]>=0 and v[-1]<0
        assert min(calc(x*R,C2=0.)[2:4])>=0
        if .35<=x<=.65: assert max(v[2:4])<0
        out.writerow([x,*[f"{t:.12g}" for t in v]])
    # Flat comparison: compact-support upper-component data contain negative-frequency weight.
    p0=1/R
    bound=.5*(1-1/math.sqrt(1+p0*p0))*(1-2*(R*p0)**3/(9*math.pi))
    assert bound>.35
    print(f"# Flat negative-frequency lower bound: {bound:.12g}")
