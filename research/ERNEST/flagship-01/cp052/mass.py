"""Check the closed scalar mass and its Ward identity independently of wave.py quadrature."""
import numpy as np
from scipy.special import roots_legendre
from wave import Wave,bump
rng=np.random.default_rng(2026052)
x,w=roots_legendre(180)
pi=np.pi
rows=[]
for W in [1.,2.,4.]:
    S=Wave(W)
    def mass(t,r):
        lo=np.maximum(-W,t-r)
        hi=np.maximum(lo,np.minimum(W,t+r))
        H=(hi-lo)/2
        sample=(hi+lo)[...,None]/2+H[...,None]*x
        I=H*((bump(sample/W)[1]*S.A/W)**2@w)
        chi=S.A*(bump((t+r)/W)[0]-bump((t-r)/W)[0])
        return 4*pi*I-2*pi*chi**2/r
    # T and radius independently sampled; source and vacuum domains both included.
    t=rng.uniform(-5,5,900)*W; r=np.exp(rng.uniform(-4,2,900))*W
    eps=5e-7*W
    Mt=(mass(t+eps,r)-mass(t-eps,r))/(2*eps)
    Mr=(mass(t,r+eps)-mass(t,r-eps))/(2*eps)
    dt,dr=S.fields(t,r)
    m_err=np.max(abs(Mr-2*pi*r*r*(dt*dt+dr*dr)))
    j_err=np.max(abs(Mt-4*pi*r*r*dt*dr))
    E=np.max(abs(mass(t,abs(t)+2*W)-1))
    rows.append((W,m_err,j_err,E))
    assert max(m_err,j_err,E)<1e-7
for row in rows:print(*row)
