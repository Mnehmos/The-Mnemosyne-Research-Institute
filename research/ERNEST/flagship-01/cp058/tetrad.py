"""Clifford, general spherical connection and local stress cancellation controls."""
import json,numpy as np
I=np.eye(2); Z=np.zeros((2,2))
sx=np.array([[0,1],[1,0]]);sy=np.array([[0,-1j],[1j,0]]);sz=np.diag([1.,-1.])
G=[1j*np.kron(sz,I),*[1j*np.kron(1j*sy,s) for s in (sx,sy,sz)]]
rng=np.random.default_rng(58)
errs=np.zeros(6)
for _ in range(3500):
    acc,Hb,Hr,Sr,w=rng.normal(size=5)
    # Omega_alpha for lowered omega_ab in signature (-,+,+,+).
    O=[-acc/2*G[0]@G[1],-Hb/2*G[0]@G[1],
       -.5*(Hr*G[0]+Sr*G[1])@G[2],
       -.5*(Hr*G[0]+Sr*G[1]+w*G[2])@G[3]]
    D=sum(g@o for g,o in zip(G,O))-(Hb/2+Hr)*G[0]-(acc/2+Sr)*G[1]-w/2*G[2]
    radial=max(np.max(abs(G[a]@O[b]+O[b]@G[a])) for a,b in ((0,0),(0,1),(1,0),(1,1)))
    g,h,gp,hp=rng.normal(size=4)+1j*rng.normal(size=4)
    R,b,m=np.exp(rng.uniform(-1,1,3))
    bspace=rng.normal(); d=(acc-bspace)/2
    # Orthogonal-frame time derivatives of R sqrt(b)-rescaled amplitudes, angular sector kappa=-1.
    gt=-1j*(m*g-hp/b-(d+1/R)*h)
    ht=-1j*(-m*h+gp/b+(d-1/R)*g)
    # Raw unscaled time/radial fields; remove separately real derivatives of R sqrt(b).
    div=R*np.sqrt(b)
    U,V=g/div,h/div
    Ut,Vt=gt/div-(Hr+Hb/2)*U,ht/div-(Hr+Hb/2)*V
    Ul,Vl=gp/(b*div)-(Sr+bspace/2)*U,hp/(b*div)-(Sr+bspace/2)*V
    C=1/(2*np.pi)
    rho=-C*np.imag(U.conj()*Ut+V.conj()*Vt)
    P=C*np.real(V.conj()*Ul-U.conj()*Vl)
    J=C/2*(np.real(U.conj()*Vt-V.conj()*Ut)+np.imag(U.conj()*Ul+V.conj()*Vl))
    Om=-C*np.real(U.conj()*V)/R
    pr=C*np.real(h.conj()*gp-g.conj()*hp)/(R*R*b*b)
    ji=C*np.imag(g.conj()*gp+h.conj()*hp)/(R*R*b*b)
    den=pr+2*Om+C*m*(abs(U)**2-abs(V)**2)
    errs=np.maximum(errs,[np.max(abs(D)),radial,abs(P-pr),abs(J-ji),abs(rho-den),abs(Om+C*np.real(g.conj()*h)/(R**3*b))])
assert max(errs)<4e-12
print(json.dumps({"cases":3500,"max_abs_errors":dict(zip(["Clifford_contract","Hilbert_radial_connection","P","J","rho","P_ang"],errs.tolist()))},indent=2))
