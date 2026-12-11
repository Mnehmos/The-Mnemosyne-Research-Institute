"""Numerical audit of the projected Cooper kernel. Requires Python 3 and NumPy."""
import csv
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss

pauli = np.array([[[0,1],[1,0]], [[0,-1j],[1j,0]], [[1,0],[0,-1]]])
I = np.eye(2)
gamma5 = np.kron(pauli[0],I)
sigma4 = [np.kron(I,s) for s in pauli]
V = 2*(np.kron(gamma5,gamma5) - sum(np.kron(s,s) for s in sigma4))
P = np.kron(np.kron(pauli[2],I),np.kron(pauli[2],I))
X = np.eye(16).reshape(4,4,4,4).transpose(1,0,2,3).reshape(16,16)
assert np.linalg.norm(X@V-V@X)<1e-13 and np.linalg.norm(P@V-V@P)<1e-13

def gram(A,D,n,nphi,rot):
    G = np.zeros((16,16),complex)
    z,w = leggauss(n)
    for zz,ww in zip(z,w):
        for phi in np.arange(nphi)*2*np.pi/nphi:
            xy = np.sqrt(1-zz*zz)
            v = rot @ [xy*np.cos(phi),xy*np.sin(phi),zz]
            sig = np.einsum('i,ijk->jk',v,pauli)
            K = np.kron(np.vstack([np.sqrt(A)*I,np.sqrt(D)*sig]),
                        np.vstack([np.sqrt(A)*I,-np.sqrt(D)*sig]))
            G += ww/(2*nphi)*(K@K.conj().T)
    return G

rng = np.random.default_rng(14020)
rot,_ = np.linalg.qr(rng.normal(size=(3,3)))
rows = []
for x in [0.,.01,.25,1.,4.,1000.,np.inf]:
    A = (1+1/np.hypot(1,x))/2
    D = 1-A
    G = gram(A,D,4,8,np.eye(3))
    assert np.allclose(G,gram(A,D,8,16,rot),atol=1e-13,rtol=0)
    assert np.linalg.norm(X@G-G@X)<1e-13 and np.linalg.norm(P@G-G@P)<1e-13
    def diagonalize(G,flavor,parity):
        Pi = (np.eye(16)-flavor*X)@(np.eye(16)+parity*P)/4
        ev,U = np.linalg.eigh(Pi@G@Pi)
        W = U[:,ev>1e-13]*np.sqrt(ev[ev>1e-13])
        return np.linalg.eigvalsh(W.conj().T@V@W)
    labels = {
        (+1,+1):[6*(A*A+D*D)+4*A*D],
        (-1,+1):[-2*(A*A+D*D+2*A*D/3)]*3,
        (+1,-1):[-16*A*D/3]*3+[16*A*D],
        (-1,-1):[]}
    for (flavor,parity),ref in labels.items():
        values = diagonalize(G,flavor,parity)
        values = values[abs(values)>1e-11]
        ref = np.array([v for v in ref if abs(v)>1e-11])
        assert len(values)==len(ref)
        err = max(abs(values-ref),default=0.)
        assert err<1e-12
        rows.append([x,flavor,parity,len(values),';'.join(f'{v:.12g}' for v in values),err])
out = Path(__file__).with_name('cp020_results.csv')
with out.open('w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['p_over_m','flavor_swap','parity','nonzero_rank','eigenvalues_over_C','max_error_over_C'])
    w.writerows(rows)
print(f'{len(rows)} sector checks; max absolute eigenvalue error {max(r[-1] for r in rows):.3g} C')
