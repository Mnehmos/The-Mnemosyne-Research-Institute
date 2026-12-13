#!/usr/bin/env python3
import json
import numpy as np
from numpy.polynomial.legendre import leggauss

def check(n=8,az=16):
    pauli=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
    I=np.eye(2)
    g5=np.kron(pauli[0],I)
    sigma=[np.kron(I,s) for s in pauli]
    # Correct microscopic sign: CP065 L_int=+g A^2, so Hamiltonian is -g:A^2:.
    V=-2*(np.kron(g5,g5)-sum(np.kron(s,s) for s in sigma))
    parity=np.kron(np.kron(pauli[2],I),np.kron(pauli[2],I))
    swap=np.eye(16).reshape(4,4,4,4).transpose(1,0,2,3).reshape(16,16)
    gram=np.zeros((16,16),complex)
    z,w=leggauss(n)
    for zo,wo in zip(z,w):
        for a in np.arange(az)*2*np.pi/az:
            v=np.array([np.sqrt(1-zo*zo)*np.cos(a),np.sqrt(1-zo*zo)*np.sin(a),zo])
            s=np.einsum('i,ijk->jk',v,pauli)
            K=np.kron(np.vstack([I,s]),np.vstack([I,-s]))/2
            gram+=wo/(2*az)*(K@K.conj().T)
    res={}
    for f,p,ref in [(1,1,[-4]),(1,-1,[-4]+[4/3]*3),(-1,1,[4/3]*3),(-1,-1,[])]:
        B=(np.eye(16)-f*swap)@(np.eye(16)+p*parity)/4
        d,U=np.linalg.eigh(B@gram@B)
        B=U[:,d>1e-10]*np.sqrt(d[d>1e-10])
        e=np.linalg.eigvalsh(B.conj().T@V@B); e=e[abs(e)>1e-10]
        assert len(e)==len(ref) and np.allclose(e,ref,rtol=0,atol=1e-12)
        res[f'flavor{f:+d}, parity{p:+d}']=e.tolist()
    return res

if __name__=='__main__':
    print(json.dumps({"angular_coarse":check(4,8),"angular_refined":check()},indent=2))
