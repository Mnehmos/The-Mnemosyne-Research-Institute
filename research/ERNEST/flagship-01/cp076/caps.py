"""Spin-twirled Wick Pauli ratio, sharp flavor-diagonal and safe coherent cap."""
import json
import numpy as np
from scipy.optimize import minimize_scalar
from pauli import moments
from wick import ops,wick
from source_cp065 import beta

def kinematics(m,N):
    eta=moments(m);s2=1-eta*eta;k=2*N-1
    if eta==0:
        z=0.;v=3+k
    elif eta>=2*k/(3+2*k):
        z=1.;v=3*(1+eta)
    else:
        aa=s2/np.sqrt(1-(1+3/k)*eta*eta)
        z=(aa-1)/eta
        v=3*aa+k*s2*(1-z*z)/aa
    assert -1-1e-11 <= z <= 1+1e-11,(m,N,eta,k,z)
    sharp=v/(4*N)
    safe=s2/(1+np.sqrt(s2))+3*(1+eta)/(4*N)
    return sharp,(sharp if N==1 else safe),z

def universal(m):
    # N=1 exact; N>=2 safe bound decreases with N at fixed zeta.
    return max(kinematics(m,1)[0],kinematics(m,2)[1])

def checks():
    rng=np.random.default_rng(76012);out=[]
    for m in (0.,.01,.25,1.,4.,40.):
      eta=moments(m);s2=1-eta**2
      for N in (1,2,4):
        Q,*_=ops(N)
        c=1/(12*np.pi**2)
        W=c*(np.eye(4)+eta*beta)
        SD=np.sqrt(W.diagonal().real);large=np.tile(SD,N)
        sharp,safe,z=kinematics(m,N);b=2*N-1
        opt=minimize_scalar(lambda u:-(3*(1+eta*u)+b*s2*(1-u*u)/(1+eta*u)),bounds=(-1,1),method='bounded')
        tv=max(-opt.fun,3*(1+eta),3*(1-eta),2*(1+2*eta**2))/(4*N)
        assert abs(tv-sharp)<2e-12
        v=np.array([np.sqrt((1+z)/2),np.sqrt((1-z)/2)])
        a=(np.sqrt(c*np.array([1+eta,1-eta]))*v)
        M=np.kron(np.eye(N),np.kron(np.outer(a,a),np.eye(2)))
        C=wick(M,Q)[0];dens=np.trace(M).real;fulln=4*N*c
        assert abs(C/(dens*fulln)-sharp)<2e-13
        rmax=0.;error=0.;offdiag=0.
        for j in range(140):
            M=rng.normal(size=(4*N,4*N))+1j*rng.normal(size=(4*N,4*N))
            V,_=np.linalg.qr(M)
            Y=(V*rng.random(4*N))@V.conj().T
            F=(large[:,None]*Y)*large
            cz=wick(F,Q)[0];n=np.trace(F).real
            F0=np.einsum('asbs->ab',F.reshape(2*N,2,2*N,2))/2
            iso=np.kron(F0,np.eye(2))
            ct=wick(iso,Q)[0]
            offdiag=max(offdiag,cz-ct)
            xx=np.kron(np.eye(N),np.array([[0.,1.],[1.,0.]]))
            pred=4*np.trace(xx@F0).real**2+2*(3*np.trace(F0@F0).real-np.trace(F0@xx@F0@xx).real)
            error=max(error,abs(ct-pred))
            rmax=max(rmax,cz/(n*fulln),ct/(n*fulln))
        assert offdiag<1e-14 and rmax<=safe+1e-12 and error<1e-13
        out.append(dict(m=m,num_species=N,eta=eta,sharp_flavor_diagonal_fraction=sharp,
                        safe_flavor_coherent_fraction=safe,realized_fraction=C/(dens*fulln),z_opt=z,
                        numeric_rank_envelope=tv,random_max_fraction=rmax,max_spin_twirl_violation=offdiag,reduced_expression_error=error))
    return out
if __name__=='__main__':
 print(json.dumps(dict(cases=checks(),universal_m025=universal(.25)),indent=2))
