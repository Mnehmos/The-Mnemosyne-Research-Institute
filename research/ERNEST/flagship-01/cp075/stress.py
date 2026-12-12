"""Summed Hartree on-shell stress control, arbitrary jets and unequal masses."""
import json
import numpy as np
from source_cp065 import alpha,beta,g5,sigma,ip
id4=np.eye(4,dtype=complex)
mink=np.diag([1.,-1.,-1.,-1.])
G=np.r_[id4[None],-alpha]
def compute(psi,grad,m,g):
    A0=ip(psi,g5,psi).real; A=np.array([ip(psi,s,psi).real for s in sigma])
    A2=A0*A0-A@A
    H0=-1j*sum(a@d for a,d in zip(alpha,grad))+(beta@psi)*m
    H=H0-2*g*(A0*g5-np.einsum('i,ijk->jk',A,sigma))@psi
    dt=-1j*H
    DV=[dt,*grad]
    L=-ip(psi,id4,dt).imag-sum(ip(psi,a,d).imag for a,d in zip(alpha,grad))-ip(psi,beta,psi*m).real+g*A2
    T=np.array([[-.5*(ip(psi,G[i],DV[j]).imag+ip(psi,G[j],DV[i]).imag)-mink[i,j]*L
                 for j in range(4)]for i in range(4)])
    return T,L,A0,A,A2
def audit():
    rng=np.random.default_rng(75123)
    out={k:0. for k in ('L','stress','flux','radial_trace','Ward_vector','Ward_axial')}
    arr=[0,0]
    for i in range(600):
        cols=1+i%7
        def c(*dims):return (rng.normal(size=dims)+1j*rng.normal(size=dims))*.26
        theta=np.sqrt(rng.random(cols))
        U=c(4,cols)*theta
        D=c(3,4,cols)*theta
        M=rng.uniform(.03,3.,cols)
        g=(-1 if i%4==0 else 1)*rng.uniform(.05,3.)
        F,L,A0,A,A2=compute(U,D,M,g)
        arr[int(A2>=0)]+=1
        T0=compute(U,D,M,0.)[0]
        Δ=F-T0
        def r(k,x):out[k]=max(out[k],float(np.max(abs(x))))
        r('L',L+g*A2)
        r('stress',Δ+g*A2*np.eye(4));r('flux',Δ[0,1:])
        d=rng.normal(size=3);d/=np.linalg.norm(d)
        r('radial_trace',Δ[0,0]-d@Δ[1:,1:]@d)
        H0=-1j*sum(a@v for a,v in zip(alpha,D))+(beta@U)*M
        H=H0-2*g*(A0*g5-np.einsum('i,ijk->jk',A,sigma))@U
        t=-1j*H
        r('Ward_vector',2*(ip(U,id4,t).real+sum(ip(U,a,d).real for a,d in zip(alpha,D))))
        r('Ward_axial',2*(ip(U,g5,t).real+sum(ip(U,s,d).real for s,d in zip(sigma,D)))-(2j*ip(U,beta@g5,U*M)).real)
    assert max(out.values())<8e-14
    return dict(random_cases=600,spacelike_cases=arr[0],timelike_cases=arr[1],max_residual=out)
if __name__=='__main__':print(json.dumps(audit(),indent=2))
