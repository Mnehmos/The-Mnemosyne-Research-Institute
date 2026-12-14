"""CP168 two-mode conversion, reduced state, finite-budget falsifiers."""
import json
import math
import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

NMAX=58
nn=np.arange(NMAX)
A=np.sqrt(nn[:,None]*nn[None,:])
NA=np.broadcast_to(nn[:,None],A.shape)
NB=NA.T

def pure(c,theta):
    p=float(np.sum(abs(c)**2*np.sin(theta*A)**2))
    c0=c*np.cos(theta*A)
    c1=np.zeros(c.shape,dtype=complex)
    c1[:-1,:-1]=-1j*np.sin(theta*A[1:,1:])*c[1:,1:]
    off=np.vdot(c0,c1)
    assert abs(np.vdot(c0,c0).real+p-1)<1e-12
    p2=np.vdot(c1,c1).real
    assert abs(p-p2)<1e-12 and abs(off)**2<=p*(1-p)+1e-12
    init=float(np.sum(abs(c)**2*(NA+NB)))
    outgoing=float(np.sum((abs(c0)**2+abs(c1)**2)*(NA+NB)))
    assert abs(init-outgoing-2*p)<1e-12
    gamma=np.sum(c[:-1,:-1].conj()*A[1:,1:]*c[1:,1:])
    product=float(np.sum(abs(c)**2*NA*NB))
    return dict(P=p,coherence=float(abs(off)),gamma=float(abs(gamma)),product=product,
                total_occupation=init,norm=float(np.vdot(c,c).real),energy_residual=float(init-outgoing-2*p))

def inputs(n):
    fact=np.array([math.lgamma(int(j)+1) for j in nn])
    v=np.exp((nn*np.log(n)-fact-n)/2)
    prod=v[:,None]*v[None,:]
    cor=np.diag(np.sqrt((n/(n+1))**nn/(n+1)))
    return [prod/np.linalg.norm(prod),cor/np.linalg.norm(cor)]

def independent():
    # Small independent full matrix, same initial state as block comparison.
    n=4
    b=np.diag(np.sqrt(np.arange(1,n)),1)
    B=np.kron(b,b)
    H=np.block([[np.zeros_like(B),B.T],[B,np.zeros_like(B)]])
    U=expm(-1j*.27*H)
    g=np.random.default_rng(168)
    c=g.normal(size=(n,n))+1j*g.normal(size=(n,n)); c/=np.linalg.norm(c)
    p,q=(U@np.r_[c.flatten(),np.zeros(n*n)]).reshape(2,n,n)
    cf=np.zeros_like(A,dtype=complex);cf[:n,:n]=c
    row=pure(cf,.27)
    return [float(abs(np.vdot(q,q).real-row['P'])),float(abs(abs(np.vdot(p,q))-row['coherence']))]

if __name__=='__main__':
    n=.2
    phase=[]
    for th in [.3,.1,.03,.01,.001]:
        co,sq=[pure(c,th) for c in inputs(n)]
        phase.append(dict(theta=th,product_coherent=co,two_mode_squeezed=sq,phase_twirled_P=sq['P'],phase_twirled_coherence=0.))
        assert abs(sq['gamma']-math.sqrt(n*(n+1)))<1e-12
        assert abs(sq['product']-(2*n*n+n))<1e-12
    x0=brentq(lambda x:math.tan(x)-2*x,.6,1.55)
    b=math.sin(x0)**2/x0
    rare=[]
    for th in [.3,.1,.03,.01,.003,.001,.0003,.0001]:
        j=round(x0/th); prob=n/j
        pred=prob*math.sin(th*j)**2
        assert pred<=b*n*th+1e-14
        rare.append(dict(theta=th,occupation=j,weight=prob,P=pred,fraction_of_bound=pred/(b*n*th),coherence=0.))
    err=independent()
    assert max(err)<1e-12
    print(json.dumps(dict(mean_per_beam=n,x_max=x0,sharp_asymptotic_slope=b,
        phase_comparison=phase,rare_mix=rare,independent_full_matrix_errors=err),indent=2))
