"""Two j=1/2 parity channels with one-particle occupations <=1 per magnetic mode.
Units Lambda=G=1, m=mu. Finite-rank trace is per species, with magnetic factor 2.
"""
import json
import numpy as np
from scipy.special import roots_legendre
from scipy.linalg import eigh
from scipy.optimize import minimize_scalar

def mats(R,mu,p,w):
    E=np.hypot(p,mu)
    alpha=np.sqrt((1+mu/E)/2);beta=np.sqrt((1-mu/E)/2)
    S=np.sin(R*p);T=np.sinc(R*p/np.pi)-np.cos(R*p)
    u=np.sqrt(w)/(2*np.pi)
    G=[]
    for k in (0,1):
        A,B=(alpha,beta) if k==0 else (beta,alpha)
        K=np.array([A*S,B*T])*u
        Q=np.array([[(1-2*k)*mu,1/R],[1/R,-(1-2*k)*mu]])
        G.append((K,Q))
    return G

def sharp(R,mu,n=160,check=False):
    p,w=roots_legendre(n);p=(p+1)/2;w=w/2
    vals=[]
    for K,Q in mats(R,mu,p,w):
        M=K@K.T
        E,V=eigh(M)
        B=(V*np.sqrt(np.maximum(E,0)))@V.T
        lam=eigh(B@Q@B,eigvals_only=True)
        val=16*np.pi*sum(np.maximum(lam,0))
        vals.append(float(val))
        if check:
            W,U=np.linalg.qr(K.T,mode='reduced')
            Y=U@Q@U.T;vp,vec=eigh(Y)
            assert abs(val-16*np.pi*sum(np.maximum(vp,0)))<1e-12
            # Reconstruct the saturated Pauli covariance on the positive local modes.
            _v=W@vec[:,-1]
            assert abs(np.dot(_v,_v)-1)<1e-12
            assert abs(_v@K.T@Q@K@_v-max(0.,vp[-1]))<1e-13
            rng=np.random.default_rng(73311)
            # Arbitrary orthonormal occupations in the occupied radial norm;
            # unrelated to kinetic-energy whitened wavefunction normalization.
            for _ in range(15):
                A,_=np.linalg.qr(rng.normal(size=(len(p),4)))
                f=rng.random(4)
                ss=K@A
                z=np.dot(f,np.einsum('ix,ij,jx->x',ss,Q,ss))
                assert 16*np.pi*z <= val+1e-13
    return float(sum(vals))

def analytic(mu):
    kk=np.sqrt(np.sqrt(2)/3)
    return (4/np.pi)*(3*mu+2*np.sqrt(2)*kk)

if __name__=='__main__':
 out=[]
 for mu in (0.,.01,.25,1.,4.):
    r=np.geomspace(.003,450,420)
    fun=np.array([sharp(x,mu,max(160,int(x*.70)+55)) for x in r])
    ids=np.where((fun[1:-1]>fun[:-2])&(fun[1:-1]>fun[2:]))[0]+1
    ee=[]
    for i in ids:
        opt=minimize_scalar(lambda a:-sharp(a,mu,max(225,int(a*.76)+65)),bounds=(r[i-1],r[i+1]),method='bounded')
        ee.append((-opt.fun,opt.x))
    lead=max([*ee,(fun[-1],r[-1])])
    axis_limit=(2/np.pi)*(mu+mu*mu*np.arcsinh(1/mu)) if mu else 0.
    # E piece: 2 parities, alpha²/2 in each oscillatory average; explicit limit.
    vals=[sharp(x,mu,128,True) for x in (.01,.4,2.,5.,8.,15.)]
    assert max(lead[0],max(vals))<analytic(mu)
    far=sharp(1400.,mu,1250)
    assert abs(far-axis_limit)<.003, (mu,far,axis_limit)
    out.append(dict(mu=mu,nodes=len(r),sampled_or_refined_max=lead[0],at_RLambda=lead[1],
                    uniform_bound=analytic(mu),sufficient_NG_Lambda_squared=5/analytic(mu),
                    large_R_exact_limit=axis_limit,far_R1400_numeric=far,finite_controls=vals))
 print(json.dumps(out,indent=2))
