"""CP169: elastic support optimization and fermion threshold unitarity cut."""
import json
import math
import numpy as np
from scipy.optimize import differential_evolution
from scipy.special import gamma
from numpy.polynomial.legendre import leggauss
m=1.
M=.75
K=math.sqrt(m*m-M*M)
d=.15
emax=math.hypot(M,K+d)
same_lower=K-d-emax*d/M
opp_lower=math.sqrt((K-d)**2-d*d)-d

def lowest(x,op):
    z,b,cos1,cos2,phi=x
    pa=np.array([z*np.sqrt(1-cos1*cos1),0,K+z*cos1])
    p2=np.array([b*np.sqrt(1-cos2*cos2)*np.cos(phi),
                 b*np.sqrt(1-cos2*cos2)*np.sin(phi),op*K+b*cos2])
    E=np.hypot(M,np.linalg.norm(pa))+np.hypot(M,np.linalg.norm(p2))
    P=np.linalg.norm(pa+p2)
    s=E*E-P*P
    ep=E/2-P/2*np.sqrt(max(1-4*M*M/s,0))
    return np.sqrt(max(ep*ep-M*M,0))

def kinematic():
    rows=[]
    bounds=[(0,d),(0,d),(-1,1),(-1,1),(0,np.pi)]
    for op,cert in [(1,same_lower),(-1,opp_lower)]:
        for seed in [169,617,23]:
            f=differential_evolution(lambda x:lowest(x,op),bounds,tol=5e-9,seed=seed,
                                     popsize=14,maxiter=500,polish=True)
            assert f.fun>=cert-1e-9
            rows.append(dict(cap=op,seed=seed,certified_lower=cert,numerical_minimum=f.fun,angles=f.x.tolist()))
    return rows

def unit(n):
    t,w=leggauss(n);p=2*np.pi*(np.arange(n)+.5)/n
    x,y=np.meshgrid(t,p,indexing='ij')
    u=np.stack([np.sqrt(1-x*x)*np.cos(y),np.sqrt(1-x*x)*np.sin(y),x],axis=-1).reshape(-1,3)
    return u,np.repeat(w/(2*n),n)
def vec(p,relative,axis,E,k):
    A=2*E*E-M*M
    v=p*(relative@axis)
    return -2*p*relative+(8*m*k*k*v/(A*A-(2*k*v)**2))[:,None]*(E*axis-v[:,None]*p*relative/(E+m))
def optical():
    a0=np.array([0,0,1.]);out=[]
    r=M**4/(2*m*m-M*M)**2
    for n in [24,48,96]:
        dirs,w=unit(n)
        for c in [0.,.6,1.]:
            a1=np.array([np.sqrt(1-c*c),0,c])
            pred=16*m*m/(3*np.pi)*(1+2*r+(1-r)**2*c*c)
            for p in [.03,.01,.003,.001]:
                E=np.hypot(m,p);k=np.sqrt(E*E-M*M);beta=p/E
                v=vec(p,dirs,a0,E,k);u=vec(p,dirs,a1,E,k)
                # CP166 M =4*m*spin-dot-V, spin sum in a product =32*m²*(V·U).
                cut=np.sum(w*np.sum(v*u,axis=1))*32*m*m*beta/(8*np.pi)
                obs=cut/(p*p*beta)
                assert abs(obs/pred-1)<8*p*p, (obs,pred,p,c)
                out.append(dict(n=n,cos=c,p=p,scaled_cut=obs,pred=pred,error=abs(obs/pred-1)))
    return out

def toy():
    # q integration modeling P saddle decoupled from endpoint s.
    # use threshold variable x=sqrt(s)-2m, exponentially damped x>=0.
    # P kernel e^(-|P|²/2) and local quadratic total-energy expansion.
    vals=[]
    for t in [10,30,100,300,1000]:
        endpoint=gamma(2.5)/(1+1j*t)**2.5
        saddle=(2*np.pi)**1.5/(1+1j*t/2)**1.5
        vals.append(dict(t=t,scaled_magnitude=abs(endpoint*saddle)*t**4))
    return vals

if __name__=='__main__':
    print(json.dumps(dict(M=M,packet_radius=d,K=K,certified_min=min(same_lower,opp_lower),
                          minimum_speed=min(same_lower,opp_lower)/math.hypot(M,min(same_lower,opp_lower)),
                          minima=kinematic(),cuts=optical(),separable_endpoint_comparator=toy()),indent=2))
