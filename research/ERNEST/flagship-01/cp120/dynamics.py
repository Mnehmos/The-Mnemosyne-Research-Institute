#!/usr/bin/env python3
import json
from math import sqrt, pi, exp, log
import numpy as np
from scipy.linalg import svdvals
from numpy.polynomial.legendre import leggauss
from frozen import segments

def universal(zeta,N):
    u=3*zeta/(2*pi*N)
    return exp(-log(1-u)+6/sqrt(6)*sqrt(3/(2*pi))*sqrt(zeta)/
               (N*(1-u)*sqrt(1-2*zeta/(3*pi*N))))

def gain(zeta,N,L,q,y0,n,steps):
    pts,w=leggauss(n)
    a=[]; b=[]
    for t0,t1,*_ in segments(q,L):
        t0,t1=float(t0),float(t1)
        a.extend(t0+(t1-t0)*(pts+1)/2)
        b.extend(w*(t1-t0)/2)
    t=np.array(a); s=np.sign(t)
    sig=1+t; d=np.minimum(np.minimum(q,abs(t)),np.maximum(L-sig,0))
    mu=(sig*sig-q*q)*d/(2*q)
    v=np.sqrt(np.array(b)*mu); sv=s*v; j=v@sv
    W=2*abs(t)+2; D=2*t
    p=sqrt(zeta/N)/L; c=p*p/(3*pi)
    clock=sqrt(3*pi/(2*N))/p
    u0=sqrt(1/y0**2-c); u1=sqrt(1-c)
    dt=clock*(u0-u1)/steps; phase=np.exp(-1j*D*dt/2)
    M=np.eye(len(t),dtype=complex)
    for i in range(steps):
        y2=1/((u0+(u1-u0)*(i+.5)/steps)**2+c)
        k=-6/pi*p*p*y2
        vM=v@(phase[:,None]*M)
        M=phase[:,None]**2*M+(phase*sv)[:,None]*vM*(np.expm1(-1j*dt*k*j)/j if j else -1j*dt*k)
    g=svdvals(np.sqrt(W[:,None]/W)*M)[0]
    plain=svdvals(M)[0]
    J=np.max(abs((M.conj().T*s)@M-np.diag(s)))
    assert g<=universal(zeta,N)+1e-9 and J<1e-9
    if q>=1:
        assert abs(plain-1)<2e-10
    return dict(zeta=zeta,N=N,L=L,q=q,n=n,steps=steps,gain=g,plain=plain,
                indefinite_residual=J,universal=universal(zeta,N))

def chiral_check():
    rng=np.random.default_rng(120)
    sx=np.array([[0,1],[1,0]])
    sy=np.array([[0,-1j],[1j,0]])
    sz=np.array([[1,0],[0,-1]])
    s=np.array([sx,sy,sz]); I=np.eye(2)
    sing=np.array([0.,1.,-1.,0.])/sqrt(2)
    err=[]
    for i in range(1000):
        q=rng.uniform(.002,2.); sig=q+rng.uniform(.001,3.6); d=rng.uniform(-q,q)
        zi=sig*d/q
        r=sqrt((sig*sig-q*q)*(1-(d/q)**2)); phi=rng.uniform(0,2*pi)
        v=np.array([r*np.cos(phi),r*np.sin(phi),zi+q])
        w=np.array([-r*np.cos(phi),-r*np.sin(phi),-zi+q])
        v/=sig+d; w/=sig-d
        assert max(abs(np.linalg.norm(v)-1),abs(np.linalg.norm(w)-1))<1e-12
        for k in [-1,1]:
            P=(I+np.einsum('i,ijk->jk',v,s))/2
            Q=(I+k*np.einsum('i,ijk->jk',w,s))/2
            exact=(sig*sig-q*q)/(2*(sig*sig-d*d)) if k==1 else (q*q-d*d)/(2*(sig*sig-d*d))
            err.append(abs(sing@np.kron(P,Q)@sing-exact))
    assert max(err)<3e-13
    return max(err)

if __name__=='__main__':
    vv=[]
    for z,N,L,q,y in [(.01,1,2,.015,.2),(.01,1,2,.5,.2),(.1,1,4,.03,.2),(.1,1,4,.7,.2),(.1,2,4,.7,.2),(.1,1,4,1.1,.2)]:
        for n,steps in [(12,4096),(20,8192),(28,16384)]:
            vv.append(gain(z,N,L,q,y,n,steps))
    print(json.dumps(dict(chirality_projector_max_error=chiral_check(),dynamics=vv,
                          universal_cases_zeta_N_gain_log10_q=[[z,N,universal(z,N),(1-pi*N/(3*z))/log(10)] for z in [.01,.1,1.] for N in [1,10]]),
                     indent=2))
