"""P4-05: Monte Carlo evaluation of the two-function trial (polar cap theta<delta, band |cos theta|<1/2) for the
limit operator J_gamma (kernel (1/2)(A+A\x27)sqrt(AA\x27)|n-n\x27|^-gamma). Proof of Thm 6(b) needs det<0 only as delta->0;
this shows at which delta the sign change is already visible. Output printed (gamma, delta, det sign, 2x2 lam_min)."""
import numpy as np
rng=np.random.default_rng(1)
def samp_cap(n,d):  # uniform on cap theta<d
    u=rng.random(n); ct=1-u*(1-np.cos(d)); ph=2*np.pi*rng.random(n); st=np.sqrt(1-ct**2)
    return np.stack([st*np.cos(ph),st*np.sin(ph),ct],1), 2*np.pi*(1-np.cos(d))
def samp_band(n):
    ct=rng.uniform(-.5,.5,n); ph=2*np.pi*rng.random(n); st=np.sqrt(1-ct**2)
    return np.stack([st*np.cos(ph),st*np.sin(ph),ct],1), 2*np.pi*1.0
def J(x,y,g):
    A=(1-x[:,2])/2; B=(1-y[:,2])/2; d=np.linalg.norm(x-y,axis=1)
    return 0.5*(A+B)*np.sqrt(A*B)*d**(-g)
def el(sx,sy,g,n=2_000_000):
    x,ax=sx(n); y,ay=sy(n); return np.mean(J(x,y,g))*ax*ay
for g in [0.5,1.0,1.5,1.9]:
    for d in [0.05,0.1,0.2,0.4]:
        cap=lambda n,d=d: samp_cap(n,d)
        a=el(cap,cap,g); b=el(cap,samp_band,g); D=el(samp_band,samp_band,g)
        nN=2*np.pi*(1-np.cos(d)); nF=2*np.pi
        # generalized 2x2 with Gram diag(nN,nF) (indicators orthogonal)
        M=np.array([[a/nN, b/np.sqrt(nN*nF)],[b/np.sqrt(nN*nF), D/nF]])
        print(g,d,'det sign',np.sign(a*D-b*b),'lam_min',np.linalg.eigvalsh(M)[0])
