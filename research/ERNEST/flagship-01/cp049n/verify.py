"""Independent CP049N reproduction plus optimization at fixed smeared density."""
import csv
import numpy as np
from cp048_reference import Packet,q

def b(z):return np.exp(1-1/(1-z*z))
def stress(c,P,t,r):
    hold=P.c
    P.c=np.where(P.mask,c[0],c[1])*abs(hold)/np.array([i if v else j for v in P.mask])
    try: return P.stress(t,r)
    finally: P.c=hold
def pauli(M):
    return np.trace(M).real/2,np.array([M[0,1].real,-M[0,1].imag,(M[0,0]-M[1,1]).real/2])
def minimum(M,D):
    a,m=pauli(M); d,n=pauli(D); nh=n/np.linalg.norm(n)
    c=-d/np.linalg.norm(n)
    if c>1: return np.nan
    if -m@nh/np.linalg.norm(m)>=c:return a-np.linalg.norm(m)
    return a+c*(m@nh)-np.sqrt(1-c*c)*np.linalg.norm(m-(m@nh)*nh)
def binary(s):
    return np.array([[s[0],(s[2]-s[0]-s[1]+1j*(s[0]+s[1]-s[3]))/2],
        [(s[2]-s[0]-s[1]-1j*(s[0]+s[1]-s[3]))/2,s[1]]])
def window(P,r0,lu,lv,n):
    x,w=q(-1,1,n)
    u=-r0+lu*x[:,None]; v=r0+lv*x[None,:]
    r,t=(v-u)/2,(v+u)/2
    ww=r*np.outer(w*b(x),w*b(x));ww/=ww.sum()
    Q=[]
    for c in ([1,0],[0,1],[1,1],[1,1j]):
        s=stress(c,P,t,r)
        Q.append(np.sum(s*ww,axis=(1,2)))
    D,Pr,J,_=map(binary,np.array(Q).T)
    return D, [D+Pr+2*J,D+Pr-2*J,2*(D+Pr)]
def bounds(M,D,c):
    d=np.array([-c[1],c[0]])
    mean=np.vdot(c,M@c).real
    off=abs(np.vdot(d,M@c))
    l,h=np.linalg.eigvalsh(M)
    a=minimum(M,D)
    assert mean<0 and np.vdot(c,D@c).real>0 and l<a<=mean<0<h
    assert abs(off**2-(h-mean)*(mean-l))<1e-13
    return [mean,np.vdot(c,D@c).real,np.sqrt(2)*(-mean)/off,a,np.sqrt(2)*(-a)/np.sqrt((h-a)*(a-l))]

P=Packet(100)
i,j=[np.sqrt(np.dot(P.w[z],P.c[z]**2)) for z in (P.mask,~P.mask)]
c=np.array([i,-j])
X,Y=[np.array([np.dot(P.w[z]*P.N[z]*P.E[z]**k,abs(P.c[z]))/f for z,f in ((P.mask,i),(~P.mask,j))]) for k in (0,1)]
D=(np.outer(X,Y)+np.outer(Y,X))/2
K=4*D-np.outer(X,X)
with open("results.csv","w",newline="") as f:
    w=csv.writer(f)
    w.writerow(["window","r","Lu","Lv","mean_common_units","density_common_units","witness_SNR_ceiling","neg_mean_infimum","all_mixture_SNR_ceiling"])
    w.writerow(["center",0,0,0,*bounds(K,D,c)])
    for R,U,V in ((.1,.05,.035),(.1,.1,.035),(.1,.15,.035),(.15,.19,.05)):
        D0,K0=window(P,R,U,V,44)
        D,K=window(P,R,U,V,62)
        for tag,S0,S in zip(("ingoing","outgoing","sum"),K0,K):
            out=bounds(S,D,c); control=bounds(S0,D0,c)
            assert max(abs(np.array(out)-control))<1e-10
            w.writerow([tag,R,U,V,*out])
