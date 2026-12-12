import json
import itertools
import numpy as np
from scipy.special import roots_legendre
from scipy.integrate import quad
from scipy.linalg import eigh
from packets_cp084 import analytical as cp084_matrix

C=1/(4*np.pi**2)
CN=C*2**.75/(3*np.pi**.25)
CP=C*2*np.pi**.25/np.sqrt(30)
CT=CN+CP

def car_words(state,word):
    amp=1
    for i,cre in reversed(word):
        ib=1<<i
        if bool(state&ib)==cre:return 0,0
        amp*=(-1)**((state&(ib-1)).bit_count())
        state^=ib
    return state,amp

def lift(ne,np_,Ke,Kp,Kx,aa,bb):
    n=ne+np_
    H=np.zeros((1<<n,1<<n),complex)
    pu=np.zeros(1<<n)
    for s in range(1<<n):
        pu[s]=sum(bb[i] for i in range(n) if s&(1<<i))
    def add(w,c):
        for s in range(1<<n):
            u,z=car_words(s,w)
            if z:H[u,s]+=c*z
    for off,K in [(0,Ke),(ne,Kp)]:
        for i,j in np.ndindex(K.shape):add(((i+off,True),(j+off,False)),K[i,j])
    for i,j in np.ndindex(Kx.shape):
        add(((i,True),(j+ne,True)),Kx[i,j])
        add(((j+ne,False),(i,False)),Kx[i,j].conjugate())
    assert np.max(abs(H-H.conj().T))<1e-14
    return H,pu

def quad_checks():
    results=[]
    for L in [.15,.5,1.,3.,9.]:
        h2=(2*L**2/np.pi)**.5
        q=quad(lambda y:y**3*h2*np.exp(-2*L**2*y*y)/3,0,np.inf,epsabs=1e-11)[0]
        q0=np.sqrt(2/np.pi)/(24*L**3)
        assert abs(q/q0-1)<2e-10
        for S in [.2,1.,7.]:
            j=quad(lambda x:x**5*np.exp(-L**2*x*x),0,np.inf,epsabs=1e-11)[0]
            k=quad(lambda x:np.exp(-S**2*x*x),0,np.inf,epsabs=1e-11)[0]
            h=quad(lambda x:x*(1-x)*(2*x-1)**2,0,1)[0]
            v=j*k*h
            v0=np.sqrt(np.pi)/(60*L**6*S)
            assert abs(v/v0-1)<1e-9
            results.append([L,S,q,q0,v,v0])
    return results

def finite_controls():
    rng=np.random.default_rng(8504)
    output=[]
    for k in range(40):
        lv,lu=np.exp(rng.uniform(-1,1,2))
        V=rng.uniform(.07,1.5,size=(8,2))
        a=V[:,0]/lv;b=V[:,1]/lu
        weights=rng.uniform(.0002,.004,size=8)/(lv*lu)
        dt=lambda p,q,sign:np.exp(-.5*((lv*(p[:,None]+sign*q[None,:]))**2))
        ga=dt(a,a,-1);gb=np.exp(-.5*(lu*(b[:,None]-b[None,:]))**2)
        same=C*np.sqrt(a[:,None]*a[None,:]*weights[:,None]*weights[None,:])*(a[:,None]+a[None,:])*ga*gb
        e,p=slice(0,4),slice(4,8)
        pair=C*np.sqrt(a[e,None]*a[None,p]*weights[e,None]*weights[None,p])*(a[e,None]-a[None,p])
        pair*=dt(a[e],a[p],1)*np.exp(-.5*(lu*(b[e,None]+b[None,p]))**2)
        # Finite CAR operator on two independent particle/antiparticle groups.
        H,Pu=lift(4,4,same[e,e],same[p,p],pair,a,b)
        eps=.1
        es,VV=eigh(H+eps*np.diag(Pu),subset_by_index=[0,0])
        v=VV[:,0]
        ene=float(np.dot(abs(v)**2,Pu))
        stress=float(np.vdot(v,H@v).real)
        bound=CT*np.sqrt(ene/lu)/lv**3
        assert stress>=-bound-1e-12
        # Boost v'=exp(y)v, u'=exp(-y)u. Stress is covariant subscript vv.
        y=float(rng.uniform(-4,4));c=np.exp(y)
        boost=CT*np.sqrt(ene*c/(lu/c))/(lv*c)**3
        assert abs(boost*c*c-bound)<1e-12
        output.append(dict(lv=lv,lu=lu,P_u=ene,stress=stress,bound=-bound,
                           ratio=-stress/bound if bound else 0.))
    return output

def gaussian_rule(lo,hi,n):
    x,w=roots_legendre(n);return lo+(x+1)*(hi-lo)/2,w*(hi-lo)/2

def crossbin(I,J,B):
    a,wa=gaussian_rule(*I,24);a2,wa2=gaussian_rule(*J,24)
    b,wb=gaussian_rule(*B,24)
    aa=np.sqrt(a[:,None]*a2[None,:])*(a[:,None]-a2[None,:])
    L=wa@(aa*np.exp(-(a[:,None]+a2[None,:])**2/2))@wa2
    K=wb@np.exp(-(b[:,None]+b[None,:])**2/2)@wb
    return float(C*L*K/np.sqrt((I[1]-I[0])*(J[1]-J[0]))/(B[1]-B[0]))

def benchmarks():
    q=float(np.array([3,-1])@cp084_matrix(24)@np.array([3,-1])/10)
    high=[]
    for n in [1,4,16,256,8192,2**22]:
        pu=2*n+n*n/2
        high.append([n,pu,n*q,-n*q/np.sqrt(pu)])
    I=(.099,.101);J=(.299,.301);B=(.05,.15)
    P=crossbin(I,J,B)
    assert abs(P)>1e-10
    # An explicit two-mode Bogoliubov state: |0> + eta b^dag d^dag |0>.
    e=cp084_matrix(24)
    # Rescale diagonal number-mode entries to b interval B.
    bb,wb=gaussian_rule(*B,16)
    bd=wb@np.exp(-(bb[:,None]-bb[None,:])**2/2)@wb/(B[1]-B[0])
    z,w=gaussian_rule(0,1,16);bd0=w@np.exp(-(z[:,None]-z[None,:])**2/2)@w
    diag=float((e[0,0]+e[1,1])*bd/bd0)
    low=[]
    for t in [1e-1,1e-2,1e-3,1e-5]:
        pocc=t*t/(1+t*t)
        pu=pocc*(B[0]+B[1])
        S=diag*pocc-2*abs(P)*t/(1+t*t)
        assert S>=-CT*np.sqrt(pu)
        low.append([t,pu,S,-S/np.sqrt(pu)])
    return dict(high=high,asymptotic_high=-q*np.sqrt(2),low=low,crossbin=P,
                asmyptotic_low=2*abs(P)/np.sqrt(B[0]+B[1]))

if __name__=='__main__':
    out=dict(CN=CN,CP=CP,CT=CT,quadratures=quad_checks(),finite=finite_controls(),benchmarks=benchmarks())
    print(json.dumps(out,indent=2))
