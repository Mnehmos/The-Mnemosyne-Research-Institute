"""Independent Hilbert tensors, Ward identities and trace/spin controls (+---)."""
import numpy as np, json
eta=np.diag([1,-1,-1,-1]); iz=np.eye(2); zero=np.zeros((2,2))
sigma=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
gam=np.array([np.diag([1,1,-1,-1]),*[np.block([[zero,s],[-s,zero]]) for s in sigma]])
def dot(x,y): return x@eta@y
def sp(p,m):
    return np.sqrt(p[0]+m)*np.vstack((iz,sum(p[i+1]*s for i,s in enumerate(sigma))/(p[0]+m)))
def run(p,k,kp,m,stats):
    pp=p+k-kp; q=pp-p
    u,ub=sp(p,m),sp(pp,m).conj().T@gam[0]
    J=np.einsum('ri,aij,js->ars',ub,gam,u)
    P=pp+p
    D=(np.einsum('ars,b->abrs',J,P)+np.einsum('brs,a->abrs',J,P))/4
    S=np.outer(k,kp)+np.outer(kp,k)-eta*dot(k,kp)
    Str=np.trace(eta@S); Sr=S-eta*Str/2
    C=np.einsum('abrs,ab->rs',D,eta@Sr@eta)
    simple=dot(P,k)*np.einsum('a,ars->rs',eta@k,J)
    v=(np.abs(C)**2).sum()/2
    ex=4*dot(P,k)**2*dot(p,k)*dot(pp,k)
    norm=lambda a: np.max(np.abs(a))
    err=[norm((eta@q)@S)/(1+norm(S)*norm(q)),
         norm(np.einsum('a,abrs->brs',eta@q,D))/(1+norm(D)*norm(q)),
         norm(C-simple)/(1+norm(C)),abs(v-ex)/(1+abs(ex)),
         abs(dot(pp,pp)-m*m)/(1+p[0]**2+k[0]**2)]
    stats[:]=np.maximum(stats,err)
    return [float(dot(q,q)),float(C[0,0].real),float(v),float(ex)]
rng=np.random.default_rng(5214); stats=np.zeros(5); lo=1e30
for _ in range(2500):
    m,E=np.exp(rng.uniform(-2,2,2))
    n=rng.normal(size=3); n/=np.linalg.norm(n)
    v=rng.normal(size=3); v/=np.linalg.norm(v)
    Ep=E/(1+E/m*(1-n@v))
    res=run(np.array([m,0,0,0]),E*np.r_[1,n],Ep*np.r_[1,v],m,stats)
    assert res[0]<0 and res[2]>0
p,p1=.4,1.25; e,e1=np.hypot(1,p),np.hypot(1,p1); w=((p1-p)+(e1-e))/2; wp=((p1-p)-(e1-e))/2
axis=run(np.array([e,0,0,p]),w*np.array([1,0,0,1]),wp*np.array([1,0,0,-1]),1,stats)
assert max(stats)<1e-11
print(json.dumps(dict(random_cases=2500,max_scaled_errors=stats.tolist(),omega=w,omega_prime=wp,tensor_example=axis,
                      abs_amplitude_over_G=abs(axis[1]*8*np.pi/axis[0])),indent=2))
