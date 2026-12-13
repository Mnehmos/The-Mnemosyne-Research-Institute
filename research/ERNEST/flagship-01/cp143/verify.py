"""Exact-in-amplitude mode evolution vs first Born and late stress sum."""
import json
import numpy as np
from scipy.integrate import solve_ivp
from numpy.polynomial.legendre import leggauss

def bump(t,T):
    if abs(t)>=T: return 0.
    return np.exp(8*(1-1/(1-(t/T)**2)))

def run(T,eps,N,K,Q,tol=1e-10):
    x,w=leggauss(Q)
    k=(x+1)*K/2
    n=np.arange(1,N+1)[:,None]
    E=np.hypot(k,n)
    weight=n/(np.pi**2)*w*K/2
    def rhs(t,y):
        u,v=y.reshape(2,N,Q)
        # Interaction picture, ordered (+,-), with static H=E*sigma_z.
        dm=n*np.expm1(-eps*bump(t,T))
        d=dm*n/E
        c=-dm*k/E*np.exp(2j*E*t)
        return (-1j*np.array([d*u+c*v,c.conj()*u-d*v])).ravel()
    y=np.array([np.zeros_like(E),np.ones_like(E)],complex).ravel()
    sol=solve_ivp(rhs,(-T,T),y,method='DOP853',rtol=tol,atol=tol/50)
    u,v=sol.y[:,-1].reshape(2,N,Q)
    xg,wg=leggauss(256)
    ft=sum(w*bump(t*T,T)*T*np.cos(2*E*t*T) for t,w in zip(xg,wg))
    born=-1j*eps*n*k/E*ft
    p=abs(u)**2
    def integrate(a): return float(np.sum(weight*a))
    rho=integrate(2*E*p)
    z=integrate(2*k*k/E*p)
    py=integrate(n*n/E*p)
    ts=np.linspace(T, T+5,101)
    null=[rho+z+integrate(2*k*n/E*(np.conj(u)*v*np.exp(2j*E*t)).real) for t in ts]
    return dict(T=T,eps=eps,N=N,K=K,Q=Q,rho=rho,pz_deph=z,pt_deph=py,
        null_deph=rho+z,null_early_min=min(null),t_min=float(ts[np.argmin(null)]),
        born_relerr=integrate(E*abs(u-born)**2)**.5/integrate(E*abs(born)**2)**.5,
        norm_error=float(np.max(abs(abs(u)**2+abs(v)**2-1))),trace_error=abs(rho-z-2*py))

if __name__=='__main__':
    rows=[run(3,e,5,12,48) for e in (.08,.04,.02,.01,.005)]
    rows += [run(3,.02,8,20,104),run(3,.02,12,32,152),run(3,.02,12,32,208,2e-12),run(5,.02,8,20,104)]
    assert abs(rows[0]['born_relerr']/rows[1]['born_relerr']-2)<.3
    assert max(r['norm_error'] for r in rows)<1e-8
    assert max(r['trace_error'] for r in rows)<1e-14
    assert all(r['null_deph']>0 for r in rows)
    print(json.dumps(rows,indent=2))
