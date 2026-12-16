"""Independent quadrature of the shrinking threshold packet for CP280."""
import numpy as np
from numpy.polynomial.legendre import leggauss
import json

def nodes(n,a,b):
    z,w=leggauss(n)
    return a+(z+1)*(b-a)/2,w*(b-a)/2

def spinor(q,p,x):
    # B_j exp(ipx)=exp(ipx)P_j(y); y=tanh(x). Polynomial k coefficients.
    p=np.asarray(p)
    A=np.ones((len(p),1),complex)
    for j in range(1,q+1):
        B=np.zeros((len(p),j+1),complex)
        B[:,:j]-=1j*p[:,None]*A
        for k in range(j):
            if k: B[:,k-1]-=k*A[:,k]
            B[:,k+1]+=(k+j)*A[:,k]
        A=B
    y=np.tanh(x)
    V=np.stack([y**j for j in range(q+1)])
    D=np.vstack([np.zeros(len(y))]+[j*y**(j-1)*(1-y*y) for j in range(1,q+1)])
    U=A@V
    L=A@D+(1j*p[:,None]+q*y[None,:])*U
    factor=np.exp(1j*p[:,None]*x)/np.sqrt(np.pi)/np.prod(np.hypot(p[:,None],np.arange(1,q+1)),axis=1)[:,None]
    E=np.hypot(q,p)
    return np.stack([(factor*U).real,(factor*L).real/E[:,None]],axis=2)

def run(n,q):
    v,w=nodes(n,0,1)
    x,wx=nodes(n,1.5,2.5)
    s,ws=nodes(n,0,1)
    chi=(1-4*(x-2)**2)**4
    z0=spinor(q,[0],x)[0]
    C=q*(wx*chi @ np.sum(z0*z0,axis=1))*(ws @ abs(np.exp(-1j*np.outer(s,v*v/(2*q)))@w)**2)
    rows=[]
    for T in (16,64,256,1024,4096,16384):
        p=v/np.sqrt(T)
        E=np.hypot(q,p)
        # Evaluate T(E-q) without subtraction cancellation.
        phase=np.exp(-1j*np.outer(s,v*v/(E+q)))
        U=spinor(q,p,x).reshape(n,2*n)
        a=phase@(w[:,None]*U)
        b=phase@((w*E)[:,None]*U)
        val=ws @ ((a.conj()*b).real.reshape(n,n,2).sum(axis=2)@(wx*chi))
        e=w@E
        rows.append(dict(T=T, sqrtT_times_mean=float(val), mean_energy=float(e), fractional_error=float(val/C-1)))
    assert 0<C<1
    assert abs(rows[-1]['fractional_error'])<2e-4
    return dict(q=q,limit=float(C),rows=rows)

if __name__=='__main__':
    rs=[run(48,q) for q in (4,6,8)]
    rs2=[run(88,q) for q in (4,6,8)]
    dif=max(abs(a['sqrtT_times_mean']-b['sqrtT_times_mean']) for x,y in zip(rs,rs2) for a,b in zip(x['rows'],y['rows']))
    assert dif<2e-12
    print(json.dumps(dict(trials=rs2,maximum_quadrature_difference=dif),indent=2))
