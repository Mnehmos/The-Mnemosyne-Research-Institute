"""Independent Cayley tests and coherent intermediate-channel bookkeeping."""
import csv,numpy as np
from scipy.linalg import solve
from scipy.integrate import solve_ivp
from probe import Probe,Driver
def split(P):
    E=P.En[:,None]; N=P.N; m=2*N
    masks=np.zeros((m,4),bool)
    masks[N:,0]=True
    masks[:N,1]=(P.p>.22)&(P.p<.85)
    masks[:N,2]=P.high_idx
    masks[:N,3]=~np.any(masks[:N,:3],axis=1)
    assert np.all(masks.sum(axis=1)==1)
    def rhs(t,y):
        Z=y.reshape(m,5);ph=np.exp(-1j*E*t)
        a,b,_=P.drv.metric(t,P.r)
        inp=np.column_stack((P.init,Z[:,0,None]*masks))
        V=P.apply(a[:,None]/P.cap,((a-b)/P.cap)[:,None],inp*ph)*ph.conj()
        return (-1j*V).ravel()
    z=solve_ivp(rhs,(-P.T,P.T),np.zeros(m*5,complex),method='DOP853',rtol=P.rtol,atol=P.rtol/50,max_step=P.mstep)
    assert z.success
    out=z.y[:,-1].reshape(m,5)
    vals=P.high@out
    return [*np.ravel([[a.real,a.imag,abs(a)] for a in vals]),float(abs(vals[1:].sum()))]
def cayley(P,h,uniform=False):
    m=2*P.N; E=P.En
    Z=P.init*np.exp(1j*E*P.T)
    I=np.eye(m,dtype=complex)
    g=.05/P.cap
    te=np.linspace(-P.T,P.T,int(np.ceil(2*P.T/h))+1)
    h=te[1]-te[0]
    err=0.;herm=0.
    for a,b in zip(te[:-1],te[1:]):
        t=.5*(a+b)
        A,B,_=P.drv.metric(t,P.r)
        if uniform:H=np.diag(E*(1+g*A[0]))
        else:H=np.diag(E)+g*P.apply(A[:,None],(A-B)[:,None],I)
        herm=max(herm,np.max(abs(H-H.T.conj())))
        F=.5j*h*H
        Z=solve(I+F,Z-F@Z,check_finite=False)
        err=max(err,abs(np.vdot(Z,Z).real-1))
    ret=Z*np.exp(1j*E*P.T)
    return P.high@ret,err,herm
if __name__=='__main__':
    with open('split.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['profile','R','T','pcut']+[a+'_'+b for a in ('Dyson1','neg_mid','low_mid','high_mid','other_mid') for b in ['Re','Im','abs']]+['sumD2abs'])
        for n in ['bump','winner']:
            R=112.;T=32.;pc=3.2
            P=Probe(Driver(n),R,T,pc,3,2e-9,.11)
            w.writerow([n,R,T,pc,*split(P)]);f.flush()
    P=Probe(Driver('bump'),40.,12.,2.4,3,6e-11,.07)
    d=P.solve(); target=d[8]+1j*d[9]
    with open('cayley.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow('R T eps dt uniform Re Im norm_error herm_error DOP_Re DOP_Im complex_diff'.split())
        for h,c in [(.08,False),(.04,False),(.02,False),(.01,False),(.02,True)]:
            u,er,hm=cayley(P,h,c); q=0j if c else target
            w.writerow([P.R,P.T,.05,h,int(c),u.real,u.imag,er,hm,q.real,q.imag,abs(u-q)]);f.flush()
