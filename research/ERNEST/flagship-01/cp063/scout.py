import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import minimize
from operators import B,D,frame
from scipy.linalg import eigh

def ops(r,p,w):
    f,h,fE,hE=frame(r,p,w)
    E=np.hypot(1,p)
    a=np.sqrt(w*(E+1)/np.pi)/E
    b=p*np.sqrt(w/(np.pi*(E+1)))/E
    x=p*r
    gp=p*a*np.cos(x)
    hp=-p*b*(np.sin(x)+(np.cos(x)-np.sinc(x/np.pi))/x)
    def m(a,b):return -1j*(np.outer(a,b)-np.outer(b,a))
    JJ=m(f,gp)+m(h,hp)
    D0=frame(r,p,w)
    return D0.T@D@D0,JJ

def data(R,s,n=60,ns=24):
    x,w=roots_legendre(n);p,w=2*(1+x),2*w
    xx,ww=roots_legendre(ns);rs=R+(s-R)*(1+xx)/2
    U=frame(R,p,w)
    Z=U.T@B(R)@U
    d,j=ops(R,p,w)
    ds=[];js=[];ab=[]
    for a in rs:
        de,je=ops(a,p,w)
        ds.append(de);js.append(je)
        l,V=eigh(je,subset_by_index=(n-2,n-1))
        aa=(V*np.maximum(l,0))@V.conj().T
        ab.append(aa)
    avg=lambda x:np.einsum('i,ijk->jk',ww/2,np.array(x),optimize=True)
    return Z,d,j,avg(ds),avg(js),avg(ab)

def dual(R,L,s,mode):
    Z,d,j,Q,J,A=data(R,s)
    if mode=='out': mats=np.array([d+j,d-j,Q-J])
    elif mode=='free':mats=np.array([d+j,d-j,Q-A])
    elif mode=='free0':mats=np.array([d,d-j,Q-A])
    elif mode=='unrestricted':mats=np.array([d-j,Q-A])
    elif mode=='off':mats=np.array([d+j,d-j,Q])
    else:raise ValueError(mode)
    def ff(t):
        a=Z-np.einsum('i,ijk->jk',t,mats,optimize=True)
        la,V=eigh(a,subset_by_index=(len(a)-1,len(a)-1))
        if la[0]<=0:return float(sum(t)),np.ones(len(t))
        y=V[:,0]
        return float(sum(t)+L*R*la[0]),1-L*R*np.einsum('i,aij,j->a',y.conj(),mats,y,optimize=True).real
    opt=minimize(ff,([.22,.15] if mode=="unrestricted" else [.1,.2,.25]),method='L-BFGS-B',jac=True,bounds=[(0,None)]*len(mats),
        options={'ftol':1e-14,'gtol':1e-9})
    return opt.fun,opt.x
if __name__=='__main__':
    for R,L,s in [(6,1,7.46),(9,.75,10.54),(16,.75,17.54)]:
        for mode in ['off','out','free','free0','unrestricted']:print(R,L,s,mode,dual(R,L,s,mode),flush=True)
