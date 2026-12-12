from probe import *
from scipy.optimize import minimize
def extra(r,L,shifts):
    F=np.concatenate([frame(r+s) for s in [0,*shifts]])
    _,R=np.linalg.qr(F.T)
    Z=R[:,:4]@B(r)@R[:,:4].T
    ds=np.array([R[:,4*i:4*(i+1)]@D@R[:,4*i:4*(i+1)].T for i in range(1+len(shifts))])
    def opt(t):
        v,V=np.linalg.eigh(Z-np.einsum('i,ijk->jk',t,ds))
        y=V[:,-1]
        pos=v[-1]>0
        return t[0]+L*r*max(0,v[-1]), np.eye(1,len(t))[0]-(L*r*np.einsum('i,aij,j->a',y,ds,y) if pos else 0)
    b=[(0,None)]+[(None,0)]*len(shifts)
    return minimize(opt,[.33]+[0]*len(shifts),jac=True,method='L-BFGS-B',bounds=b,
                    options={'ftol':1e-13,'gtol':1e-8})
for r in [4,5,6,7,8,9,10,12,16]:
    shifts=[s for s in [-2,-1.5,-1.1,-.8,-.5,-.3,-.15,.15,.3,.5,.8,1.1,1.5,2] if r+s>0]
    print(r,[(q.fun,q.x.round(4).tolist()) for L in [.75,1] for q in [extra(r,L,shifts)]])
