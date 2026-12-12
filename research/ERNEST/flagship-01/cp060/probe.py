import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import minimize_scalar
x,w=roots_legendre(100)
p=2*(1+x); w*=2
E=np.hypot(1,p);u=np.sqrt((E+1)/(2*E));v=p*u/(E+1)
def frame(r,p=p,w=w):
    E=np.hypot(1,p);u=np.sqrt((E+1)/(2*E));v=p*u/(E+1)
    x=r*p
    f=(2*w/np.pi/E)**.5*u*np.sin(x)
    g=(2*w/np.pi/E)**.5*v*(np.cos(x)-np.sinc(x/np.pi))
    return np.array([f,g,E*f,E*g])
B=lambda r:np.array([[1,-1/r,0,0],[-1/r,-1,0,0],[0,0,0,0],[0,0,0,0]])
D=np.array([[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0]]) # rescaled density = 4G * sum(f*Ef,g*Eg); norm use sqrt(2G)y
def score(r,L,t):
    F=frame(r)
    V,R=np.linalg.qr(F.T)
    S=R@(B(r)-t*D)@R.T
    return t+L*r*max(0,np.linalg.eigvalsh(S)[-1])
if __name__=='__main__':
    for r in np.r_[np.linspace(.15,3,20),[3.5,4,5,6,7,8]]:
        print('%5.2f'%r,*[(round(a.fun,7),round(a.x,6)) for L in (.75,1) for a in [minimize_scalar(lambda t:score(r,L,t),bounds=(0,2),method='bounded')]])
