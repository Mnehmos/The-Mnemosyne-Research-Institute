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
