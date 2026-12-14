"""Independent product curvature, reduced determinant, and complex disk checks."""
import json
import numpy as np
import sympy as s
from scipy.special import beta,zeta
from scipy.integrate import quad

def geometry():
    t,z,th,ph=s.symbols('t z theta phi',real=True)
    h=s.symbols('e')
    b=s.symbols('b',positive=True)
    u=s.Function('u')(t)
    f=s.Function('f')(t)
    g=[-(1+2*h*u),1+2*h*u,b*b*(1+2*h*f),b*b*s.sin(th)**2*(1+2*h*f)]
    g0=[a.subs(h,0) for a in g]
    iv=[1/a-h*s.diff(c,h)/a**2 for a,c in zip(g0,g)]
    x=[t,z,th,ph]; I=range(4)
    def tr(e):
        e=s.expand(e)
        return s.simplify(e.coeff(h,0)+h*e.coeff(h,1))
    C={}
    for i in I:
        for j in I:
            for k in I:
                C[i,j,k]=tr(iv[i]/2*((s.diff(g[i],x[j]) if i==k else 0)
                    +(s.diff(g[i],x[k]) if i==j else 0)
                    -(s.diff(g[j],x[i]) if j==k else 0)))
    Ric=[]
    for i in I:
        ric=sum(s.diff(C[k,i,i],x[k])-s.diff(C[k,i,k],x[i])+
            sum(C[k,k,l]*C[l,i,i]-C[k,i,l]*C[l,i,k] for l in I) for k in I)
        Ric.append(tr(ric*iv[i]*(-1 if i==0 else 1)))
    R=tr(-Ric[0]+Ric[1]+2*Ric[2])
    K=1/b**2
    assert tr(Ric[0]+Ric[1]-(-2*h*s.diff(f,t,2)))==0
    assert tr(Ric[2]-R/2-h*( -s.diff(f,t,2)-s.diff(u,t,2)))==0
    assert tr(Ric[0]+R/2-(K-2*K*h*f))==0
    return [str(q) for q in [Ric[0]+Ric[1],Ric[2]-R/2,Ric[0]+R/2]]

def determinant():
    q,g,j,d,S=s.symbols("q g j d S")
    B=g*S/(2*s.pi*q)
    A=2+8*q+d*(1-2*q)
    matrix=s.Matrix([[1-j+B,-B],[A,4*q*(1-j)]])
    ratio=s.factor(matrix.det()/(4*q))
    claim=(1-j)**2+g/(2*s.pi)*((3-j-d/2)*S/q+(2+d)*S/(4*q*q))
    assert s.simplify(ratio-claim)==0
    return str(claim)

def edge_value(N=256):
    def shell(n):
        return quad(lambda y: 2*y*y*(1-y*y)**2/(1-(1-y*y)/n**2),
                    0,1,epsabs=1e-13)[0]/n**3
    return sum(shell(n) for n in range(1,N+1))+beta(3,1.5)*(zeta(3)-sum(n**-3 for n in range(1,N+1)))
def disk(g):
    j=g/(36*np.pi);d=g/(15*np.pi)
    safe=g/(2*np.pi)*(16/15*zeta(3))*(3-j-d/2+(2+d)/4)
    m=np.arange(3,360)
    q=.995*np.exp(2j*np.pi*np.arange(512)/512)
    S=(q[:,None]**m[None,:])@(beta(m,1.5)*zeta(2*m-3))
    D=(1-j)**2+(g/(2*np.pi))*((3-j-d/2)*S/q+(2+d)*S/(4*q*q))
    assert min(abs(D))>=(1-j)**2-safe
    return dict(g=g,analytic_floor=(1-j)**2-safe,min_sample_abs=float(min(abs(D))),
         conjugate_error=float(max(abs(D-np.roll(D[::-1].conj(),1)))),
         uniform_change=safe,with_numerical_threshold=g*edge_value()/(2*np.pi)*(3-j-d/2+(2+d)/4))

if __name__=='__main__':
    print(json.dumps(dict(curvature=geometry(),determinant=determinant(),disk=[disk(g) for g in (.01,.05,.1,.3,1.)]),indent=2))
