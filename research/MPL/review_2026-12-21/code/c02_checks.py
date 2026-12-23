import numpy as np, sympy as sp, json, itertools
from math import comb,pi,sinh
from numpy.polynomial import legendre as Lg
out={}
# (1) Helmholtz lemma: an Euler-Lagrange scalar expression of even order m is affine along eta^m
x,y,a,b=sp.symbols('x y a b'); u=sp.Function('u')(x,y)
def EL(L,k):   # L is a function of the formal jet symbols
    E=0
    for (i,j),s in J.items():
        if i+j<=k:
            t=sp.diff(L,s).subs(back,simultaneous=True)
            E+=(-1)**(i+j)*sp.diff(t,*([x]*i+[y]*j)) if i+j else t
    return sp.expand(E.doit())
J={(i,j):sp.Symbol(f'u{i}{j}') for i in range(3) for j in range(3) if i+j<=2}
back={s:(sp.diff(u,*([x]*i+[y]*j)) if i+j else u) for (i,j),s in J.items()}
def second_along(E,m):
    tops=[sp.diff(u,*([x]*(m-j)+[y]*j)) for j in range(m+1)]; sy=sp.symbols(f'q0:{m+1}')
    e=E.subs(dict(zip(tops,sy)),simultaneous=True)
    H=sum(sp.diff(e,sy[i],sy[j])*a**(2*m-i-j)*b**(i+j) for i in range(m+1) for j in range(m+1))
    return sp.simplify(H)
L=J[2,0]**3*J[0,2]+x*J[1,1]**4+J[0,0]*J[2,0]**2*J[1,0]+J[0,2]**3
out['EL_order4_second_derivative_along_eta4']=str(second_along(EL(L,2),4))
L=J[1,0]**2*J[0,2]+J[0,1]**4+J[0,0]*(J[2,0]*J[0,2]-J[1,1]**2)
out['EL_order2_second_derivative_along_eta2']=str(second_along(EL(L,2),2))
bad=sp.diff(u,x,2)**2
out['control_nonvariational']=str(second_along(bad,2))
# (2) Paper III: Q(T,v) = -(3/4) sin M0 M1 v^2 at M0=pi/2 (independent ODE expansion in v)
def coef(amp2,n=20000):
    # profile near the paper's c/(1-c^2 u^2), which keeps the radius positive at M0=pi/2.
    # (A first run used a compact bump; its radius crossed zero, violating a>0, and was discarded.)
    T=1.;h=T/n;c0=np.tanh(pi/2)
    g=lambda t:c0/(1-c0**2*t*t)*(1+amp2*np.sin(6*t))
    S=sum(g((i+.5)*h) for i in range(n))*h; c=pi/2/S; H=lambda t:c*g(t)
    # state a,a',theta,q2,y2,M1 ; P2'=..: P=a h+v^2 P2, P2=D1 Q0/2, D1=-(sin th/a)'
    def F(t,z):
        A,Ap,th,q,yy,M=z;k=H(t);D1=Ap*np.sin(th)/A**2-k*np.cos(th)/A
        w=.5*D1*np.cos(th)/A+k/(2*A*A)           # (P/r) at v^2
        return np.array([Ap,-k*k*A,k,k*yy-w*np.sin(th),-k*q-w*np.cos(th)+D1/A,k/A**2])
    z=np.array([1,0,0,0,0,0.])
    for i in range(n):
        t=i*h;k1=F(t,z);k2=F(t+h/2,z+h/2*k1);k3=F(t+h/2,z+h/2*k2);k4=F(t+h,z+h*k3);z=z+h/6*(k1+2*k2+2*k3+k4)
    return z[3],-.75*np.sin(z[2])*z[5],z[0]
out['paper3_v2_coefficient']=[list(map(float,coef(s,4000))) for s in (0,.15,-.15)]
# (3) Paper III cost: explicit localized family vs bounds
def FR(N):
    R=2*(N+1);d=R*R-1;b=pi/2;m=N+1;n=20001*4+1
    s=np.linspace(1,R,n);X=s*s;xi=lambda X:(2*X-R*R-1)/d
    K=sum((2*j+1)/d*Lg.legval(xi(X),[0]*j+[1])*Lg.legval(xi(0.),[0]*j+[1]) for j in range(2*N+2))
    def Fj(X):
        c=1-2*(X-1)/d            # cos theta
        T=[np.ones_like(c),c]
        for _ in range(m):T.append(2*c*T[-1]-T[-2])
        return (m+2*sum((m-j)*T[j] for j in range(1,m)))/m**2
    g=2*b*s*K*Fj(X)/Fj(np.array(0.)); tz=lambda f:float(np.sum((f[1:]+f[:-1])/2)*(s[1]-s[0]))
    mom=[tz(g*X**j)/(R**(2*j)) for j in range(N+1)]
    q=s*g*g;c=np.concatenate([[0],np.cumsum((q[1:]+q[:-1])/2)])*(s[1]-s[0]);tail=c[-1]-c
    return R*tz(np.exp(tail)/X),mom
out['paper3_cost']=[]
for N in (0,1,2,3,5,8,12):
    F,mom=FR(N);out['paper3_cost'].append({'N':N,'FR_explicit':F,'FR/(N+1)':F/(N+1),'lower':.93*((N+1)//2) if N else sinh(pi/2)**2,'M0_err':mom[0]-pi/2,'max_scaled_moment':max(map(abs,mom[1:]),default=0)})
json.dump(out,open('results/c02.json','w'),indent=1);print(json.dumps(out,indent=1))
