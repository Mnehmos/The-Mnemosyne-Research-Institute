# Toy check of Theorem 7: 1+1 wave operator with variable speed and potential (a "curved" background),
# hidden field  y_tt - (c(x)^2 y_x)_x + (M^2 + q(x)) y = f.  E f = G_R f - G_A f on the source region.
import numpy as np
L,T,dx=12.0,8.0,0.01
x=np.arange(-L,L+dx/2,dx); c=1+0.3*np.tanh(x); q=0.5*np.exp(-x**2)
c2h=(0.5*(c[1:]**2+c[:-1]**2))
def f(t): return np.exp(-(t-0.2)**2-(x-0.5)**2)*(1+0.5*np.sin(x)+0.4*t)
def lap(y):
    r=np.zeros_like(y); fl=c2h*(y[1:]-y[:-1])/dx; r[1:-1]=(fl[1:]-fl[:-1])/dx; return r
def solve(M,direction):
    dt=0.4*dx/1.4; n=int(T/dt); s=direction
    yp=np.zeros_like(x); y=np.zeros_like(x); t=-s*T
    for _ in range(2*n):
        yn=2*y-yp+dt*dt*(lap(y)-(M*M+q)*y+f(t)); yp,y=y,yn; t+=s*dt
        if abs(t-0.5)<dt/2: return y
    return y
for M in [1,2,4,6,8,12]:
    r=solve(M,+1); a=solve(M,-1); m=np.abs(x)<3
    print(f"M={M:3d}  |G_R f|={np.abs(r[m]).max():.3e}  |E f|={np.abs((r-a)[m]).max():.3e}  ratio={np.abs((r-a)[m]).max()/np.abs(r[m]).max():.2e}")
