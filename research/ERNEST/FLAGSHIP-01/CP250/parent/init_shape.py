from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'parent'))
from init import *
def phase(R,name):
    L=np.tanh(4*(R-1.5));dL=4*(1-L*L)
    one=0*R+1
    return dict(const=(one,0*R),odd=(L,dL),rise=((1+L)/2,dL/2),fall=((1-L)/2,-dL/2))[name]
def fields(R,rr,theta,alpha,comp=True):
    y=eta*bump(R)**2
    a=np.sqrt(eta*np.sin(theta)/(8*abs(g0)*np.cos(theta)**2))*np.sqrt(R)*bump(R)
    L=(R-1)*(2-R)
    ratio=np.divide(1.5-R,L*L,out=np.zeros_like(R),where=L>0)*2
    # CP233 bump is exp(4-1/L), smooth and zero off support.
    aR=a*(.5/R+ratio)
    u=np.array([[1,np.exp(1j*theta)],[1,np.exp(-1j*theta)]],complex)
    A,AR=active_phase(R);A*=alpha;AR*=alpha
    chi=np.cos(theta)/2 if comp else 0
    B=np.exp(1j*chi*A)*(np.cos(A/2)*u[:,:,None]-1j*np.sin(A/2)*u[:,::-1,None])
    c=a*B
    cx=aR*rr*B+1j*AR*rr*(chi*c-.5*c[:,::-1])
    return c,cx,A,AR
def initial(grid,theta,alpha,on,details=False,comp=True):
    def ode(x,z):
        R,m=z
        q=eta*bump(R)**2
        D=np.tan(theta)**2/abs(g0)*q
        rr=np.sqrt(1-2*G*m/R)
        return rr,4*np.pi*D*(np.cos(alpha*active_phase(R)[0])-(q if on else 0.))*rr
    b=solve_ivp(ode,(grid[0],grid[-1]),[grid[0],0.],rtol=3e-13,atol=3e-14,t_eval=grid,max_step=.009)
    assert b.success and len(b.t)==len(grid)
    R,m=b.y
    F=1-2*G*m/R;assert min(F)>0
    rr=np.sqrt(F)
    c,cx,A,AR=fields(R,rr,theta,alpha,comp)
    H=np.zeros((8,len(grid)),complex);H[0]=R;H[4:]=c.reshape(4,-1)
    if not details:return H,m
    D=np.zeros_like(H);D[0]=rr;D[4:]=cx.reshape(4,-1)
    return H,m,D,A,AR
active_phase=lambda R:phase(R,'const')
