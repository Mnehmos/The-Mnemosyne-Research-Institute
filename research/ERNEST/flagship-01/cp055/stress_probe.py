"""Optional local stress screen in the prescribed kinematic metric, not coupled GR."""
import csv,numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from probe import Probe,Driver,canonical
PI=np.pi;C=1/(2*PI)
def screen(name,R,T,pc,rtol,eps,file):
    driver=Driver(name);P=Probe(driver,R,T,pc,3,rtol,.12)
    E=P.En; e=np.exp;cap=P.cap
    def mat(t,z):
        ph=e(-1j*E*t)
        A,B,_=driver.metric(t,P.r)
        A=A/cap;B=B/cap
        h=np.expm1(eps*A)
        f=np.expm1(eps*A+.5*np.log1p(-2*eps*B))
        return ph,A,B,P.apply(h[:,None],f[:,None],(ph*z)[:,None]).ravel()
    def rhs(t,z):
        ph,_,_,O=mat(t,z)
        return -1j*ph.conj()*O
    if eps:
        sol=solve_ivp(rhs,(-T,5),P.init.astype(complex),method='DOP853',rtol=rtol,atol=rtol/50,max_step=.12,dense_output=True)
        assert sol.success
    r=np.array([.05,.075,.10,.15,.20,.30,.45,.65,.9,1.2,1.5])
    x=np.arange(-4,5.00001,.02)
    g,h,gp,hp=canonical(r,P.p,R)
    U,V=P.u[:,0],P.v[:,0]
    def mix(z):return U*z[:P.N]-V*z[P.N:], V*z[:P.N]+U*z[P.N:]
    vals=[]
    for t in x:
        z=P.init if eps==0 else sol.sol(t)
        ph,A,B,O=mat(t,z)
        z=ph*z
        a,b=mix(z);ad,bd=mix(-1j*(E*z+O))
        G,H,Gp,Hp,Gt,Ht=g@a,h@b,gp@a,hp@b,g@ad,h@bd
        al=np.exp(eps*CubicSpline(P.r,A)(r))
        ar=(1-2*eps*CubicSpline(P.r,B)(r))**(-.5)
        c=C/(ar*r*r)
        D=-c/al*np.imag(G.conj()*Gt+H.conj()*Ht)
        Pr=c/ar*np.real(H.conj()*Gp-G.conj()*Hp)
        J=.5*c*(np.real(G.conj()*Ht-H.conj()*Gt)/al+np.imag(G.conj()*Gp+H.conj()*Hp)/ar)
        Pa=-c*np.real(G.conj()*H)/r
        trace=D-Pr-2*Pa-c*(abs(G)**2-abs(H)**2)
        f1,d1=driver.field(t+r);f2,d2=driver.field(t-r)
        rescale=np.sqrt(eps/(.05*cap))
        pt=rescale*(d1-d2)/(r*al)
        pr=rescale*(d1+d2-(f1-f2)/r)/(r*ar)
        Kd0,Kd1=D+Pr+2*J,D+Pr-2*J
        vals.append(np.column_stack((D,D+.5*(pt*pt+pr*pr),Kd0,Kd1,Kd0+(pt-pr)**2,Kd1+(pt+pr)**2,trace)))
    M=np.array(vals)
    I=np.maximum(M[:,:,2],M[:,:,3]);F=np.maximum(M[:,:,4],M[:,:,5])
    mask=M[:,:,1]>=1e-4
    fp=np.where(mask,F,np.inf);ii,jj=np.unravel_index(np.argmin(fp),F.shape)
    out=[name,R,T,pc,rtol,eps,np.min(I),np.min(F),fp[ii,jj],x[ii],r[jj],M[ii,jj,1],int(np.sum(mask&(F<0))),float(np.max(abs(M[:,:,6])))]
    return out
if __name__=='__main__':
 with open('stress.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow('profile R T pcut rtol eps min_max_Dirac min_max_combined min_posdensity_max_combined t r rho nnegeligible trace_error'.split())
    for n in ('bump','winner'):
        for R,T,pc,rtol,e in [(80.,24.,2.4,4e-9,.0),(80.,24.,2.4,4e-9,.05),(112.,32.,3.2,1e-9,.05),(152.,40.,4.0,7e-10,.05)]:
            a=screen(n,R,T,pc,rtol,e,f);w.writerow(a);f.flush();print(a,flush=True)
