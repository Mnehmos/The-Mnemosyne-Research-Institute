import json
from fractions import Fraction as F
import numpy as np
from scipy.special import roots_legendre, erf, kve, i0e
from scipy.integrate import quad

intervals=[(.099,.101),(.299,.301)]
SIG=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)
I=np.eye(2);Z=np.zeros_like(I)
ALPHA=np.array([np.block([[Z,s],[s,Z]]) for s in SIG])
BETA=np.block([[I,Z],[Z,-I]])
J=np.eye(4)
V=np.array([0,1,0,1])/np.sqrt(2)
A=(J-ALPHA[2])/2
Ap=(J+ALPHA[2])/2
coeff=np.array([3.,-1.])/np.sqrt(10)

def rule(I,n):
    x,w=roots_legendre(n);lo,hi=I
    return lo+(x+1)*(hi-lo)/2,w*(hi-lo)/2

def analytical(n,L=1):
    b,w=rule((0.,1.),n)
    B=np.einsum('i,j,ij->',w,w,np.exp(-L**2*(b[:,None]-b[None,:])**2/2))
    N=np.empty((2,2))
    for i,ii in enumerate(intervals):
      a,x=rule(ii,n); x=x/np.sqrt(ii[1]-ii[0])
      for j,jj in enumerate(intervals):
        c,y=rule(jj,n);y=y/np.sqrt(jj[1]-jj[0])
        v=(a[:,None]+c[None,:])*np.sqrt(a[:,None]*c[None,:])
        N[i,j]=B*np.einsum('i,j,ij->',x,y,v*np.exp(-L**2*(a[:,None]-c[None,:])**2/2))/(4*np.pi**2)
    return N

def direct_mass(m,center,n=6,nt=12):
    # Independent Dirac 4-spinor matrix evaluation in physical Cartesian momenta.
    # Momentum waves normalized in Cartesian d^3p; Gauss variables used only as integration map.
    bs=[]
    for lo,hi in intervals:
        a,wa=rule((lo,hi),n);b,wb=rule((center,center+1),n)
        theta=2*np.pi*np.arange(nt)/nt;wt=np.full(nt,2*np.pi/nt)
        a,b,t=[x.ravel() for x in np.meshgrid(a,b,theta,indexing='ij')]
        w=(wa[:,None,None]*wb[None,:,None]*wt[None,None,:]).ravel()
        rho=np.sqrt(4*a*b-m*m);p=np.stack([rho*np.cos(t),rho*np.sin(t),b-a],axis=1)
        E=np.sqrt(m*m+np.sum(p*p,axis=1))
        assert np.max(abs(E-a-b))<5e-12
        kg=(E-p[:,2])/2;kh=(E+p[:,2])/2
        form=m*BETA[None]+np.einsum('nj,jkl->nkl',p[:,:2],ALPHA[:2])
        U=np.sqrt(kg/E)[:,None]*(V[None]+(form@V)/((E-p[:,2])[:,None]))
        H=m*BETA[None]+np.einsum('nj,jkl->nkl',p,ALPHA)
        assert np.max(abs((H@U[:,:,None])[:,:,0]-E[:,None]*U))<1e-10
        assert np.max(abs(np.sum(abs(U)**2,axis=1)-1))<5e-12
        amplitude=1/np.sqrt(2*(a+b)*2*np.pi*(hi-lo))
        jac=2*(a+b)
        f=w*jac*amplitude/(2*np.pi)**1.5
        assert abs(np.sum(w*jac*amplitude**2)-1)<2e-13
        bs.append((kg,kh,U,f))
    R=np.zeros((2,2,2),complex)
    for h,M in enumerate([A,Ap]):
      for i,(a,b,u,x) in enumerate(bs):
       for j,(c,d,v,y) in enumerate(bs):
        q=(a[:,None]+c[None,:])/2 if h==0 else (b[:,None]+d[None,:])/2
        E=np.exp(-((a[:,None]-c[None,:])**2+(b[:,None]-d[None,:])**2)/2)
        R[h,i,j]=x@((u.conj()@M@v.T)*q*E)@y
    return R

def transverse(center,L,n):
    K=np.zeros((2,2))
    bb,wb=rule((center,center+1),n)
    for i,ii in enumerate(intervals):
      a,wa=rule(ii,n)
      x,y=np.meshgrid(a,bb,indexing='ij')
      x,y=x.ravel(),y.ravel()
      u=(wa[:,None]*wb[None,:]).ravel()/np.sqrt(ii[1]-ii[0])
      rho=np.sqrt(4*x*y)
      for j,jj in enumerate(intervals):
        c,wc=rule(jj,n)
        z,t=np.meshgrid(c,bb,indexing='ij')
        z,t=z.ravel(),t.ravel()
        v=(wc[:,None]*wb[None,:]).ravel()/np.sqrt(jj[1]-jj[0])
        tau=np.sqrt(4*z*t)
        angular=np.exp(-.5*L**2*(rho[:,None]-tau[None,:])**2)*i0e(L**2*rho[:,None]*tau[None,:])
        W=np.exp(-.5*((x[:,None]-z[None,:])**2+(y[:,None]-t[None,:])**2))
        O=(x[:,None]+z[None,:])*np.sqrt(x[:,None]*z[None,:])
        K[i,j]=u@(angular*W*O)@v/(4*np.pi**2)
    return K

def source_bound(m,L=1,correct=False):
    # Conditional evaluation of Eq. (46), NOT a valid bound.
    q=2*m*m*L*L/(4 if correct else 1)
    if q==0:r=1.
    else:r=4*np.exp(-2*q)*quad(lambda x:x**3/(x+q)*kve(1,2*(x+q))*np.exp(-2*x),0,np.inf,epsabs=1e-13)[0]
    return r/(96*np.pi**3*L**4)

def strict():
    a,b,c,d=[F(x,1000) for x in [99,101,299,301]]
    assert F(172,1000)**2<a*c
    Lb=(a+c)*F(172,1000)*(1-(d-a)**2/2)
    u=F(9,10)*2*b*b+F(1,10)*2*d*d-F(6,10)*Lb
    B=(b-a)*F(1,2)*F(1,40)*u
    assert B<0 and B*8192< -F(1,96*3**3)
    return B

def main():
    N=analytical(32); t=float(coeff@N@coeff)
    err=max(float(np.max(abs(N-analytical(j)))) for j in [8,16,64])
    B=strict(); assert t<float(B)
    checks=[]
    for mass,b in [(0.,2.),(0.,40.),(1.,5.),(2.,12.),(4.,42.),(8.,165.)]:
        R=direct_mass(mass,b)
        er=float(np.max(abs(R[0]-N)))
        assert er<5e-12
        opp=float((coeff@R[1]@coeff).real)
        if mass==0:assert abs(opp)<2e-14
        checks.append(dict(m=mass,b=b,polar=er,direct_tplus=float((coeff@R[0]@coeff).real),opposite=opp,
                           eq46_as_printed_abs=source_bound(mass),eq46_mass_shell_only_correction_abs=source_bound(mass,correct=True)))
    assert -t>source_bound(4,correct=True)
    tr=[]
    for b in [2,20,100,1000,10000]:
      for L in [0.,.05,.1,.2]:
        K=transverse(b,L,12)
        K2=transverse(b,L,18)
        assert np.max(abs(K-K2))<1e-16
        tr.append(dict(b=b,L=L,trial=float(coeff@K@coeff),min=float(np.linalg.eigvalsh(K)[0])))
    return dict(transverse_control=tr,A=N.tolist(),trial=t,min_eigenvalue=float(np.linalg.eigvalsh(N)[0]),quadrature_error=err,
                rational_upper_bound=str(B),max_slater_bound_8192=float(8192*B),slater_expectation_8192=8192*t,
                checks=checks,eq32_diagonal_ratio_at_b_1=float(1+erf(np.sqrt(2.))))
if __name__=='__main__':print(json.dumps(main(),indent=2))
