"""Full nonlinear local time/space Taylor series, independently of the two-point kernel."""
import json
from pathlib import Path
from math import factorial
import mpmath as mp
mp.mp.dps=70
F=mp.mpf

N=11
class J(dict):
    def __init__(self,a=0):
        super().__init__(a if isinstance(a,dict) else ({(0,0):a} if a else {}))
    def __add__(self,y):
        a=J(self)
        for ix,u in J(y).items(): a[ix]=a.get(ix,0)+u
        return J({i:v for i,v in a.items() if v})
    __radd__=__add__
    def __neg__(self):return J({i:-v for i,v in self.items()})
    def __sub__(self,y):return self+-J(y)
    def __rsub__(self,y):return J(y)+-self
    def __mul__(self,y):
        z={}
        for (i,j),a in self.items():
            for (p,q),b in J(y).items():
                if i+j+p+q<=N:
                    k=i+p,j+q;z[k]=z.get(k,0)+a*b
        return J({i:v for i,v in z.items() if v})
    __rmul__=__mul__
    def power_series(self,fun):
        a=self.get((0,0),F(0));b=self-a
        # Only the linear part can create total degree 1, so N terms are sufficient.
        c=J(0);p=J(1)
        for k in range(N+1):
            c=c+p*fun(a,k);p=p*b
            if not p:break
        return c
    def inv(self):return self.power_series(lambda a,k:(-1)**k/a**(k+1))
    def __truediv__(self,y):return self*J(y).inv()
    def __pow__(self,n):
        if n<0:return self.inv()**(-n)
        if not n:return J(1)
        if n==1:return self
        a=self**(n//2)
        return a*a if not n%2 else a*a*self
    def exp(self):return self.power_series(lambda a,k:mp.exp(a)/factorial(k))
    def sqrt(self):return self.power_series(lambda a,k:mp.binomial(F('.5'),k)*a**(F('.5')-k))
    def tanh(self):
        r=(2*self).exp()
        return (r-1)/(r+1)
    def conj(self):return J({i:mp.conj(v) for i,v in self.items()})
    def imag(self):return J({i:mp.im(v) for i,v in self.items() if mp.im(v)})
    def real(self):return J({i:mp.re(v) for i,v in self.items() if mp.re(v)})
    def dx(self):return J({(i,j-1):j*v for (i,j),v in self.items() if j})
    def dt(self):return J({(i-1,j):i*v for (i,j),v in self.items() if i})
    def copyrow(self,k):
        return {j:v for (i,j),v in self.items() if i==k}
    def addr(self,z,k,to=None,f=1):
        e=k if to is None else to
        for j,v in z.copyrow(k).items():
            if v and e+j<=N:self[e,j]=v*f
    def along(self,sg):
        return [sum(self.get((i,k-i),0)*sg**(k-i) for i in range(k+1)) for k in range(N+1)]
    def fixed(self):return [self.get((j,0),0) for j in range(N+1)]

G=F('.1'); theta=F('.65'); s=mp.sin(theta);c=mp.cos(theta);go=3*mp.pi*G/2
def bump2(r):
    return 0 if r<=1 or r>=2 else F('.75')*mp.exp(8-2/((r-1)*(2-r)))
def fade(r,name):
    if not isinstance(r,J): z=mp.tanh(4*(r-F('1.5')))
    else:z=(4*(r-F('1.5'))).tanh()
    return {'const':F(1),'odd':z,'rise':(1+z)*F('.5'),'fall':(1-z)*F('.5')}[name]
def a2(r):
    if not isinstance(r,J):y=bump2(r)
    else:y=((J(8)-J(2)/((r-1)*(2-r))).exp())*F('.75')
    return r*s*y/(8*go*c*c)
def exact_m(r,name):
    return mp.quad(lambda u:4*mp.pi*(s/c)**2/go*bump2(u)*mp.cos(F('.6')*fade(u,name)),[1,(1+r)/2,r])
def init(r0,m0,name,sg):
    R=J(r0);m=J(m0)
    for k in range(N):
        Rr=(1-(2*G*m)/R).sqrt()
        Y=((J(8)-J(2)/((R-1)*(2-R))).exp())*F('.75')
        alpha=F('.6')*fade(R,name)
        cos=((1j*alpha).exp()).real() if isinstance(alpha,J) else mp.cos(alpha)
        mrate=4*mp.pi*(s/c)**2/go*Y*cos*Rr
        R[0,k+1]=Rr.get((0,k),0)/(k+1)
        m[0,k+1]=mrate.get((0,k),0)/(k+1)
    z=F(sg)*J(F('.6')*fade(R,name)); amp=a2(R).sqrt()
    ep=(z*(mp.j/2)).exp();em=ep.conj();cs=(ep+em)*F('.5');si=(em-ep)*F('.5')
    p=J(mp.exp(mp.j*theta)); ph=(z*(mp.j*c/2)).exp()
    h=[amp*ph*(cs+si*pc) for pc in [p,J(1),p.conj(),J(1)]]
    h[1]=amp*ph*(cs*p+si);h[3]=amp*ph*(cs*p.conj()+si)
    return R,J(),h,a2(R),z
def geom_q(h):
    return 2*(h[0].conj()*h[1]-h[2].conj()*h[3]).imag()
def calc(r0,m0,name,sg):
    R,S,h,a,z=init(r0,m0,name,sg)
    U0=(R.dx())
    for k in range(N):
        w=S.exp();Ri=R.inv();lam=w*Ri
        Q=geom_q(h)
        P=R.dt(); Rx=R.dx(); W=8*mp.pi*G*w*Q*(Ri**2)-(w*w+P*P-Rx*Rx)*Ri
        acc=Rx.dx()+W; bcc=S.dx().dx()-W*Ri-8*mp.pi*G*w*Q*(Ri**3)
        hd=[]
        for u,v in [(0,1),(2,3)]:
            sign=1 if u==0 else -1
            hd.extend([-sign*(h[v].dx()+lam*h[v]),-sign*(h[u].dx()-lam*h[u])])
        for j in range(4):h[j].addr(hd[j],k,k+1,F(1)/(k+1))
        if k+2<=N:
            z0=F(1)/((k+1)*(k+2))
            R.addr(acc,k,k+2,z0); S.addr(bcc,k,k+2,z0)
    expS=(-2*S).exp()
    return [geom_q(h).fixed(),R.fixed(),S.fixed(),(expS*(R.dt()+R.dx())).along(1),(expS*(R.dt()-R.dx())).along(-1)], a,z,U0
def main():
    pts=[('const','1.5'),('odd','1.32'),('odd','1.5'),('odd','1.64'),('rise','1.5'),('fall','1.5')]
    lengths=[F(".0001"),F(".001"),F('.005'),F('.01'),F('.02'),F('.04')]
    results=[]
    for name,r in pts:
        r=F(r);m=exact_m(r,name)
        P,a,z,ux=calc(r,m,name,1);M,*_=calc(r,m,name,-1)
        D=[[b-a for a,b in zip(mm,pp)] for pp,mm in zip(P,M)]
        A=a*(z.dx()**3)
        la=1/r; ld=-ux.get((0,0),0)/r**2
        pred=32*c*s*s*(la*A.get((0,1),0)-4*ld*A.get((0,0),0))
        u6=8*mp.pi*G*pred/r**2
        for k,expected,n in [(0,pred,5),(1,u6,7),(3,u6,6),(4,u6,6)]:
            assert max(map(abs,D[k][:n]))<F('1e-52'),(k,D[k][:n])
            assert abs(factorial(n)*D[k][n]-expected)<F('1e-49'),(k,factorial(n)*D[k][n],expected)
        assert max(abs(P[0][k]-(-1)**k*M[0][k]) for k in range(N-1))<F('1e-51')
        ev=lambda j,t,n:sum(D[j][k]*t**k for k in range(n+1))
        evals=[]
        for t in lengths:
            ev9=[ev(j,t,9) for j in [3,4]];ev10=[ev(j,t,10) for j in [3,4]]
            ev7=[ev(j,t,7) for j in [3,4]]
            evals.append(dict(t=float(t),ray=maplist(ev10),fraction_of_leading=maplist([v/(u6*t**6/720) for v in ev10]) if abs(u6)>F('1e-45') else None,order9_to10=maplist([abs(u-v) for u,v in zip(ev9,ev10)]),order7_to10=maplist([abs(u-v) for u,v in zip(ev7,ev10)])))
        item=dict(shape=name,r=float(r),m=float(m),Rx=float(ux.get((0,0),0)),Q5=float(pred),U6=float(u6),q_coefficients=maplist(D[0][:9]),r_coefs=maplist(D[1][:10]),S_coefs=maplist(D[2][:10]),Uout=maplist(D[3][:11]),Uin=maplist(D[4][:11]),evals=evals)
        results.append(item);print(name,r,mp.nstr(pred,15),mp.nstr(u6,15),evals[1],flush=True)
    Path('jets.json').write_text(json.dumps(results,indent=2)+'\n')
def maplist(x):return [float(y) for y in x]
if __name__=='__main__':main()
