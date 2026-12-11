"""Run: python verify.py. mpmath only. Units ell=hbar=c=1."""
import csv
import mpmath as m

def f(x,a): return -a*m.exp(-x*x/2)
def pp(x,a): return m.exp(2*f(x,a))
def middle(x,y,a):
    return m.quadgl(lambda z: pp(y+(x-y)*z,a),[0,1])
def cov(x,y,a):
    return -m.log(middle(x,y,a))/(4*m.pi)
def cd(x,y,a):
    return -((pp(x,a)/middle(x,y,a)-1)/(x-y) if x!=y else m.diff(lambda z:f(z,a),x))/(4*m.pi)
def cdd(x,y,a):
    if x==y:
        b,c=[m.diff(lambda z:f(z,a),x,j) for j in (1,2)]
        return (b*b-c)/(12*m.pi)
    return -(pp(x,a)*pp(y,a)/middle(x,y,a)**2-1)/(4*m.pi*(x-y)**2)
def center(t,a):
    b,c,d,e=[m.diff(lambda z:f(z,a),t,j) for j in (1,2,3,4)]
    return -(e-2*b*d-4*c*c+4*b*b*c-2*b**4)/(240*m.pi**2)
def source(t,r,a):
    if r==0:
        val=center(t,a); return val,val,2*val
    u,v=t-r,t+r
    D=cov(v,v,a)+cov(u,u,a)-2*cov(v,u,a)
    av=cd(v,v,a)-cd(v,u,a); au=cd(u,v,a)-cd(u,u,a)
    den=4*m.pi*r*r
    V=(cdd(v,v,a)-av/r+D/(4*r*r))/den
    U=(cdd(u,u,a)-au/r+D/(4*r*r))/den
    W=(-cdd(u,v,a)+(av+au)/(2*r)-D/(4*r*r))/den
    return U,V,2*W
def densities(t,r,a):
    u,v,o=source(t,r,a); return u+v,v-u,o
def bisol(t,r,s,h,a):
    # Independently differentiate the entire 4D two-point function.
    u,v,x,y=t-r,t+r,s-h,s+h
    return (cov(v,y,a)-cov(v,x,a)-cov(u,y,a)+cov(u,x,a))/(4*m.pi*r*h)
def deriv_fd(t,r,a,h):
    return (bisol(t+h/2,r+h/2,t+h/2,r+h/2,a)
          -bisol(t+h/2,r+h/2,t-h/2,r-h/2,a)
          -bisol(t-h/2,r-h/2,t+h/2,r+h/2,a)
          +bisol(t-h/2,r-h/2,t-h/2,r-h/2,a))/(4*h*h)
def n(x): return m.nstr(x,17)
def put(w,k,params,vals):
    w.writerow([k,":".join(n(x) for x in params),*[n(x) for x in vals]])
def ray(u,v,a):
    return source((u+v)/2,(v-u)/2,a)[0]
def affine(v,entry,a):
    return m.quadgl(lambda u:ray(u,v,a),[entry,(entry+v)/2,v])
def run():
    with open("checks.csv","w",newline="") as out:
        w=csv.writer(out);w.writerow(["test","parameters","values..."])
        m.mp.dps=45
        A=[m.mpf(x) for x in (".1",".3",".5","1","2")]
        for a in A:
            for t in (0,1,2):
                for r in map(m.mpf,("0",".0001",".005",".02",".1",".25",".5","1","2")):
                    uv=source(t,r,a)
                    put(w,"stress_U_V_Omega", [a,t,r],uv)
                v=center(t,a)
                assert abs(source(t,m.mpf(".0001"),a)[0]-v)<m.mpf("4e-6")
        for a in A:
            assert center(0,a)>0
        for a in A[:-1]:
            s=source(1,m.mpf(".1"),a)
            assert max(s[:2])<0
        for t,r in [(0.25,.4),(1,.2),(1.3,.35),(2,.55)]:
            t,r=map(m.mpf,(t,r));a=A[2]; h=m.mpf("1e-5")
            U,V,O=source(t,r,a)
            q0=deriv_fd(t,r,a,h);q1=deriv_fd(t,r,a,h/2)
            error=abs(V-(4*q1-q0)/3)
            T=lambda x,y:densities(x,y,a)
            rho,j,o=T(t,r)
            dt=lambda i:(T(t+h,r)[i]-T(t-h,r)[i])/(2*h)
            dr=lambda i:(T(t,r+h)[i]-T(t,r-h)[i])/(2*h)
            er=dt(0)-dr(1)-2*j/r
            pr=dr(0)+2*(rho-o)/r-dt(1)
            put(w,"independent_point_split_Ward",[a,t,r],[error,er,pr])
            assert error<m.mpf("1e-16") and max(abs(er),abs(pr))<m.mpf("1e-7")
        for R in (2,6):
            for t in (0,1):
                a=A[2]; u,v=t-R,t+R
                D=cov(v,v,a)+cov(u,u,a)-2*cov(v,u,a)
                rhs=m.quadgl(lambda x:cdd(x,x,a),[u,t,v])-D/(2*R)
                F=lambda r:4*m.pi*r*r*densities(t,r,a)[0]
                q1=m.quadgl(F,[0,m.mpf(".1"),1,R],maxdegree=6)
                q2=m.quadgl(F,[0,m.mpf(".1"),1,R],maxdegree=8)
                put(w,"energy_R_analytic_quad1_quad2",[a,t,R],[rhs,q1,q2,q2-rhs])
                assert abs(q2-rhs)<m.mpf("1e-19")
        for a in A:
            for v in map(m.mpf,(".5","1","1.5","2","3","4")):
                for u in (-m.mpf(6),v-m.mpf(".5"),v-m.mpf(".2")):
                    I=affine(v,u,a)
                    put(w,"affine_integral_and_signed_fraction_per_G",[a,v,u],[I,-4*m.pi*(v-u)*I])
        for dps in (22,32,52):
            with m.workdps(dps):
                put(w,"precision_control",[dps],[affine(m.mpf("1.5"),-6,A[2]),affine(1,m.mpf(".5"),A[2])])
if __name__=="__main__": run()
