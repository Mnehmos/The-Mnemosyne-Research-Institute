import numpy as np, json
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline
SQ=np.sqrt(3.)
def pot(f,g=1.):
    x=np.exp(-2*f/SQ); z=-np.expm1(-2*f/SQ)
    return z*z/(16*g),x*z/(4*SQ*g)

def source(x,xu,xv):
    r,f,s=x; ru,fu,su=xu; rv,fv,sv=xv
    V,V1=pot(f)
    O=np.exp(2*s)
    return np.array([-ru*rv/r-O/(4*r)+O*r*V/2,
                     -(ru*fv+rv*fu)/r-O*V1/4,
                     ru*rv/r**2+O/(4*r**2)-fu*fv])

def interpolate_axes(u,b,c):
    def rr(t,z):
        return [z[1],-z[0]*(b+c*t)**2]
    end=u[-1]
    s=solve_ivp(rr,[0,end],[1,-b/SQ if b or c else -.5],rtol=2e-13,atol=2e-15,
                dense_output=True,max_step=.004,method="DOP853")
    assert s.success
    return np.transpose(np.array([s.sol(u)[0],-b*u-.5*c*u*u,np.zeros_like(u)]))

def patch(N,sign,b,c):
    U=.125*sign; V=.0625
    u=np.linspace(0,U,N+1); v=np.linspace(0,V,N+1)
    h=u[1]; k=v[1]
    X=np.zeros((N+1,N+1,3))
    X[:,0]=interpolate_axes(u,b,c); X[0,:,0]=1+.5*v
    for i in range(N):
      for j in range(N):
        a=X[i,j]; d=X[i+1,j]; e=X[i,j+1]
        pred=d+e-a
        for _ in range(4):
          x=(a+d+e+pred)/4
          xu=((d-a)+(pred-e))/(2*h); xv=((e-a)+(pred-d))/(2*k)
          pred=d+e-a+h*k*source(x,xu,xv)
        X[i+1,j+1]=pred
    D=np.gradient(X,h,axis=0,edge_order=2); E=np.gradient(X,k,axis=1,edge_order=2)
    DD=np.gradient(D,h,axis=0,edge_order=2); EE=np.gradient(E,k,axis=1,edge_order=2)
    r,f,s=X.transpose(2,0,1); ru,fu,su=D.transpose(2,0,1); rv,fv,sv=E.transpose(2,0,1)
    cu=DD[:,:,0]-2*su*ru+r*fu**2
    cv=EE[:,:,0]-2*sv*rv+r*fv**2
    y=ru-r*fu/SQ; x=rv-r*fv/SQ
    Jproduct=r*r*(-np.expm1(-2*f/SQ))/2
    core=np.s_[2:-2,2:-2]
    cs0=float(max(np.max(abs(cu[core])),np.max(abs(cv[core]))))
    out=dict(N=N,sign=sign,b=b,c=c,min_r=float(r.min()),min_outgoing_J=float(x.min()),min_ingoing_J=float(y.min()),
             max_ingoing_J=float(y.max()),max_ingoing_E=float(ru.max()),constraints_inner_max=cs0,
             misner_sharp_compactness_range=[float((1+4*ru*rv*np.exp(-2*s)).min()),float((1+4*ru*rv*np.exp(-2*s)).max())],
             max_abs_Jordan_curvature_product=float(np.max(abs(Jproduct))))
    if b and c==.35 and sign>0:
        j=N//2
        YY=CubicSpline(u,y[:,j]);XX=CubicSpline(u,x[:,j])
        aa=brentq(YY,u[0],u[-1]); PP=CubicSpline(u,Jproduct[:,j])
        out.update(probe_v=float(v[j]),marginal_u=float(aa),marginal_dYdu=float(YY(aa,1)),
                   marginal_outgoing_J=float(XX(aa)),marginal_curvature_product=float(PP(aa)),
                   both_positive_probe=[float(YY(.10)),float(XX(.10))])
    if not (b or c):
        exact=1+(v[None,:]-u[:,None])/2
        out["flat_error"]=float(np.max(abs(r-exact)))
    return out

def axis_reset(b=.15,L=.32,amp=.040):
    # Compact smooth polynomial with zero first derivative at both ends.
    # Start converging, possibly turn during pulse, and check exact log budget.
    def prof(q):
        z=q/L; return amp*16*z*z*(1-z)**2, amp*32*z*(1-z)*(1-2*z)/L
    def rr(t,w):
        r,ru,s=w; f,fu=prof(t)
        return [ru,-r*fu*fu,(ru/r)**2+fu*fu]
    ss=solve_ivp(rr,[0,L],[1,-b,0.],rtol=2e-13,atol=2e-15,max_step=.004,
                dense_output=True,method="DOP853")
    t=np.linspace(0,L,2001);r,ru,I=ss.sol(t); f,fu=prof(t)
    Y=ru/r-fu/SQ
    return dict(init_log_slope=float(Y[0]),final_log_slope=float(Y[-1]),max_log_slope=float(Y.max()),
                budget=float(I[-1]),identity_error=float(abs(Y[-1]-Y[0]+I[-1])),
                phi_prime_endpoints=[float(fu[0]),float(fu[-1])])
if __name__=="__main__":
    rows=[patch(N,sign,.15,.35) for N in (16,32,64,112) for sign in (-1,1)]
    controls=[patch(40,1,0.,0.),patch(40,1,.15,.020),axis_reset()]
    assert all(x["min_outgoing_J"]>0 and x["max_ingoing_E"]<0 for x in rows)
    assert min(x["marginal_dYdu"] for x in rows if x["sign"]>0)>0
    assert controls[0]["flat_error"]<1e-12
    assert controls[2]["identity_error"]<1e-10
    print(json.dumps(dict(final=rows,controls=controls),indent=2))
