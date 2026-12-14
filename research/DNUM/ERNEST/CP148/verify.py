from decimal import Decimal as D,getcontext
from fractions import Fraction as F
import json
getcontext().prec=78
z=D(0); o=D(1); th=D(3); mstar=D(2)/3
fi=lambda x:1-x*x/6
A=lambda x:fi(x).sqrt()
f=lambda x:(1-x)**3*(x+3)/(6*x*x)
fp=lambda x:-(x-1)**2*(x*x+2*x+3)/(3*x**3)
def bisect(fun,lo,hi):
    assert fun(lo)*fun(hi)<0,(lo,hi,fun(lo),fun(hi))
    v=fun(lo)
    for it in range(190):
        m=(lo+hi)/2
        if fun(m)*v>0: lo=m
        else: hi=m
    return (lo+hi)/2
def model(d,k):
    x0=1-d
    aq=A(x0); b=f(x0).sqrt()
    u0=(aq-b)/x0
    p0=(fp(x0)/(2*b)+x0/(6*aq)-u0)/2
    def state(x):
        u=u0+(u0+p0)*((x0/x)**(2*(1+k))-1)/(1+k)
        p=p0+k*(u-u0)
        return x*u,u,p
    def N(x):
        S,u,p=state(x); ac=A(x); b=ac-S
        bp=-x/(6*ac)+u+2*p
        W=(f(x)-b*b)/2
        return x*W,W+x*(fp(x)-2*b*bp)/2
    rel=lambda x,chi: N(x)[0]+chi*d*d*(1/x-1/x0)/2
    # Solve exact saddle-node by extremizing chi of stationary radii.
    chistar=lambda x:2*x*x*N(x)[1]/d**2
    chirelease=lambda x:-2*N(x)[0]/(d*d*(1/x-1/x0))
    def extrema(g,low,high,is_max):
        lo=1-D(high)*d;hi=1-D(low)*d
        for _ in range(130):
            l=(2*lo+hi)/3;r=(lo+2*hi)/3
            if (g(l)>g(r))==is_max:hi=r
            else:lo=l
        x=(lo+hi)/2
        return g(x),(1-x)/d
    fold,yfold=extrema(chistar,'.65','.86',True)
    relcrit,yr=extrema(chirelease,'.55','.69',True)
    chi=D('.20'); beta=D('.02'); q2=D('.5')+chi*d*d
    m=mstar+chi*d*d/(2*x0)+beta*d**3
    fo=lambda x:f(x)+chi*d*d/x**2-2*(m-mstar)/x
    turn=bisect(lambda y:rel(1-y*d,chi)/d**3-beta, D('1.01'),D('2.0'))
    xh=bisect(fo,1-d,1-d/3)
    def vcalc(x):
        S,u,p=state(x)
        assert u>abs(p)>0
        bi=(fi(x)-fo(x)+S*S)/(2*S)
        bo=bi-S
        vv=bi*bi-fi(x)
        assert abs(vv-(bo*bo-fo(x))) < D('1e-68')*max(o,vv)
        return vv,bi,bo
    vt=vcalc(1-turn*d)[0]
    assert abs(vt)<D('1e-65') and vcalc(x0)[0]>0
    assert vcalc(xh)[0]>0 and vcalc(xh)[1]>0 and vcalc(xh)[2]>0
    xi=D(6).sqrt()
    for x in [x0,xh,o,o+d,D('1.5'),D('2'),xi,D('2.5'),D('10'),D('1000')]:
        v,bi,bo=vcalc(x)
        assert v>0 and bi>0
    assert fo(xi)<0 and vcalc(xi)[0]>0
    assert vcalc(D('2.5'))[2]<0
    assert fo(1-turn*d)>0 and fi(1-turn*d)>0
    return dict(delta=float(d),k=float(k),fold_chi=float(fold),fold_y=float(yfold),
                release_chi=float(relcrit),release_y=float(yr),kick_inner_turn_y=float(turn),
                exterior_cosmo_horizon_y=float((1-xh)/d),speed2_at_xi=float(vcalc(xi)[0]),
                speed2_over_x2_at_1000=float(vcalc(D('1000'))[0]/10**6))
assert (1-F(5,8))*(4*F(5,8)-1)/6==F(3,32)
assert F(1,8)==2*(F(3,4)-F(3,4)**2-F(1,2)+F(3,8))
r=[model(D(10)**(-j),k) for j in (4,6,8,10,12) for k in map(D,['0','.5','1'])]
for row in r:
    if row['delta']==1e-12:
        assert abs(row['fold_chi']-.125)<1e-5 and abs(row['release_chi']-.09375)<1e-5
        assert abs(row['fold_y']-.75)<1e-5 and abs(row['release_y']-.625)<1e-5
with open('result.json','w') as out: json.dump(r,out,indent=2);out.write('\n')
print(r[-2])
