"""CP111: compressed homogeneous test, not a spherical pressure-star simulation."""
import math,json
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.optimize import brentq,minimize_scalar
rt=math.sqrt(3.)
def eos(D,ds,z):
    # z='switch' has p/D->2/3; control matches p=D^2/(3 ds)+O(D^3).
    a,b=(2/3,ds) if z=='switch' else (1/3,ds/2)
    x=D/b
    if x<1e-4:
        h=x*x*(.5-x/3+x*x/4-x*x*x/5)
    else:h=x-np.log1p(x)
    return a*b*h,a*x/(1+x)
def Fstar(D,d,z):
    p,_=eos(D,d,z);return 1+2*(D-3*p)/3
def nbar_log_relative(D,D0,d,z):
    return quad(lambda u:math.exp(u)/(math.exp(u)+eos(math.exp(u),d,z)[0]),
                math.log(D0),math.log(D),epsabs=2e-10,epsrel=2e-10)[0]
def state(y,d,z,K):
    logb,h,phi,pi,logD=y
    N=math.exp(phi/rt); F=N*N; D=math.exp(logD);p,cs=eos(D,d,z)
    V=3/8*np.expm1(-2*phi/rt)**2
    Vp=(1.5/rt)*np.exp(-4*phi/rt)*np.expm1(2*phi/rt)
    X=K*math.exp(-2*logb)
    dE=D/F**2;pE=p/F**2;HJ=N*(h-pi/rt)
    hp=X-dE-pE-pi*pi
    pp=-3*h*pi-Vp+(dE-3*pE)/rt
    Hp=F*(hp-pp/rt+(pi/rt)*(h-pi/rt))
    C=3*(h*h+X)-(2*dE+pi*pi+2*V)
    rel=abs(C)/(1+3*(h*h+abs(X))+2*dE+pi*pi+2*V)
    dlogD=-3*(1+p/D)*(h-pi/rt)
    return np.array([h,hp,pi,pp,dlogD]),HJ,Hp,rel
def tracked(x0,ds,eta,z):
    D=x0*ds;p,cs=eos(D,ds,z);F=Fstar(D,ds,z);N=math.sqrt(F)
    phi=.5*rt*math.log(F);V=3/8*(1-1/F)**2
    B=-rt*(D+p)*(1-3*cs)/F
    q=1+2*B/rt
    assert F>0 and q>0
    E=(2*D/(F*F)+2*V)/3
    hj=-math.sqrt((1-eta)*E/q)
    pi=B*hj
    h=hj+pi/rt
    return np.array([math.log(N),h,phi,pi,math.log(D)]),eta*E*F
def evalrun(x0,ds,eta,z,tol=2e-9,scale=1.):
    y0,K=tracked(x0,ds,eta,z); h0=state(y0,ds,z,K)[1]
    D0=math.exp(y0[4])
    assert state(y0,ds,z,K)[3]<1e-14 and h0<0
    def dyn(t,y):return state(y,ds,z,K)[0]
    def turning(t,y):return state(y,ds,z,K)[1]
    def cutD(t,y):return math.log(50.)-y[4]
    def cutF(t,y):return y[2]-.5*rt*math.log(.10)
    def cutH(t,y):return 16-abs(y[1])
    def ts(t,y):return math.exp(y[4])-3*eos(math.exp(y[4]),ds,z)[0]
    def eq0(t,y):return Fstar(math.exp(y[4]),ds,z)
    turning.direction=1;turning.terminal=True;ts.direction=-1;eq0.direction=-1
    for f in (cutD,cutF,cutH):f.terminal=True;f.direction=-1
    ev=(turning,cutD,cutF,cutH,ts,eq0)
    tr=solve_ivp(dyn,[0.,max(80.,20/abs(h0))],y0,rtol=tol,atol=tol*.08,
                 max_step=scale*.25,method='DOP853',events=ev,dense_output=True)
    assert tr.success
    times=np.unique(np.r_[np.linspace(0,tr.t[-1],300),tr.t])
    YY=tr.sol(times)
    h=np.array([state(y,ds,z,K)[1:] for y in YY.T]); t0=tr.t[-1]
    N=np.exp(YY[2]/rt);f=np.exp(2*YY[2]/rt);D=np.exp(YY[4])
    a=np.exp(YY[0]-YY[2]/rt)
    y=YY[:,-1];hstop=state(y,ds,z,K)
    baryon=nbar_log_relative(D[-1],D0,ds,z)+3*math.log(a[-1])
    assert abs(baryon)<3e-7
    # At initial time a_J=1; projection of the exact Jordan constraint during evolution.
    XJ=K/(a*a);Pi=YY[3];Fdot=2*f*N*Pi/rt
    R=3*(f-1);jres=3*f*(h[:,0]**2+XJ)-(2*D+R*R/12-3*h[:,0]*Fdot)
    jrel=np.max(abs(jres)/(1+3*f*(h[:,0]**2+abs(XJ))+2*D+R*R/12+3*abs(h[:,0]*Fdot)))
    assert jrel<5e-7 and np.max(h[:,2])<5e-7
    reason=next((s for i,s in enumerate(['bounce','density limit','F limit','Einstein-H limit']) if len(tr.t_events[i])), 'time limit')
    assert eta>0 or reason!='bounce'
    def evdata(i):
        if not len(tr.t_events[i]):return None
        t=float(tr.t_events[i][0]); y=tr.sol(t)
        return dict(tE=t,D_J=float(np.exp(y[4])),F=float(np.exp(2*y[2]/rt)),HJ=state(y,ds,z,K)[1],F_required=float(np.sqrt(1+8*np.exp(y[4])/3)))
    return dict(x0=x0,ds=ds,eta=eta,eos=z,tol=tol,step_scale=scale,reason=reason,tE=t0,
            tJ=float(quad(lambda t:float(np.exp(-tr.sol(t)[2]/rt)),0,t0,epsabs=5e-9,limit=600)[0]),
            trace_cross=evdata(4),screen_lost=evdata(5),Dstop=float(D[-1]),Fmin=float(min(f)),
            Fstop=float(f[-1]),astop=float(a[-1]),HJ0=float(h[0,0]),HJstop=float(h[-1,0]),
            max_HJ=float(max(h[:,0])),max_HJdot=float(max(h[:,1])),
            max_F_over_turn_requirement=float(np.max(f/np.sqrt(1+8*D/3))),
            HJdotstop=float(hstop[2]),max_constraint=float(max(h[:,2])),max_J_constraint=float(jrel),baryon_log_res=float(baryon))
def prepared():
    # At m=1, gamma=1/6. Choose X_J=.05, H'_J=.1, derive D from exact constraint.
    X=.05;Hp=.1;D=(3*X+3*(X*X-Hp*Hp))/2;F=1+2*(Hp+X)
    N=math.sqrt(F); K=X
    y0=np.array([math.log(N),0.,rt*math.log(N),0.,math.log(D)])
    a=state(y0,.05,'switch',K);assert max(abs(a[1]),abs(a[2]-Hp),a[3])<1e-14
    assert abs(Hp-((F**2-1)/4-2*D/3)/F)<1e-14
    fn=lambda t,y:state(y,.05,'switch',K)[0]
    v=[]
    for t in [-.2,.2,1.0,2.0,3.0]:
      z=solve_ivp(fn,[0,t],y0,method='DOP853',rtol=2e-12,atol=2e-13)
      assert z.success
      end=z.y[:,-1]; b=state(end,.05,'switch',K)
      v.append(dict(t=t,HJ=float(b[1]),HJ_dot=float(b[2]),constraint=float(b[3])))
    assert v[0]['HJ']<0<v[1]['HJ'] and v[-1]['HJ']<0
    return dict(D=D,F=F,F_min_bounce=np.sqrt(1+8*D/3),F_screen=Fstar(D,.05,'switch'),X=X,Hp=Hp,endpoints=v)
def screen_gate():
    x=brentq(lambda x:x-3*eos(x,1.,'switch')[0],1.,4.)
    def slope(x,z):
      p,c=eos(x,1.,z)
      return 2*(x-3*p)/3-(1-3*c)*(x+p)
    b={}
    for z in ['switch','control']:
      opt=minimize_scalar(lambda x:slope(x,z),bounds=(0.,2.),method='bounded',options={'xatol':1e-14})
      b[z]=dict(x_min=float(opt.x),coef_min=float(opt.fun))
    return dict(trace_cross=x,cs2=eos(x,1.,'switch')[1],min_fixed_number_coeff=b)
if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('--fast',action='store_true');a=p.parse_args()
 grid=[(x,d,eta,z) for z in ['switch','control'] for x in [.03,.12,.28] for d in [.015,.05,.20,.75] for eta in [-.25,0.,.5,.95]]
 if a.fast:grid=grid[::13]
 data=[evalrun(*q) for q in grid]
 ends=[q for q in data if q['trace_cross'] is not None]
 picks=[]
 for z in ['switch','control']:
   for eta in [0.,.95]:
     picks.append((.12,.20,eta,z))
 picks.extend([(q['x0'],q['ds'],q['eta'],q['eos']) for q in data if q['reason']=='bounce'][:8])
 paired=[dict(coarse=evalrun(*q),fine=evalrun(*q,tol=2e-11,scale=.5)) for q in dict.fromkeys(picks)]
 assert all(p['coarse']['reason']==p['fine']['reason'] for p in paired)
 out=dict(rows=data,paired=paired,prepared=prepared(),screen=screen_gate())
 with open('check_fast.json' if a.fast else 'check.json','w') as f:json.dump(out,f,indent=2)
 from collections import Counter
 print(len(data),Counter((q['eos'],q['reason']) for q in data),len(ends),'trace crossings',sum(q['screen_lost'] is not None for q in data),'screen losses')
 print(out['prepared'],out['screen'])
 for p in paired:print(p['coarse']['eos'],p['coarse']['eta'],p['coarse']['reason'],p['coarse']['tJ'],p['fine']['tJ'],p['fine']['max_J_constraint'])
