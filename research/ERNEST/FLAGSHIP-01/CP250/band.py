"""Multi-radius branch comparison using unmodified CP249 initial constraints and vacuum traces."""
import json,csv
from pathlib import Path
from itertools import product
import numpy as np
from scipy.integrate import simpson,cumulative_simpson
from scipy.optimize import brentq
from collapse import construct,velocities,frame,rhs,G,source,diff
from vacuum import make_edge,step_edges
AR=np.r_[1.50,np.linspace(1.62,1.70,17)];T=.20
def ixinterp(x,y,z):
    # Cubic Lagrange point evaluation, exactly reproduces cubic spatial data.
    v=(z-x[0])/(x[1]-x[0]);i=np.floor(v).astype(int);u=v-i
    assert np.all((i>0)&(i<len(x)-2))
    return (-u*(u-1)*(u-2)*y[...,i-1]/6 +(u+1)*(u-1)*(u-2)*y[...,i]/2 -(u+1)*u*(u-2)*y[...,i+1]/2 +(u+1)*u*(u-1)*y[...,i+2]/6)
def root(time,y):
    hits=np.flatnonzero((y[:-1]<-1e-9)&(y[1:]>1e-9))
    if not len(hits):return None
    i=hits[0];return float(time[i]+(time[i+1]-time[i])*(-y[i])/(y[i+1]-y[i]))
def sim(dx,b,a,cfl):
    x=np.linspace(.08,3.68,round(3.60/dx)+1)
    H,z,sol=construct(x,b,False,a)
    anchors=np.array([float(sol.sol(r)[1]) for r in AR])
    edge=[]
    for ix,rm in [(x[:2],0.),(x[-2:],2*G*z['mass'])]:
        mid=float(np.mean(ix));anchor=brentq(lambda r:sol.sol(r)[1]-mid,0,4.5,xtol=8e-15)
        edge.append(make_edge(T,ix,rm,anchor,lambda r:velocities(r,b)))
    assert max(np.max(abs(edge[0](0)-H[:,:2])),np.max(abs(edge[1](0)-H[:,-2:])))<4e-12
    order=round(1/cfl); dt=dx/order; time=np.arange(round(T/dx)+1)*dx
    xs=np.stack([anchors.copy(),anchors.copy()]); U=[]; flow=[]; strips=[]; check=[]; cc=[]; mixed=[]; xprev=None; velocity_prev=None
    # beta<=.1 uses same smooth family; no near-trapping search.
    for i,t in enumerate(time):
        ans,d=rhs(H,dx,0.,True);R,S,P,V,Rx,Sx,Px,Rxx,rho,pr,pt,f,n,j=d
        C=np.exp(2*S); G0=(Rx*Rx-P*P)/C; m=R*(1-G0)/(2*G)
        ue=(P+Rx)/C; ui=(P-Rx)/C; rp=rho+pr+2*f; rn=rho+pr-2*f
        qq=n.sum(0);jj=j[0]-j[1];vN=np.divide(jj,qq,out=np.zeros_like(qq),where=qq>2e-5)
        vE,eligible=frame(rho,pr,f)
        I=np.stack([vE,vN]); pathvec=np.stack([R,S,P,Rx,rho,rp,rn,ue,ui,qq,rho+pr-2*abs(f)])
        prd=vE if i==0 else None
        if i:
            predictor=xs+dx*velocity_prev
            xs+=dx/2*(velocity_prev+np.stack([np.interp(predictor[0],x,vE),np.interp(predictor[1],x,vN)]))
        velocity_prev=np.stack([np.interp(xs[0],x,vE),np.interp(xs[1],x,vN)])
        def measurements(s):
            r,ss,p,rx,ro,qp,qm,vp,vm,n0,det=ixinterp(x,pathvec,s)
            ve,vn=[np.interp(s,x,z) for z in I]; good=(abs(ve)<1-1e-7)&(abs(vn)<1-1e-7); det=np.where(good,det,-1.)
            return np.stack([r,(p+ve*rx)*np.exp(-ss)/np.sqrt(np.maximum(1-ve*ve,1e-14)),(p+vn*rx)*np.exp(-ss)/np.sqrt(np.maximum(1-vn*vn,1e-14)),ro,qp,qm,vp,vm,n0,det])
        aa=measurements(anchors)
        ff=np.stack([measurements(xs[0]),measurements(xs[1])])
        flow.append(ff);mixed.append(aa)
        sc=(x>=anchors[1])&(x<=anchors[-1]); assert sc.any()
        eE=(P+vE*Rx)*np.exp(-S)/np.sqrt(np.maximum(1-vE*vE,1e-14))
        eN=(P+vN*Rx)*np.exp(-S)/np.sqrt(np.maximum(1-vN*vN,1e-14))
        incl=np.stack([eE,eN,rho,rp,rn,ue,-ui,qq,G0,(rho+pr)-2*abs(f)])
        # Wider strip contains both null characteristics from the pre-fixed launch band.
        tube=(x>=anchors[1]-t-dx)&(x<=anchors[-1]+t+dx)
        curv=pr-pt
        mu=np.clip(np.divide(-f,curv,out=np.zeros_like(f),where=curv>0),-1,1)
        all_nec=np.where(curv>0,rho+pt+2*f*mu+curv*mu*mu,np.minimum(rp,rn))
        typ=(rho+pr-2*abs(f)>0)
        root0=np.sqrt(np.maximum((rho+pr+2*f)*(rho+pr-2*f),0))
        re=.5*(rho-pr+root0);pe=.5*(pr-rho+root0)
        dec=re-np.maximum(abs(pe),abs(pt))
        strips.append(np.r_[np.min(incl[:,sc],axis=1),np.min(np.minimum(rp,rn)[tube]),np.min(G0[tube]),np.max(abs(vN[sc])),np.max(abs(vE[sc])),
                         np.min(all_nec[tube]),np.min(dec[tube]),float(np.all(typ[tube]))])
        U.append(np.stack([ixinterp(x,np.stack([ue,-4*np.pi*G*R*rp,rp]),anchors+t),ixinterp(x,np.stack([ui,-4*np.pi*G*R*rn,rn]),anchors-t)]))
        inset=(x>=x[0]+t+.12-1e-12)&(x<=x[-1]-t-.12+1e-12);ix=np.flatnonzero(inset);lo,hi=ix[[0,-1]]
        hm=ans[2].real+Rxx-2*(V*P+Sx*Rx)+4*np.pi*G*R*C*(rho+pr);pm=Px-Sx*P-V*Rx+4*np.pi*G*R*C*f
        mx=diff(m,dx)[0]-4*np.pi*R**2*(rho*Rx-f*P)
        check.append([min(G0[inset]),max(abs((hm-2*pm)[inset])),max(abs((hm+2*pm)[inset])),max(abs(mx[inset])),np.sum(inset&(ue>0)&(ui>0)),np.sum(inset&(ue<0)&(ui<0))])
        cc.append([simpson(n[:,lo:hi+1],x=x[lo:hi+1],axis=1),np.array([1,-1])*(j[:,lo]-j[:,hi])-n[:,lo]-n[:,hi]])
        for k in range(order if i<len(time)-1 else 0):H=step_edges(H,t+k*dt,dt,dx,0.,*edge,rhs)
    u=np.asarray(U);f=np.asarray(flow);s=np.asarray(strips);qc=np.asarray(cc); checks=np.asarray(check)
    cled=qc[:,0]-qc[0,0]-cumulative_simpson(qc[:,1],x=time,axis=0,initial=0.)
    integ=cumulative_simpson(u[:,:,1],x=time,axis=0,initial=0.);err=u[:,:,0]-u[0,:,0]-integ
    yes=(s[:,0]>1e-4)&(s[:,1]>1e-4)&(s[:,2]>1e-4)&(s[:,3]>1e-4)&(s[:,4]>1e-4)&(s[:,5]>0)&(s[:,6]>0)&(s[:,7]>1e-4)&(s[:,8]>0)&(s[:,9]>2e-5)&(s[:,12]<1-1e-7)&(s[:,13]<1-1e-7)
    tube_yes=yes&(s[:,10]>1e-4)&(s[:,11]>0)
    bothpaths=np.zeros(len(time),bool)
    for i in range(len(time)):
        bothpaths[i]=np.all(f[i,0,1,1:]>1e-4)&np.all(f[i,1,2,1:]>1e-4)&np.all(f[i,:,3:6,1:]>1e-4)&np.all(f[i,:,9,1:]>2e-5)&np.all(f[i,:,8,1:]>1e-4)
    span=lambda e:[float(time[e][0]),float(time[e][-1]),int(sum(e))] if any(e) else None
    measure=[]
    for j,r0 in enumerate(AR):
       ts=[root(time,f[:,0,1,j]),root(time,f[:,1,2,j])]
       measure.append(dict(r=float(r0),E=ts[0],N=ts[1],vE0=float(f[0,0,1,j]),vN0=float(f[0,1,2,j])))
    ref=np.argmin(abs(time-.06)); q=dict(full_NEC_min_through_verified_window=float(np.min(s[time<=time[(tube_yes&bothpaths)].max(),14])) if any(tube_yes&bothpaths) else None, beta=b,phase=a,dx=dx,cfl=cfl,anchor_x=anchors.tolist(),all_events=span(yes),all_paths=span(bothpaths),all_events_and_paths_with_positive_ray_tube=span(tube_yes&bothpaths),optical_start_min_minrays=np.min(u[0,:,0,1:],axis=1).tolist(),
      at_006=dict(strip=s[ref].tolist(),path_ve_min=float(np.min(f[ref,0,1,1:])),path_vn_min=float(np.min(f[ref,1,2,1:])),ray_ledger_max=np.max(integ[ref,:,1:],axis=1).tolist(),ray_ledger_min=np.min(integ[ref,:,1:],axis=1).tolist()),
      steps=len(time),constraint=checks[:,1:4].max(0).tolist(),causal_strip_min_F=float(min(checks[:,0])),anti=int(sum(checks[:,4])),trap=int(sum(checks[:,5])),ledger_error=float(np.max(abs(err))),charge_error=float(np.max(abs(cled))),flow_turns=measure)
    arrays=np.column_stack([time,s,yes,bothpaths,tube_yes,
       f[:,0,1,0],f[:,1,2,0],np.min(f[:,0,1,1:],axis=-1),np.min(f[:,1,2,1:],axis=-1),
       np.max(integ[:,0,1:],axis=-1),np.max(integ[:,1,1:],axis=-1)])
    return q,arrays
if __name__=='__main__':
    cases=[(.005,b,.6,.25) for b in [0.,.01,.025,.05,.10]]+[(.005,b,-.6,.25) for b in [.025,.05]]
    cases +=[(.01,.025,.6,.25),(.0025,.025,.6,.25),(.0025,.025,.6,.125)]
    Z=[];rows=[]
    for i,c in enumerate(cases):
        a,v=sim(*c);Z.append(a);rows.extend(np.c_[np.full(len(v),i),v]); print(c,a['all_events'],a['all_paths'],a['all_events_and_paths_with_positive_ray_tube'],a['at_006'],a['ledger_error'],flush=True)
        Path('results.json').write_text(json.dumps(Z,indent=1)+'\n')
    np.savetxt('strips.csv',np.array(rows),delimiter=',',header='case,t,vE,vN,rho,qplus,qminus,Uplus,minus_Uminus,n,F,enthalpy_margin,tube_min_q,tube_min_F,current_speed,energy_speed,tube_min_full_NEC,tube_min_DEC_if_typeI,tube_all_typeI,events_ok,both_paths_ok,events_and_ray_tube_ok,center_vE,center_vN,min_path_vE,min_path_vN,max_ledger_plus,max_ledger_minus',comments='')
