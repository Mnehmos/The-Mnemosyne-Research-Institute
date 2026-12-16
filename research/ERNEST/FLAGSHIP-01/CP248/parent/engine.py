from init_shape import *
from scipy.integrate import cumulative_simpson, simpson
import csv, itertools
def signed(v,t):
    return cumulative_simpson(v,x=t,axis=0,initial=0.)
def case(dx,theta,alpha,on,cfl=.25):
    x=np.linspace(.10,3.70,round(3.60/dx)+1);g=g0 if on else 0.
    H,M0=initial(x,theta,alpha,on)
    dt=dx*cfl; ns=round(.8/dx); sub=round(1/cfl)
    ls=np.r_[np.round(np.arange(1.82,2.51,.04),8),np.round(np.arange(.50,1.83,.04),8),1.80,1.80]
    sgn=np.r_[np.full(18,-1),np.ones(34,int),-1,1]
    ids=np.round((ls-x[0])/dx).astype(int);assert np.max(abs(x[ids]-ls))<1e-12
    samples=[]; ds=[]; tubes=[]; track=[]; init_coeff=0.
    TT=np.arange(ns+1)*dx
    for it,t in enumerate(TT):
        D,DD=diff(H,dx);R,S,P,St=H[:4].real;c=H[4:].reshape(2,2,-1);cx=D[4:].reshape(2,2,-1)
        out,d=rhs(H,dx,g,True)
        _,_,_,_,Rx,Sx,Px,Rxx,rho,p,pt,f,n0,j0=d
        C=np.exp(2*S); inverse=1./C; RR=R**2; lm=np.exp(S)/R
        m=R*(1+inverse*(P*P-Rx*Rx))/(2*G)
        F=inverse*(Rx*Rx-P*P)
        U=inverse*(P+Rx);V=inverse*(P-Rx)
        n,delta,M,J,Q,Zd,ys,zs=bloch(c); A2=Q*Q+Zd*Zd; K=delta*delta-M*M
        ph=np.einsum('saq,pab,sbq->pq',c.conj(),pauli[1:],cx).imag; PY,PZ=ph
        qx=2*np.einsum('saq,ab,sbq,s->q',c.conj(),Y,cx,SIG).real
        zdx=2*np.einsum('saq,ab,sbq,s->q',c.conj(),Z,cx,SIG).real
        ax=2*(Q*qx+Zd*zdx)
        gq=-8*g*M*Zd/RR
        aq0=4*(-Q*PZ+Zd*PY);aq1=-4*lm*M*Zd
        dq=(-2*PZ)+gq
        qt=2*np.einsum('saq,ab,sbq,s->q',c.conj(),Y,out[4:].reshape(2,2,-1),SIG).real
        zt=2*np.einsum('saq,ab,sbq,s->q',c.conj(),Z,out[4:].reshape(2,2,-1),SIG).real
        qrt=2*(Q*qt+Zd*zt)
        k=ids+sgn*it
        lo=round((t+.08)/dx);hi=round((3.6-t-.08)/dx)
        good=(x>=x[0]+t+.08)&(x<=x[-1]-t-.08)
        deep=(x>=x[0]+t+.24)&(x<=x[-1]-t-.24)
        assert all(good[k]) and np.count_nonzero(good)>4
        rays=inverse[k]*(P[k]+sgn*Rx[k])
        force=-4*np.pi*G*R[k]*(rho[k]+p[k]+2*sgn*f[k])
        mixed=2*G*np.exp(S)/RR*(4*np.pi*Q-np.exp(S)*m)
        jnt=(mixed>1e-9)&(rho+p+2*abs(f)<-1e-9)&(rho>=-1e-9)
        if it==0:
            i=ids[-2];init_coeff=float(16*np.pi*G*gq[i]/RR[i])
        samples.append(np.column_stack([rays,force,Q[k],A2[k],gq[k],-2*PZ[k],sgn*qx[k],aq0[k],aq1[k],sgn*ax[k],rho[k],F[k],R[k]]))
        ds.append([min(F[good]),min(rho[deep]),int(np.count_nonzero(good&(U>1e-9)&(V>1e-9))),int(np.count_nonzero(good&jnt)),float(max(abs((qt-dq)[good]))),float(max(abs((qrt-aq0-aq1)[good])))])
        hm=out[2].real+Rxx-2*(St*P+Sx*Rx)+4*np.pi*G*R*C*(rho+p)
        pm=Px-Sx*P-St*Rx+4*np.pi*G*R*C*f
        mx=diff(m,dx)[0]-4*np.pi*R*R*(rho*Rx-f*P)
        track.append([max(abs((hm-2*pm)[good])),max(abs((hm+2*pm)[good])),max(abs(mx[good]))])
        tubes.append([simpson(n0[:,lo:hi+1],x=x[lo:hi+1],axis=1),SIG*(j0[:,lo]-j0[:,hi])-n0[:,lo]-n0[:,hi]])
        for _ in range(sub if it<ns else 0):H=step(H,dt,dx,g)
        assert np.isfinite(H).all() and min(H[0].real)>.07
    A=np.array(samples);foc=signed(A[:,:,1],TT);bi=signed(A[:,:,4:10],TT)
    tb=np.array(tubes);Dg=np.array(ds)
    changeq=A[:,:,2]-A[0,:,2];changea=A[:,:,3]-A[0,:,3]
    norm=A[0,:,0]*sgn
    assert min(norm)>0.5
    ing=np.arange(18); j=int(ing[np.argmax(np.max(foc[:,ing],axis=0)/norm[ing])])
    rec=foc[:,j]/norm[j];r0=int(np.argmax(rec))
    last=int(np.argmax(Dg[:,1]<-1e-5)) if (Dg[:,1]<-1e-5).any() else len(TT)
    retained=rec[:max(1,last)]
    pr= foc[:max(1,last),:18]/norm[None,:18]
    k,l=np.unravel_index(np.argmax(pr),pr.shape)
    best_pre_density_gate=dict(fraction=float(pr[k,l]),t=float(TT[k]),x0=float(ls[l]))
    comparison={str(float(l)):float(A[-1,k,0]) for k,l in enumerate(ls[:18])}
    Qled=[float(x) for x in bi[-1,j,:3]]; Aled=[float(x) for x in bi[-1,j,3:]]
    r=dict(theta=theta,alpha=alpha,on=on,dx=dx,cfl=cfl,mADM=float(M0[-1]),margins=[float(Dg[0,0]),float(min(Dg[:,0])),float(min(Dg[:,1])),float(min((A[:,:,0]*sgn).ravel()))],
           anti_nodes=int(Dg[:,2].sum()),joint_derivative_nodes=int(Dg[:,3].sum()),max_matter_rate_error=Dg[:,4:].max(0).tolist(),
           best_pre_density_gate=best_pre_density_gate,
           first_inset_density_below=float(TT[last]) if last<len(TT) else None, max_inward={'x0':float(ls[j]),'index':j,'t':float(TT[r0]),'relative':float(rec[r0]),
                       'while_entire_inset_rho_ge_minus_1e5_on_that_ray':float(max(retained)),
                       'at_end':float(rec[-1]),'initial_slope':float(A[0,j,0]),'final_slope':float(A[-1,j,0]),'peak_rho_on_ray':float(A[r0,j,10]),
                       'Q_ledger_rate_integrals':Qled,'A2_ledger_rate_integrals':Aled},
           null_mass_check=np.max(track,axis=0).tolist(),charge_check=np.max(abs(tb[:,0]-tb[0,0]-signed(tb[:,1],TT)),axis=0).tolist(),
           ray_checks=[float(np.max(abs(A[:,:,0]-A[0,:,0]-foc))),float(np.max(abs(changeq-bi[:,:,:3].sum(-1)))),float(np.max(abs(changea-bi[:,:,3:].sum(-1))))],
           initial_taylor_pair_second_derivative=init_coeff,end_slope_fixed_rays=comparison)
    fixed=[1,18+12,len(ls)-2,len(ls)-1,j]
    ids0=[int(round(t/dx)) for t in [.10,.20,.40,.80]]
    r['at_fixed_epochs']=[dict(t=float(TT[ii]),slope_center_in=float(A[ii,-2,0]),Q_center_in=float(A[ii,-2,2]),
        q_contact_integral=float(bi[ii,-2,0]),q_phase_integral=float(bi[ii,-2,1]),q_advection_integral=float(bi[ii,-2,2]),
        a2_phase_integral=float(bi[ii,-2,3]),a2_angular_integral=float(bi[ii,-2,4]),a2_advection_integral=float(bi[ii,-2,5])) for ii in ids0]
    data=[]
    for k in sorted(set(fixed)):
        for j,t in enumerate(TT): 
            data.append(dict(t=float(t),x0=float(ls[k]),inward=bool(sgn[k]<0),best_inward=bool(k==fixed[-1]),slope=float(A[j,k,0]),focal_ledger=float(foc[j,k]),
                Q=float(A[j,k,2]),capacity_squared=float(A[j,k,3]),Q_contact=float(bi[j,k,0]),Q_phase=float(bi[j,k,1]),Q_advection=float(bi[j,k,2]),
                capacity_gradient=float(bi[j,k,3]),capacity_angular=float(bi[j,k,4]),capacity_advection=float(bi[j,k,5]),min_rho_inset=float(Dg[j,1]),rho_ray=float(A[j,k,10]),min_F=float(Dg[j,0])))
    return r,data,A,TT,ls,sgn
def backwards():
    x=np.linspace(.1,3.7,361); dt=.0025
    r=[]
    for t,g in itertools.product([.35,.65],[True,False]):
        P,_=initial(x,t,.6,g);R,_=initial(x,t,-.6,g)
        ge=g0 if g else 0.
        val=0.;eq=0.;ferr=0.
        for i in range(321):
            val=max(val,float(np.max(abs(reverse(P)-R))))
            if i%20==0:
                a=rhs(P,.01,ge); b=rhs(R,.01,ge)
                eq=max(eq,float(np.max(abs(reverse(a)+b))))
                _,p,*_=source(P,diff(P,.01)[0],ge);_,q,*_=source(R,diff(R,.01)[0],ge)
                ferr=max(ferr,float(np.max(abs(p-q))))
            P=step(P,dt,.01,ge); R=step(R,-dt,.01,ge)
        r.append(dict(theta=t,on=g,max_state_time_reversal_residual=val,max_rhs_time_reversal_residual=eq,max_density_time_reversal_residual=ferr))
    return r
def cross(p,m,dx):
    pr,_,P,T,x,s=p;mr,_,M,*_=m
    assert np.max(abs(P[0,:,0]-M[0,:,0]))==0
    V=P[:,:,0]-M[:,:,0];ix=np.where(s<0)[0]; out=dict()
    for k in [ix,np.where(s>0)[0]]:
      rel=V[:,k]/np.maximum(abs(P[0,k,0]),1.e-12)
      a,b=np.unravel_index(np.argmax(abs(rel)),rel.shape)
      j=k[b]
      out['in' if s[k[0]]<0 else 'out']=dict(t=float(T[a]),x=float(x[j]),pair_delta=float(V[a,j]),relative_delta=float(rel[a,b]),
        delta_at_end_same_ray=float(V[-1,j]),plus=float(P[a,j,0]),minus=float(M[a,j,0]))
    cp=pr['initial_taylor_pair_second_derivative']
    k=len(x)-2;k2=len(x)-1
    out['center_early']=dict(estimated_second_derivative_in=train(V[:,k],T),estimated_second_derivative_out=train(V[:,k2],T),predicted=cp,
                             delta_slope_t_dx=float(V[1,k]),relative_cumulative_at_0p1=float(V[round(.1/dx),k]/abs(P[0,k,0])))
    return out
def train(y,t):
    return float(2.*y[1]/t[1]**2)
if __name__=='__main__':
    a0=json.load(open('initial_checks.json')); assert a0['max_pair_error']<5e-11
    b=backwards();assert max(w['max_state_time_reversal_residual'] for w in b)<2e-10
    Path('reverse_checks.json').write_text(json.dumps(b,indent=2)+'\n')
    results={};diffs={};rows=[]
    config=list(itertools.product([.02,.01,.005],[.35,.65],[True,False],[0.,.2,.4,.6],[.25]))
    config +=[(.005,.65,g,.6,.125) for g in [True,False]]
    ref=json.load(open('parent/runs.json'))
    for dx,theta,co,a,cf in config:
        tag=f'{dx:.3f}_{theta:.2f}_{int(co)}_{a:+.2f}_{cf:.3f}'
        pp=case(dx,theta,a,co,cf)
        for x in [pp]+([] if a==0 else [mm:=case(dx,theta,-a,co,cf)]):
            r,l,*_=x; scalar=f'{dx:.3f}_{theta:.2f}_{int(co)}_{r["alpha"]:+.2f}_{cf:.3f}'
            if a==0:
                orig=ref[f'{dx:.3f}_{theta:.2f}_{int(co)}_{cf:.3f}']
                r['alpha_zero_replay_errors']=[abs(r['max_inward']['relative']-orig['inward_recovery']),abs(r['margins'][1]-orig['min_F']),abs(r['margins'][2]-orig['min_inset_rho']),abs(r['margins'][3]-orig['min_ray_direction_margin'])]
                assert max(r['alpha_zero_replay_errors'])<3e-6
            results[scalar]=r;rows.extend(dict(case=scalar,**v) for v in l)
        if a:diffs[tag]=cross(pp,mm,dx)
        print(tag,'runs',len(results), 'positive phase',pp[0]['max_inward']['relative'],'negative phase', None if a==0 else mm[0]['max_inward']['relative'],flush=True)
        Path('runs.json').write_text(json.dumps(results,indent=1)+'\n')
        Path('pairs.json').write_text(json.dumps(diffs,indent=1)+'\n')
    with open('rays.csv','w') as fd:
        w=csv.DictWriter(fd,list(rows[0])); w.writeheader();w.writerows(rows)
