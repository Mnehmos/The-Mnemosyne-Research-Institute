"""Read-only diagnostic wrapper for unchanged CP233 constraint data and PDE RHS."""
from check import *
from run import make, step
from scipy.integrate import cumulative_simpson, simpson
import csv
def stat(x,mask,kind='max'):
    if not np.any(mask):return None
    return float((np.max if kind=='max' else np.min)(x[mask]))
def run_case(dx,theta,on,cfl=.25):
    x=np.linspace(.10,3.70,round(3.6/dx)+1);g=g0 if on else 0.
    H,M0=make(x,theta,g);dt=dx*cfl; nt=round(.8/dx);sub=round(1/cfl)
    early=H[0].real.copy(); ss=np.r_[-np.ones(18,int),np.ones(34,int)]
    xx0=np.r_[np.round(np.arange(1.82,2.51,.04),8),np.round(np.arange(.50,1.83,.04),8)]
    assert len(xx0)==len(ss);ii=np.round((xx0-x[0])/dx).astype(int)
    tabs=[]; rays=[]; tube=[]; con=[]; rst=[]
    eps=1e-9
    for it in range(nt+1):
        T=it*dx;D,E=diff(H,dx); r,d=rhs(H,dx,g,True)
        R,S,P,St,Rx,Sx,Px,Rxx,rho,pr,pt,f,nn,jj=d
        CC=np.exp(2*S); inv=1/CC; exp=np.exp(S); Gm=R*(1+inv*(P*P-Rx*Rx))/(2*G)
        c=H[4:].reshape(2,2,-1); n,delta,M,J,Q,Zd,Ysum,Zsum=bloch(c)
        field,a,b,_,f0,*_=source(H,D,0)
        a0=np.einsum('sak,sak->k',c.conj(),field).real
        W=2*G*exp/R**2*(4*np.pi*Q-exp*Gm)
        up=-4*np.pi*G*R*(rho+pr+2*f);dn=-4*np.pi*G*R*(rho+pr-2*f)
        up0=-4*np.pi*G*R*(a+b+2*f0);dn0=-4*np.pi*G*R*(a+b-2*f0)
        mup=np.minimum(up,dn); mup0=np.minimum(up0,dn0)
        U=inv*(P+Rx); V=inv*(P-Rx)
        good=(x>=x[0]+T+.08)&(x<=x[-1]-T-.08)
        deep=(x>=x[0]+T+.24)&(x<=x[-1]-T-.24)
        ok=good&(n>1e-6)&(Gm>1e-6)&(rho>=-eps)
        chq,cha,fc,coarse,sharp,opt=cap(np.maximum(n,1e-100),J,Gm,S,R,f,g)
        actual=np.exp(S)*Q/(2*R*np.maximum(n,1e-100))+2*g*(delta*delta-M*M)/(R*R*np.maximum(n,1e-100))-fc
        av=a0/np.maximum(n,1e-100)
        strength=8*abs(g)*n*cha/(R*exp)
        gain=sharp-(np.exp(S)*cha/(2*R)-fc)
        cp0=(chq<cha-eps)
        assert np.all(gain[cp0]>-1e-10)
        assert np.all(abs(gain[cp0&(strength<=1)])<1e-10)
        assert np.all(gain[cp0&(strength>1+1e-5)]>=0)
        cp=ok&(chq<cha-eps)
        bg=cp&(av<coarse-eps)
        sg=cp&(av<sharp-eps)
        wr=ok&(W>eps)
        pos=wr&(mup>eps)
        hp=pos&(mup0<=eps)
        site=ok&(U>eps)&(V>eps)
        assert not np.any(pos&(~cp))
        assert not np.any(pos&(av>sharp+eps)); assert np.max(abs(r[2].real[good]-Rxx[good]-W[good]))<5e-10
        assert np.max(abs((mup-16*np.pi*G*np.exp(-2*S)/R*(actual-av)*n)[good]))<2e-11
        kg=ii+ss*it
        assert np.all(good[kg])
        tau=rho[kg]+pr[kg]+2*ss*f[kg]
        rays.append(np.stack([np.where(ss>0,U[kg],V[kg]),-4*np.pi*G*R[kg]*tau],axis=1))
        hm=r[2].real+Rxx-2*(St*P+Sx*Rx)+4*np.pi*G*R*CC*(rho+pr)
        pm=Px-Sx*P-St*Rx+4*np.pi*G*R*CC*f
        mx=diff(Gm,dx)[0]-4*np.pi*R**2*(rho*Rx-f*P)
        lo=round((T+.08)/dx); hi=round((3.60-T-.08)/dx)
        norm=simpson(nn[:,lo:hi+1],x=x[lo:hi+1],axis=1)
        flux=(SIG*(jj[:,lo]-jj[:,hi])-nn[:,hi]-nn[:,lo])
        tube.append(np.stack([norm,flux],axis=0))
        con.append([max(abs((hm-2*pm)[good])),max(abs((hm+2*pm)[good])),max(abs(mx[good]))])
        z=dict(time=T,rho_min=stat(rho,deep,'min'),Fmin=stat(inv*(Rx*Rx-P*P),good,'min'),
               anti_any=int(np.count_nonzero(good&(U>eps)&(V>eps))),
               rho_mass_nodes=int(ok.sum()),charge_possible=int(cp.sum()),independent_caps_pass=int(bg.sum()),
               sharp_caps_pass=int(sg.sum()),sharp_excludes=int(np.count_nonzero(bg&(~sg))),
               positive_mixed=int(wr.sum()),actual_joint=int(pos.sum()),joint_contact_only=int(hp.sum()),
               joint_subthreshold=int(np.count_nonzero(pos&(strength<=1))),
               superthreshold_angular_gate=int(np.count_nonzero(cp&(strength>1))),
               max_contact_strength=stat(strength,cp),max_sharp_gain=stat(gain,cp),
               antitrapped_admissible_at_nodes=int(site.sum()),strongest_own=stat(mup,wr),
               smallest_onset_current_fraction=stat(abs(J)/np.maximum(n,1e-100),hp,'min'),
               max_angular_locked_fraction=stat(np.hypot(Q,Zd)/np.maximum(n,1e-100),hp),
               actual_contact_share=stat(-(delta**2-M*M)/np.maximum(n*n,1e-100),hp),
               action_slack=stat(sharp-av,bg&(~sg),'min'))
        tabs.append(z)
        if T==0. or np.any(hp): 
            i=int(np.argmax(np.where(hp,mup,-np.inf))) if np.any(hp) else int(np.argmax(np.where(wr,mup,-np.inf)))
            rst.append([float(w[i]) for w in [R,S,Gm,n,J,Q,Zd,rho,pr,f,U,V,up,dn,W,actual,sharp,av,mup0,x]]+[T])
        for _ in range(sub if it<nt else 0):H=step(H,dt,dx,g)
        assert np.isfinite(H).all() and H[0].real.min()>.07
    rays=np.array(rays);tt=np.array([z['time'] for z in tabs]);ta=np.array(tube)
    df=cumulative_simpson(rays[:,:,1],x=tt,axis=0,initial=0); intchg=cumulative_simpson(ta[:,1],x=tt,axis=0,initial=0)
    mi=int(np.argmax(np.max(df[:,:18],axis=0)/abs(rays[0,:18,0])))
    actual=np.array([z['actual_joint'] for z in tabs]);co=np.array([z['joint_contact_only'] for z in tabs])
    rangeof=lambda y:[float(t) for t in tt[np.flatnonzero(y)[[0,-1]]]] if np.any(y) else None
    times=lambda k:sum(z[k] for z in tabs)
    st=dict(dx=dx,cfl=cfl,theta=theta,on=on,min_inset_rho=min(z['rho_min'] for z in tabs),
            min_F=min(z['Fmin'] for z in tabs),initial_compactness=float(max(2*G*M0/early)),initial_mADM=float(M0[-1]),
            inside_inward_track_x=float(xx0[mi]),inward_recovery=float(df[:,mi].max()/abs(rays[0,mi,0])),
            min_ray_direction_margin=float((rays[:,:,0]*ss[None,:]).min()), 
            affine_ledger_error=float(np.max(abs(rays[:,:,0]-rays[0,:,0]-df))),null_and_mass_residual=np.max(con,axis=0).tolist(),
            moving_charge_residual=np.max(abs(ta[:,0]-ta[0,0]-intchg),axis=0).tolist(),
            total_nodes={k:times(k) for k in ['rho_mass_nodes','charge_possible','independent_caps_pass','sharp_caps_pass','sharp_excludes','positive_mixed','actual_joint','joint_contact_only','joint_subthreshold','superthreshold_angular_gate','anti_any','antitrapped_admissible_at_nodes']},
            peak_contact_strength=max([z['max_contact_strength'] for z in tabs if z['max_contact_strength'] is not None],default=None),
            max_sharp_gain=max([z['max_sharp_gain'] for z in tabs if z['max_sharp_gain'] is not None],default=None),
            initial_joint_nodes=tabs[0]['actual_joint'],last_joint_sample=rangeof(actual),contact_only_samples=rangeof(co),
            strongest_joint_record=(max(rst,key=lambda r:min(r[12],r[13])) if np.any(co) else None),
            max_angular_locked_fraction=max([w['max_angular_locked_fraction'] for w in tabs if w['max_angular_locked_fraction'] is not None],default=None))
    return st,tabs
if __name__=='__main__':
    cases=[(d,q,g,.25) for d in [.02,.01,.005] for q in [.10,.35,.65] for g in [True,False]]
    cases +=[(.005,.65,True,.125)]
    out={}; b=json.load(open('baseline/summary.json'))
    detail=[]
    for cc in cases:
        r,t=run_case(*cc);tag=f'{cc[0]:.3f}_{cc[1]:.2f}_{int(cc[2])}_{cc[3]:.3f}'
        ref=next((s for s in b['runs'] if s['on']==cc[2] and s['theta']==cc[1]),None)
        if ref is not None and cc[0]==.005 and cc[3]==.25:
            r['archive_diffs']=list(map(abs,[r['min_inset_rho']-ref['density_inset_event'][3],r['min_F']-ref['min_F'],r['inward_recovery']-ref['max_incoming_rel'],r['min_ray_direction_margin']-ref['global_margin']]))
            assert max(r['archive_diffs'])<8e-10
        out[tag]=r; detail.extend([dict(case=tag,**s) for s in t])
        print(tag, r['total_nodes'],r['min_inset_rho'],r['inward_recovery'],r['last_joint_sample'],flush=True)
        Path('runs.json').write_text(json.dumps(out,indent=2)+'\n')
    with open('time_series.csv','w') as fd:
        w=csv.DictWriter(fd,fieldnames=list(detail[0]));w.writeheader();w.writerows(detail)
