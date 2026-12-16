import init_shape as sh
from engine import *
def setshape(name):sh.active_phase=lambda R:sh.phase(R,name)
def audit(name,on):
    setshape(name); x=np.linspace(.1,3.7,721); g=g0 if on else 0.; theta=.65
    p,m,dp,alpha,ar=initial(x,theta,.6,on,True)
    q,mq,dq,_,_=initial(x,theta,-.6,on,True)
    u,_,du,_,_=initial(x,theta,.6,on,True,False)
    s=unpack_sources(p,dp,g);v=unpack_sources(q,dq,g);r=unpack_sources(u,du,g)
    R=p[0].real;cc=p[4:].reshape(2,2,-1);dd=dp[4:].reshape(2,2,-1)
    y=eta*bump(R)**2
    expected=np.tan(theta)**2/abs(g0)*y/R**2*(np.cos(alpha)-(y if on else 0.))
    assert min(expected)>=0 and min(1-2*G*m/R)>0
    gem=max(np.max(abs(s-v)),np.max(abs(p[:4]-q[:4])),max(abs(m-mq)),max(abs(s[0]-expected)),max(abs(s[3])),np.max(abs(reverse(p)-q)))
    b=np.where(y>.01)[0][::6]
    directerr=max(max(abs(s[:,i]-np.array([T[0,0],T[3,3],T[2,2],T[0,3]]))) for i in b for T,_ in [direct(cc[:,:,i],dd[:,:,i],R[i],0.,g)])
    mat=lambda H: np.stack([H[4:6],Z@H[6:8]],axis=1)
    gram=lambda D,H: np.einsum('ivk,jvk->ijk',mat(D),mat(H).conj())
    a2=np.sum(abs(cc[0])**2,axis=0)/2
    witness=gram(dp,p)-gram(dq,q)
    exact=2j*(a2*ar*dp[0].real*np.cos(theta)*np.sin(theta)*np.cos(alpha))*Y[:,:,None]
    witnesserr=np.max(abs(witness-exact))
    pol=np.einsum('saq,pab,sbq->pq',cc.conj(),pauli[1:],dd).imag
    fd=max(abs(unpack_sources(p,diff(p,.005)[0],g)[3]))
    assert max(gem,directerr,witnesserr,np.max(abs(pol)))<1e-12
    assert max(abs(r[3]))>(1e-4 if name!='const' else -1)
    return dict(shape=name,on=on,pair_err=float(gem),direct_err=float(directerr),witness_err=float(witnesserr),max_witness=float(np.max(abs(witness))),uncomp_max_flux=float(max(abs(r[3]))),fd_max_flux=float(fd),analytic_min_F=float(min(1-2*G*m/R)),ADM=float(m[-1]))
if __name__=='__main__':
    pool=['const','odd','rise','fall']
    auditdata=[audit(n,g) for n in pool for g in [True,False]]
    Path('initial.json').write_text(json.dumps(auditdata,indent=2)+'\n')
    runs=[];pairs=[];rows=[]
    for dx,cf in [(.02,.25),(.01,.25),(.005,.25),(.005,.125)]:
        for n in pool:
            setshape(n)
            for g in [True,False]:
                p=case(dx,.65,.6,g,cf); m=case(dx,.65,-.6,g,cf)
                k=dict(shape=n,on=g,dx=dx,cfl=cf)
                pairs.append({**k,**cross(p,m,dx)})
                for r,l,*_ in [p,m]:
                    runs.append(dict(shape=n,**r));rows.extend([dict(**k,alpha=r['alpha'],**w) for w in l])
                print(k,p[0]['max_inward']['relative'],m[0]['max_inward']['relative'],pairs[-1]['in']['relative_delta'],flush=True)
    Path('runs.json').write_text(json.dumps(runs,indent=1)+'\n')
    Path('pairs.json').write_text(json.dumps(pairs,indent=1)+'\n')
    with open('rays.csv','w') as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
