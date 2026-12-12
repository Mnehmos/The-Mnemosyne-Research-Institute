import itertools
import json
import numpy as np
from scipy.special import roots_legendre

E=.65
VOL=(2*np.pi/.6)**3

def D_terms(f, F):
    for i,c in enumerate(f):
        bits=3<<(2*i)
        if F&bits==bits:
            yield F^bits,c
def Ddag_terms(f,F):
    for i,c in enumerate(f):
        bits=3<<(2*i)
        if F&bits==0:
            yield F^bits,np.conj(c)

def build(f,q,M,k,nmax,reverse=True):
    basis=[(F,a,b) for F in range(1<<(2*len(f)))
           for a in range(nmax+1) for b in range((nmax if reverse else 0)+1)
           if F.bit_count()+2*(a-b)==q]
    idx={u:i for i,u in enumerate(basis)}
    eg=np.array([E*F.bit_count()+M*(a+b) for F,a,b in basis])
    H0=np.diag(eg);Y=np.zeros_like(H0,dtype=complex)
    TS=np.diag([M*(a+b) for F,a,b in basis]).astype(complex)
    for j,(F,a,b) in enumerate(basis):
        for FF,c in D_terms(f,F):
            for v,w in [((FF,a+1,b),np.sqrt(a+1)),((FF,a,b-1),np.sqrt(b))]:
                if v in idx:Y[idx[v],j]+=w*c
        v=(F,a+1,b+1)
        if v in idx:
            TS[idx[v],j]=-M*np.sqrt((a+1)*(b+1))
            TS[j,idx[v]]=TS[idx[v],j]
    Y+=Y.conj().T
    return H0+k*Y,TS,Y,basis,eg

def one(M,k,cap,reverse=True,sample=False):
    vals=[];density=[];states=[];virial=[]
    for q in [0,1,2]:
        H,Ts,Y,bs,eg=build([1.],q,M,k,cap,reverse)
        es,U=np.linalg.eigh(H)
        vals.append(float(es[0]))
        gs=U[:,0];density.append(float(np.vdot(gs,Ts@gs).real))
        states.append((H,Ts,Y,bs,eg,es,U))
        N=np.array([i.bit_count() for i,_,_ in bs])
        pred=es[0]-E*np.dot(abs(gs)**2,N)-k*np.vdot(gs,Y@gs).real/2
        virial.append(float(abs(density[-1]-pred)))
    o=dict(binding=vals[0]+vals[2]-2*vals[1],
           scalar_vac=density[0],scalar_pair=density[2],
           scalar_excess=density[2]-density[0],spectrum=vals,max_virial_error=max(virial))
    if sample:
        times=np.linspace(0,20,2001)
        H,Ts,Y,bs,eg,es,U=states[2]
        c=U.conj().T[:,bs.index((3,0,0))]
        def trajectory(t):
            psi=(np.exp(-1j*t[:,None]*es)*c)@U.T
            obs=lambda A:(np.conj(psi)*(psi@A.T)).sum(axis=1).real
            return psi,obs(Ts)-density[0],obs(H)
        psi,s,h=trajectory(times)
        norm=np.max(abs((abs(psi)**2).sum(axis=1)-1))
        drift=np.max(abs(h-h[0]))
        projector=np.array([f!=3 or a+b>0 for f,a,b in bs])
        osc=(abs(psi[:,projector])**2).sum(axis=1)
        x,w=roots_legendre(220)
        av=[]
        for t in [0.2,1.,3.,10.,20.]:
            _,ss,_=trajectory((x+1)*t/2)
            av.append([t,float(np.dot(ss,w)/2)])
        assert max(norm,drift)<8e-13
        o.update(bare_min=float(min(s)),bare_max=float(max(s)),sampled_averages=av,
                 bare_mediator_sector_peak=float(max(osc)),energy_drift=float(drift),norm_drift=float(norm))
    return o

def multiple():
    rng=np.random.default_rng(8101);worst=[0.,0.,0.,0.];min_eig=float("inf");count=0
    for r in [2,3,4]:
        for _ in range(20):
            f=(rng.normal(size=r)+1j*rng.normal(size=r))/np.sqrt(2*r)
            M=float(rng.uniform(1.4,8));dm=M-2*E;dp=M+2*E
            H,T,Y,b,eg=build(f,2,M,.01,1)
            L=[i for i,x in enumerate(b) if x[1:]==(0,0)]
            C=[i for i in range(len(b)) if i not in L]
            v=Y[np.ix_(C,L)]
            shift=-(v.conj().T/(eg[C]-2*E))@v
            F=[b[i][0] for i in L]
            allpairs=[sum(1<<i for i in p) for p in itertools.combinations(range(2*r),4)]
            af=np.array([dict(D_terms(f,z)).get(0,0) for z in F])[None,:]
            bf=np.array([[dict(Ddag_terms(f,z)).get(v,0) for z in F] for v in allpairs])
            A=af.conj().T@af; B=bf.conj().T@bf
            C1=np.diag([sum(abs(c)**2*(1-((z>>(2*i))&1)-((z>>(2*i+1))&1))
                         for i,c in enumerate(f)) for z in F])
            expect=-A*(1/dm+1/dp)-C1/dp
            Z=-v/(eg[C]-2*E)[:,None]
            term1=Z.conj().T@T[np.ix_(C,C)]@Z
            U2=-(Y[np.ix_(C,C)]@Z)/(eg[C]-2*E)[:,None]
            term2=T[np.ix_(L,C)]@U2
            calc=term1+term2+term2.conj().T
            pred=2*E*(A/dm**2-B/dp**2)
            for z,(a,b0) in enumerate([(shift,expect),(B-A,C1),(calc,pred)]):
                worst[z]=max(worst[z],float(np.max(abs(a-b0))))
            excess=calc+(2*E*sum(abs(f)**2)/dp**2)*np.eye(len(L))
            obstruction=2*E*((1/dm**2-1/dp**2)*A+
                (sum(abs(f)**2)*np.eye(len(L))-C1)/dp**2)
            worst[3]=max(worst[3],float(np.max(abs(excess-obstruction))))
            min_eig=min(min_eig,np.linalg.eigvalsh(excess)[0])
            count+=1
    assert max(worst)<2e-11 and min_eig>=-2e-11
    return dict(count=count,max_schur_error=worst[0],max_CAR_error=worst[1],max_scalar_stress_error=worst[2],max_vacuum_subtracted_error=worst[3],min_excess_eigenvalue=min_eig)

def main():
    ans=dict(multi=multiple(),mass_cases=[])
    for M in [1.31,1.35,1.5,2,4,6,12,24]:
        k=np.sqrt(3*np.pi*.01*M/(2*VOL))
        dm=M-2*E;dp=M+2*E
        targets=dict(binding=-k*k*(1/dm+1/dp),scalar_vac=-2*E*k*k/dp**2,
                     scalar_pair=2*E*k*k/dm**2)
        targets['scalar_excess']=targets['scalar_pair']-targets['scalar_vac']
        weak=[]
        for scale in [.1,.03,.01]:
            o=one(M,k*scale,6)
            weak.append([scale,*[float(o[z]/(targets[z]*scale**2)-1) for z in targets]])
        assert max(abs(x) for x in weak[-1][1:])<.006
        exact=one(M,k,12,sample=True)
        assert exact["max_virial_error"]<1e-12
        ctrl=one(M,k,4)
        conv=max(abs(exact[z]-ctrl[z]) for z in targets)
        assert conv<1e-10
        wrong=one(M,k*.01,6,reverse=False)
        wrongtarget=targets['binding']*1e-4/(1+dm/dp)
        assert abs(wrong['binding']/wrongtarget-1)<.006
        ans['mass_cases'].append(dict(M=M,k=k,targets=targets,weak_match=weak,dressed=exact,
                                      cap_4_to_12_max_difference=conv,
                                      no_antiparticle_to_full_binding_weak_ratio=wrong['binding']/(targets['binding']*1e-4)))
    return ans
if __name__=='__main__':print(json.dumps(main(),indent=2))
