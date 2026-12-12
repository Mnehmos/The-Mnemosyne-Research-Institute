"""Run: OPENBLAS_NUM_THREADS=1 python verify.py [refine]."""
import csv, sys
import numpy as np
from model import Model,quad

def audit(P):
    t=np.linspace(6.07,10.93,23)[:,None]
    r=np.array([.055,.13,.21,.41,.67,.9,1.47])[None,:]
    S=P.stress(t,r)
    def wards(h):
        St=(P.stress(t+h,r)-P.stress(t-h,r))/(2*h)
        Sr=(P.stress(t,r+h)-P.stress(t,r-h))/(2*h)
        return np.max(abs(St[4]+Sr[10]+2*S[10]/r)),np.max(abs(St[10]+Sr[11]+2*(S[11]-S[12])/r))
    return (np.max(abs((S[0]+S[1])/2-S[13])),*wards(2e-4),*wards(1e-4),
            np.max(abs(np.maximum(S[0],S[1])-((S[0]+S[1])/2+2*abs(S[10])))))

def run(par,ref=False):
    y,A,W,tf,R,N,tol=par
    P=Model(R,N,y,A,tol,W,tf)
    P.run()
    E=np.array([P.energy(P.sol.sol(t))[:2] for t in np.linspace(0,16,65)])
    errs=np.max(np.abs(E/E[0]-1),axis=0)
    assert max(errs)<2e-7
    T=np.linspace(6,11,501 if ref else 181)
    r=np.linspace(.05,1.5,60) if ref else np.array([.05,.08,.12,.2,.35,.55,.8,1.15,1.5])
    S=np.concatenate([P.stress(t[:,None],r[None,:]) for t in np.array_split(T,20)],axis=1)
    z=np.maximum(S[0],S[1])
    ok=(S[4]>=1e-4)&(S[5]>=.15)
    ind=np.unravel_index(np.argmin(np.where(ok,z,np.inf)),z.shape)
    t0,r0=T[ind[0]],r[ind[1]]
    mm=np.min(P.stress(np.linspace(0,11,161)[:,None],np.array([.001,.025,.05,.1,.3,.6,1,1.5])[None,:])[5])
    Q=[]
    if ref:
        for wing in [-1,1]:
            for length in ([min(t0,.5*(R-r0)) ,min(t0,.5*(R-r0),.2)] if wing==-1 else [min(t0,r0),min(t0,r0,.2)]):
                dt,w=quad(length,140); t=t0-dt; rr=r0-wing*dt
                Q.append(-4*np.pi*np.dot(w*rr,P.stress(t,rr)[0 if wing==-1 else 1]))
    return [*par,*errs,z[ind],t0,r0,S[4][ind],S[5][ind],mm,np.sum(ok&(z<0)),z.min(),*audit(P),*Q]

header='y A W tf R N tolerance energy_rel norm_rel Kmax t r rho M M_core_min gated_negative raw_Kmax_min trace ward_e_2e4 ward_p_2e4 ward_e_1e4 ward_p_1e4 flux_pair'.split()
if __name__=='__main__':
    ref=len(sys.argv)>1
    coarse=[(y,s*.25*W/y,W,tf,36,148,2e-9) for y in [.5,1.5] for s in [-1,1] for W in [1.25,2.,3.] for tf in [7.3,8.7,9.5]]
    coarse += [(0.,1.,2.,8.7,36,148,2e-9),(1.5,0.,2.,8.7,36,148,2e-9)]
    if ref:
        d=list(csv.DictReader(open('screen.csv')))
        # Refine two most negative gated rows and the best screened core-mass-preserving row.
        d.sort(key=lambda r:float(r['Kmax']))
        rows=d[:2]; pos=next(r for r in d if float(r['M_core_min'])>=.15)
        if pos not in rows: rows.append(pos)
        coarse=[tuple(float(row[k]) for k in ['y','A','W','tf'])+res for row in rows for res in [(36,230,4e-11),(45,320,2e-11),(45,420,7e-12)]]
    with open('refined.csv' if ref else 'screen.csv','w',newline='') as f:
        w=csv.writer(f); w.writerow(header+(['in_early','in_late','out_from_origin','out_late'] if ref else []))
        for p in coarse:
            row=run(p,ref); w.writerow(row);f.flush()
            print(p,row[9:16],row[16:],flush=True)
