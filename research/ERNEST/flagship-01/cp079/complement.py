"""Instantaneous source completeness check, not negative-energy evolution."""
import json
import numpy as np
from box import synth,ETA,Q,PB,leading
from source_cp065 import beta,alpha
def test():
    B=synth('resonant')
    U=B['U'];mom=B['p'];vol=B['volume'];N=B['modes'];m=.25
    pairs=[(i,j) for i in range(N) for j in range(i+1,N)]
    starts=[(a,b,w) for (a,b),w in zip(pairs,B['d'][2]) if abs(w)>1e-15]
    bright=B['A'][2]@B['b'][2]
    out={}; allq=set()
    for scheme in ('retained_positive','all_supported_positive','complete_spinor_sources'):
        field=np.zeros((4,N),complex)
        for j in range(N):
            for a,b,w in starts:
                p=mom[a]+mom[b]-mom[j]
                pkey=tuple(int(x) for x in p)
                allq.add(pkey)
                pa=.6*p;E=np.hypot(m,np.linalg.norm(pa))
                if scheme=='retained_positive':
                    same=np.all(mom==p[None],axis=1)
                    P=U[:,same]@U[:,same].conj().T
                elif scheme=='all_supported_positive':
                    P=(np.eye(4)+(m*beta+pa[0]*alpha[0]+pa[1]*alpha[1])/E)/2
                else:
                    P=np.eye(4)
                source=sum(eta*(q@U[:,a]*np.vdot(U[:,j],q@U[:,b])-q@U[:,b]*np.vdot(U[:,j],q@U[:,a])) for eta,q in zip(ETA,Q))
                field[:,j]+=(-2*w/vol)*np.sqrt(2/vol)*PB@P@source
        D=np.vdot(field,bright)
        out[scheme]=[float(D.real),float(D.imag)]
    a=leading(B)
    assert abs(out['retained_positive'][0]-a['D'])<1e-20
    assert abs(out['complete_spinor_sources'][0]+4*a['local_Ccross'])<1e-20
    return dict(overlap_measured=out,local_unprojected_prediction=-4*a['local_Ccross'],integer_momenta=sorted(allq))
if __name__=='__main__':print(json.dumps(test(),indent=2))
