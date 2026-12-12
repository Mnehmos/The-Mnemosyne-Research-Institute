import json
from pauli import cap
from relaxed_shell import frame,audit
if __name__=='__main__':
 for R,zeta,mode,k in [(480.,.01,'sharp',0),(480.,.01,'sharp',1),(640.,.003,'sharp',0),(640.,.003,'sharp',1),
                       (1280.,.01,'sharp',0),(1280.,.01,'sharp',1),(2560.,.003,'sharp',0),(2560.,.003,'sharp',1)]:
    n,nr=(int(.68*R)+32,6) if k==0 else (int(.77*R)+48,8)
    μ,f=cap(.25,zeta,mode)
    out=audit(frame(R,n,nr,(2.,4.,8.,16.),μ),zeta)
    print(json.dumps(dict(mode=mode,ratio=f,bind_per_free_energy=μ/.25,**out)),flush=True)
