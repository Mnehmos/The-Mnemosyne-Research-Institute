import json
from pauli import cap
from relaxed_shell import frame,audit
def known():
    for R,zeta,x,f,z in [(480.,.01,4.875,67.54412776129672,7.846625948158159),
                         (640.,.003,5.125,83.80782102586574,7.015002513335316)]:
        mu,frac=cap(.25,zeta)
        bind=(mu/.25)*(2*R)
        yield dict(R=R,zeta=zeta,offset=x,max_complete_binding_allocated=bind,
                  required_binding_to_keep_shell_untrapped=x*(f-1),
                  best_frozen_shape_z_after_even_this_allocation=z/max(1,f-bind/x))
if __name__=='__main__':
 for a in known():print(json.dumps(a),flush=True)
 for R,zeta,mode in [(480.,.01,'off'),(480.,.01,'density'),(480.,.1,'sharp'),(480.,.1,'density')]:
    mu,f=cap(.25,zeta,mode)
    z=audit(frame(R,358,6,(2.,4.,8.,16.),mu),zeta)
    print(json.dumps(dict(mode=mode,ratio=f,bind_per_free_energy=mu/.25,**z)),flush=True)
