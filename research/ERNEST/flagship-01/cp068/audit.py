"""Case inventory and independent massless lever-arm threshold."""
import json
from math import pi
import numpy as np
from scipy.integrate import quad

def read(f):return [json.loads(t) for t in open(f)]
def stats(rs):
    v=[x for x in rs if x['valid_initial']]
    neg=[x for x in v if x['min_nec']<0]
    return dict(total=len(rs),initial_positive=len(v),negative_null_phase=len(neg),
        net_negative_cycles=sum(x['cycle_null_total']<0 for x in v),
        net_negative_with_hold=sum(x['with_hold_null_total']<0 for x in v),
        negatives_with_negative_frequency=sum(x['min_full_energy']<0 for x in neg),
        negatives_with_negative_frequency_at_nec_min=sum(x.get('frequency_at_nec_min',1e10)<0 for x in neg),
        worst_nec_ratio=min(x['min_nec_rel'] for x in v),max_negative_projection=max(x['peak_neg_projection'] for x in v),
        max_work_error=max(x['work_error_relative'] for x in v),max_norm_error=max(x['max_norm_error'] for x in v),
        analytic_compression_cases=sum((x['analytic_contraction_nec_over_K_floor'] or -1)>0 for x in v))
def thresholds(C,N=2,l=.15,f=.2):
    pct=((1-f)**2+((1+f)**2+(1-f)**2)/(2*N))/(1+f)*(1-l**3)**2/(1-l**4)/(3*pi)
    Is=lambda k:quad(lambda s:np.exp(k*np.log(C)*np.sin(pi*s)**4),0,1,epsabs=1e-10,epsrel=2e-13)[0]
    nodal=(2/3)/pct
    cyc=nodal*C*C*Is(5)/Is(7)
    return dict(C=C,instant_zeta=nodal,cycle_zeta=cyc,compression_contact_per_zeta=pct)
if __name__=='__main__':
    a,b=stats(read('weak.jsonl')),stats(read('strong.jsonl'))
    assert (a['total'],a['initial_positive'],a['negative_null_phase'])==(96,96,0)
    assert (b['total'],b['initial_positive'],b['negative_null_phase'],b['negatives_with_negative_frequency'])==(48,48,23,23)
    rr=read('refine.jsonl')
    ref=[]
    for i in range(0,len(rr),2):
        x,y=rr[i:i+2]
        assert x['valid_initial'] and y['valid_initial']
        ref.append(dict(m=y['m'],zeta=y['zeta'],T=y['T'],
          min_nec_q144=y['min_nec'],min_nec_mesh_difference=abs(y['min_nec']-x['min_nec']),
          net_null_q144=y['cycle_null_total'],net_null_mesh_difference=abs(y['cycle_null_total']-x['cycle_null_total']),
          min_frequency=y['min_full_energy'],neg_proj=y['peak_neg_projection'],work_error=y['work_error_relative'],
          adiabat_min=y.get('adiabatic_min_nec'),adiabat_min_freq=y.get('adiabatic_min_full_energy'),
          projection_diagnostic_max_work=y.get('projection_diagnostic_max_work'),
          free_endpoint_particle_only_delta=y.get('free_endpoint_particle_only_delta'),
          free_endpoint_vacuum_plus_particles_delta=y.get('free_endpoint_vacuum_plus_particles_delta')))
    print(json.dumps(dict(weak=a,strong=b,refine=ref,analytic_massless=thresholds(6)),indent=2))
