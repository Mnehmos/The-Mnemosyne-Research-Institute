"""Emit a compact result ledger from the preserved raw runs."""
import csv
from pathlib import Path
for f in ['screen.csv','low.csv','refined.csv','low_refined.csv']:
    with open(f) as stream: d=list(csv.DictReader(stream))
    assert len(d)=={'screen.csv':38,'low.csv':16,'refined.csv':9,'low_refined.csv':3}[f]
    def get(k): return [float(x[k]) for x in d]
    j=min(d,key=lambda r:float(r['Kmax']))
    print(f,'rows',len(d),'negative entries',int(sum(get('gated_negative'))))
    print(' min admitted',j['Kmax'],'at',j['t'],j['r'],'rho',j['rho'],'M',j['M'],'core min',j['M_core_min'])
    print(' raw minimum',min(get('raw_Kmax_min')),'M core history range',min(get('M_core_min')),max(get('M_core_min')))
    for k in ['energy_rel','norm_rel','trace','ward_e_1e4','ward_p_1e4','in_early','in_late','out_from_origin','out_late']:
        if k in j: print(' ',k,min(get(k)),max(get(k)))
    if 'in_early' in j:
        for j in d:
            print(' ',j['y'],j['A'],j['tf'],j['R'],j['N'],'Kmax',j['Kmax'],'rho',j['rho'],'M',j['M'],
                  'Ward',j['trace'],j['ward_e_1e4'],j['ward_p_1e4'])
