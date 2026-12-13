import json,glob,re,csv
rows=[]
for f in sorted(glob.glob('result_*.json')):
 j=json.load(open(f));e=j['end'];q=j['hist']
 rows.append(dict(run=f[7:-5],N=j['N'],R=j['R'],mode=j['cflmode'],stop_reason=j.get('stop_reason'),cfl_target=j['cfl_target'],n_steps=j['steps'],
    framework=j['gravity'],budget=j['energy'],t_E=e['t'],t_J=e['tJ'],
    CFLmax=j['stage_max'][0],r_CFLmax=j['stage_max'][2],
    H_J=e['H'],rho_J=e['dc'],phi0=e['phi0'],max_compact=max(h['maxcompact'] for h in q),
    min_null_out=min(h['min_out'] for h in q),max_null_in=max(h['max_in'] for h in q),Xi_max=max(h['Xi_in'] for h in q),
    min_heat=j['qmin'][0],min_matter=j['qmin'][1],
    B_error=j['ledger'][0],mass_error=j['ledger'][1],out_J=j['ray_int'][1][0],in_J=j['ray_int'][1][1],
    ray_error=max(abs(q) for row in j['ray_error'] for q in row) if j['ray_error'] else None))
with open('summary.csv','w') as f:
 wr=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');wr.writeheader();wr.writerows(rows)
with open('failures.txt','w') as o:
 for f in sorted(glob.glob('log_*.txt')):
    for l in open(f):
      if l.startswith(('RuntimeError','Guard:')):
        o.write(f+': '+l)
for j in rows:
 print(j['run'],j['CFLmax'],j['max_compact'],j['rho_J'],j['H_J'],j['min_heat'],j['Xi_max'],j['out_J'],j['in_J'],j['ray_error'])
