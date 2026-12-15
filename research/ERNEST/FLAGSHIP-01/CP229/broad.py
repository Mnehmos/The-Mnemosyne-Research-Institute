import json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from pulse import eval_run
from math import sqrt
B=[(d,0.,.02*sqrt(d)/.08,n,b,c,4,.08) for d in (.03,.10) for n,b,c in ((48,5,.20),(96,5,.20),(192,5,.20),(96,6,.12))]
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=6) as ex:runs=list(ex.map(eval_run,B))
 Path('broad.json').write_text(json.dumps(runs,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n')
 for r in runs:
  H=r['history'];last=H[-1]
  bracket=[H[-2]['s'],last['s']] if last['minF_ratio']<=0 else None
  print('broad',r['delta'],r['n'],r['box'],r['dt'],'time',bracket,'physical',last['s']*r['physical_unit'],'f/d',last['minF_ratio'],'U at min',last['u_at_minF'],'P/G center',last['pressure_ratio_center'],'at minF',last['pressure_ratio_at_minF'],'max P/G',max(x['pressure_ratio_max'] for x in H),'minRp',r['minRp'],'C',r['max_constr'])
