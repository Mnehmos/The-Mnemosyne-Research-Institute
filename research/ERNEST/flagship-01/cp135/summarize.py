import json
import numpy as np
from pathlib import Path
rd=lambda n:json.loads(Path(n+'.json').read_text())
def sums(rows):
    a=2*np.sum([x['delta_over_q'] for x in rows],axis=0)
    return dict(rho_pr_j=a.tolist(),X_Z=np.stack([a[:,:,0]+a[:,:,2],a[:,:,1]+a[:,:,2]],axis=-1).tolist())
main=rd('main');sp=rd('sparse');tail=rd('filtertail')[0]
assert len(main)==2 and all(len(x['rows'])==72 for x in main)
assert len(sp)==2 and all(len(x['rows'])==14 for x in sp)
assert len(tail['rows'])==40
res=[]
for d in main:
    res.append(dict(box=d['box'],cutoff=d['cutoff'],prefixes={str(i):sums(d['rows'][:i]) for i in (24,48,64,72)}))
fil=sums(tail['rows'])
x=np.array(res[-1]['prefixes']['72']['X_Z'])
filtered_extended=(x[:,1:2]+np.array(fil['X_Z'])).tolist()
errs=max(z['transport_gram_error'] for case in [*main,*sp,tail] for z in case['rows'])
ext=[r for r in sp[-1]['rows'] if r['kappa']>=80]
rr=np.array([r["delta_over_q"] for r in ext])
raw_pmax=np.max(abs(2*(rr[:,0,0,1]+rr[:,0,0,2])))
f_pmax=np.max(abs(2*(rr[:,0,1,1]+rr[:,0,1,2])))
tapp=2*np.sum(np.abs(np.array([r['delta_over_q'] for r in tail['rows']])[-16:]),axis=0)
summary=dict(full= res,filter_tail_73_112=fil,filtered_extended_X_Z=filtered_extended,
             sampled_raw_Z_per_channel_80_120_max=float(raw_pmax),sampled_filtered_Z_per_channel_80_120_max=float(f_pmax),
             filter_abs_tail_sum_97_112=tapp.tolist(),max_transport_gram=errs)
Path('summary.json').write_text(json.dumps(summary,indent=2)+'\n')
if __name__=='__main__':
    print(json.dumps(summary,indent=2))
