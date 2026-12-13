import json
from pathlib import Path
import numpy as np
files=['scan','fixedbox'] # sampled channels, never an angular sum
out=[]
for fn in files:
    for c in json.loads(Path(fn+'.json').read_text()):
        K=[r['k'] for r in c['rows']]
        wn=np.array([[[np.linalg.norm(f['ward']) for f in d] for d in row['data']] for row in c['rows']])
        tr=np.array([[[abs(f['trace']) for f in d] for d in row['data']] for row in c['rows']])
        XC=np.array([[[f['XZ'] for f in d] for d in row['data']] for row in c['rows']])
        assert np.max(abs(XC[:,:,2]-XC[:,:,3]))<8e-12
        out.append(dict(grid=c['grid'],K=K,ward_max=np.max(wn,axis=0).tolist(),
                        ward_RMS=np.sqrt(np.mean(wn**2,axis=0)).tolist(),
                        ward_largest_ratio_comoving_snapshot=float(np.max(wn[:,:,3]/np.maximum(wn[:,:,2],1e-25))),
                        trace_max=float(np.max(tr)),gram_max=max(r['gram'] for r in c['rows']),
                        flat_max=max(r['flat'] for r in c['rows']),
                        point_match_snapshot_comoving=float(np.max(abs(XC[:,:,2]-XC[:,:,3]))),
                        k16=[r['data'] for r in c['rows'] if r['k']==16]))
if len(out)>=2 and len(out[0]['K'])==len(out[1]['K']) and out[1]['grid'][1]==4.2:
    pairs=[]
    ff,gg=[json.loads(Path('scan.json').read_text())[j] for j in range(2)]
    for aa,bb in zip(ff['rows'],gg['rows']):
        assert aa['k']==bb['k']
        pairs.append(np.array(aa['raw'])-np.array(bb['raw']))
    out[1]['max_cross_grid_stress_diff']=np.max(np.abs(np.array(pairs)[...,0,:]),axis=(0,3)).tolist()
    if len(out)==3:
        ratios=[]
        scan=json.loads(Path('scan.json').read_text())[1]['rows']
        fix=json.loads(Path('fixedbox.json').read_text())[0]['rows']
        for k in out[2]['K']:
            v1=next(v for v in fix if v['k']==k)
            v2=next(v for v in scan if v['k']==k)
            ratio=[np.linalg.norm(v1['data'][i][1]['ward'])/np.linalg.norm(v2['data'][i][1]['ward']) for i in range(2)]
            ratios.append([k,*ratio])
        out[2]['past_fixed_box_cutoff_reduction']=ratios
Path('summary.json').write_text(json.dumps(out,indent=2)+'\n')
for o in out:
    print(o['grid'],len(o['K']))
    for k in ['ward_max','ward_RMS','trace_max','gram_max','flat_max','point_match_snapshot_comoving','max_cross_grid_stress_diff','past_fixed_box_cutoff_reduction']:
        print(k,o.get(k))
