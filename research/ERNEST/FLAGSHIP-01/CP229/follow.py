import json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from pulse import eval_run
C=[(.001,2.,.10,384,6,.25,4),(.0001,2.,.10,192,6,.25,4),(.0001,2.,.10,384,6,.25,4),(.001,0.,.10,384,6,.25,4),(.0001,0.,.10,384,6,.25,4)]
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=5) as ex:o=list(ex.map(eval_run,C))
 Path('follow.json').write_text(json.dumps(o,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n')
 for r in o:print({k:r[k] for k in ['delta','lam','kick','n','max_constr','max_err_limit','u_max','crossings','u_final','minF_ratio','minRp']})
