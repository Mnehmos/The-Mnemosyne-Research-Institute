import json
from pauli import cap
from relaxed_shell import frame,audit
def run():
    zeta=.1;R=480.
    ans=list(map(json.loads,open('controls.jsonl')))
    multipliers={a['mode']:a['y'] for a in ans if a['zeta']==zeta and 'y' in a}
    d={}
    for mode in ('sharp','density'):
        μ,_=cap(.25,zeta,mode)
        frame1=frame(R,417,8,(2.,4.,8.,16.),μ,fixed_basis=True)
        d[mode]={k:audit(frame1,zeta,fixed=y) for k,y in multipliers.items()}
    for k in multipliers:
        assert d['sharp'][k]['upper_compressed']<=d['density'][k]['upper_compressed']+1e-10
    return d
if __name__=='__main__':print(json.dumps(run(),indent=2))
