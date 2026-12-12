"""Check apparent ordering at the largest radius with the SAME multipliers."""
import json
from pauli import cap
from tests import coefficients
from relaxed_shell import frame,audit
if __name__=='__main__':
    R=2560.;zeta=.003;ox=(2.,4.,8.,16.)
    begin=[a for a in map(json.loads,open('bounds.jsonl')) if a['R']==R][0]
    params=begin['y'];n=begin['n'];nr=begin['nr']
    mh,_=cap(.25,zeta);me,_=coefficients(.25,zeta)
    out={}
    for k,m in (('Hartree',mh),('exchange',me)):
        out[k]=audit(frame(R,n,nr,ox,m,fixed_basis=True),zeta,fixed=params)
    assert out['Hartree']['upper_compressed']<=out['exchange']['upper_compressed']+1e-10
    print(json.dumps(out,indent=2))
