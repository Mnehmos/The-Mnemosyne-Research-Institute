"""Check AC endpoint vs atomic competition after an exactly cancelled earlier interval."""
from pathlib import Path
import json
import mpmath as m
m.mp.dps=65
rows=[]
for x in (4,8,16,32,64):
    # Equal terms on [4,7] cancel exactly. At 6, two densities with the same first
    # Puiseux coefficient leave (y-6)^1.5 on [6,9]. No synthetic pole or residual hidden.
    a=m.gammainc(m.mpf('1.5'),0,3*x)*m.exp(-4*x)/x**m.mpf('1.5')
    b=m.gammainc(m.mpf('1.5'),0,3*x)*m.exp(-6*x)/x**m.mpf('1.5')
    c=m.gammainc(m.mpf('2.5'),0,3*x)*m.exp(-6*x)/x**m.mpf('2.5')
    # Combine equal terms first so differences below machine precision are not lost.
    density=(a-a)+((b-b)+c)
    coincident_atom=m.exp(-6*x)
    later_atom=m.exp(-8*x)
    rows.append(dict(x=x,ac_vs_same_atom=str(density/coincident_atom),
        ac_vs_later_atom=str(density/later_atom),
        ac_scaled_leading_ratio=str(density/coincident_atom*x**m.mpf('2.5')/m.gamma(m.mpf('2.5')))))
assert m.mpf(rows[-1]['ac_vs_same_atom'])<m.mpf('.001')
assert m.mpf(rows[-1]['ac_vs_later_atom'])>m.mpf('1e20')
Path('endpoint.json').write_text(json.dumps(rows,indent=2)+'\n')
print(json.dumps(rows,indent=2))
