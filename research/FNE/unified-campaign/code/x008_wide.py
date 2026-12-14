"""X008: wide transverse smearing: grid check at L=3 and the L=6 point (does E0 level off?). Usage: python3 x008_wide.py OUT.json"""
import sys, json, time
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from x007_scaling import total
res = []; t0 = time.time()
for (L, Amax, Bmax, na, nb) in [(3.0, 10.0, 24.0, 40, 72), (6.0, 8.0, 16.0, 32, 48), (6.0, 10.0, 24.0, 40, 72)]:
    r = total(L, 1.0, Amax, Bmax, na, nb, 16); r.update(L=L, Amax=Amax, Bmax=Bmax, na=na, nb=nb)
    res.append(r); print({k: v for k, v in r.items() if k != 'channels'}, len(r['channels']), f"{time.time()-t0:.0f}s", flush=True)
json.dump(res, open(sys.argv[1], 'w'), indent=1)
