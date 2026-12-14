"""X007: L and sigma_u scans of the full-Fock 4D infimum on the light linear grid (8,16,32,48 accuracy ~5e-4, X003),
plus the boost/scaling consistency test E0(sv=1,su,L=1) * su = E0(sv=su=1, L=1/sqrt(su)) (from E0 = h(L^2/(sv su))/(sv^3 su)).
Usage: python3 x007_scaling.py OUT.json"""
import sys, json, time
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import x001_full_fock_4d as X
def total(L, su, Amax, Bmax, na, nb, nmax):
    aa, bb, ww = X.grid(Amax, Bmax, na, nb); pos = aa > 0
    tot = dict(full=0.0, part=0.0, anti=0.0, pair_vac=0.0); chans = []
    for n in range(nmax+1):
        tr = X.traces(X.channel_matrix(aa, bb, ww, n, L, 1.0, su), pos)
        for k in tot: tot[k] += float(2*(1 if n == 0 else 2)*tr[k])
        chans.append(float(tr['full']))
        if n > 3 and abs(tr['full']) < 1e-7*abs(tot['full']): break
    tot['channels'] = chans
    return tot
def main():
  res = dict(L_scan=[], su_scan=[]); t0 = time.time()
  for L in [0.5, 0.7071067811865476, 1.0, 1.4142135623730951, 2.0, 3.0]:
      Bmax = max(16.0, 16.0/L**2); nb = int(min(90, 3.0*Bmax)); nmax = int(max(10, 14/L))
      r = total(L, 1.0, 8.0, Bmax, 32, nb, nmax); r.update(L=L, su=1.0, Bmax=Bmax, nb=nb)
      res['L_scan'].append(r); print({k: v for k, v in r.items() if k != 'channels'}, len(r['channels']), f"{time.time()-t0:.0f}s", flush=True)
  for su in [0.5, 2.0]:
      Bmax = 16.0/su; nb = int(min(90, 3.0*Bmax))
      r = total(1.0, su, 8.0, Bmax, 32, nb, 14); r.update(L=1.0, su=su, Bmax=Bmax, nb=nb)
      res['su_scan'].append(r); print({k: v for k, v in r.items() if k != 'channels'}, len(r['channels']), f"{time.time()-t0:.0f}s", flush=True)
  json.dump(res, open(sys.argv[1], 'w'), indent=1)

if __name__ == "__main__":
    main()
