"""Secondary amplitude and same follow-up checks."""
import csv,sys
from verify import run,header
if __name__=='__main__':
    ref=len(sys.argv)>1
    pars=[(y,s*.11*W/y,W,tf,36,148,2e-9) for y in [.5,1.5] for s in [-1,1] for W in [1.25,3.] for tf in [7.3,9.5]]
    if ref:
        with open('low.csv') as f:
            d=[r for r in csv.DictReader(f) if float(r['M_core_min'])>=.15]
        b=min(d,key=lambda r:float(r['Kmax']))
        pars=[tuple(float(b[k]) for k in ['y','A','W','tf'])+res for res in [(36,230,4e-11),(45,320,2e-11),(45,420,7e-12)]]
    with open('low_refined.csv' if ref else 'low.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(header+(['in_early','in_late','out_from_origin','out_late'] if ref else []))
        for p in pars:
            row=run(p,ref); w.writerow(row); f.flush(); print(row,flush=True)
