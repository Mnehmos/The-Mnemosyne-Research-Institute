import glob,json,csv
rows=[json.load(open(f))|dict(file=f) for f in sorted(glob.glob('run_*.json'))]
assert len(rows)==14
keys=('file','N','tag','ratio','cfl','rho_L1','boundary_ledger','min_thermal_pressure','lab_RH_abs','entropy_production_num','entropy_production_exact')
with open('summary.csv','w') as f:
    w=csv.DictWriter(f,keys,extrasaction='ignore',lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
assert all(j['min_thermal_pressure']>0 and 0<j['entropy_production_num'] for j in rows)
assert max(j['boundary_ledger'] for j in rows)<1e-12
