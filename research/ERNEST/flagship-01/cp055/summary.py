"""Convergence and certified-form bounds ledger; numerical values are not intervals."""
import csv
from math import sqrt
F=lambda n:list(csv.DictReader(open(n+'.csv')))
def C(r,k):return complex(float(r[k+'_Re']),float(r[k+'_Im']))
D=F('coarse')+F('refine')+F('independent')
out=[]
for r in D:
 eps=.05
 vv=[C(r,'Dyson'+str(i)) for i in [1,2,3]]
 t=[sum(eps**(i+1)*vv[i] for i in range(j)) for j in [1,2,3]]
 b=[eps**(i+2)*float(r['b'+str(i+2)]) for i in range(3)]
 cap=[abs(s)+z for s,z in zip(t,b)]
 exact=abs(C(r,'lin05')); err=[abs(C(r,'lin05')-e) for e in t]
 assert all(e<z+2e-7 for e,z in zip(err,b))
 out.append([r['shape'],r['R'],r['T'],r['pcut'],r['q_fac'],r['rtol'],*map(abs,t),exact,abs(C(r,'completion05')),*cap,*err,
            *[float(r[k]) for k in ['norm_drift','clock_dif','high_pop05','neg_pop05','peak_fixed_high_amp']]])
with open('bounds.csv','w',newline='') as f:
 w=csv.writer(f);w.writerow('shape R T pcut qfac rtol amp_order1 amp_order12 amp_order123 exact_amp completion_amp bound_after1 bound_after2 bound_after3 projection_error1 projection_error2 projection_error3 norm_drift clock_diff high_population negative_population peak_sampled'.split());w.writerows(out)
assert max(x[9] for x in out)<sqrt(.061513)
for n in ['bump','winner']:
 s=[x for x in out if x[0]==n]
 print(n,len(s),'max exact/complete',max(x[9] for x in s),max(x[10] for x in s),'max state-specific bounds',[max(x[j] for x in s) for j in range(11,14)])
print('max norm and clock errors',max(x[-5] for x in out),max(x[-4] for x in out))
