import argparse,json
from sphere import simulate
P=argparse.ArgumentParser();P.add_argument('name');P.add_argument('--N',type=int,default=540)
P.add_argument('--outer',type=float,default=5.6);P.add_argument('--t',type=float,default=1.10)
P.add_argument('--seed',default='zero');P.add_argument('--eos',default='switch')
P.add_argument('--case',default='moderate');P.add_argument('--atm',type=float,default=1e-4)
P.add_argument('--ko',type=float,default=.22);P.add_argument('--order',type=int,default=4)
P.add_argument('--gr',action='store_true');P.add_argument('--ray-at',type=float,default=.12);P.add_argument('--jump',type=float,default=.30);P.add_argument('--cfl',type=float,default=.28);P.add_argument('--flux',action='store_true');P.add_argument('--direct',action='store_true')
a=P.parse_args()
ds,dc,v,L,p={
 'FLRW':(.05,.018,.12,.8,'FLRW'),
 'moderate':(.05,.078,.14,.8,'gauss'),
 'thin':(.05,.078,.44,.83,'gauss'),
 'strong':(.05,.078,.53,1.35,'plateau'),
 'already':(.05,.18,.14,1.5,'gauss'),
 'compact':(.05,.132,.60,1.65,'plateau')}[a.case]
y=simulate((a.eos,ds,dc,v,L,p,a.atm,a.seed),N=a.N,Lout=a.outer,tstop=a.t,order=a.order,ko=a.ko,cfl=a.cfl,flux=a.flux,project=not a.direct,jump=a.jump,gr=a.gr,ray_at=a.ray_at)
s=y['records'][-1]
print({k:y[k] for k in ('case','end','why','failure','first_center_positive','first_center_negative_trace','first_trapped','first_anti','max_anti','central_fd','affine_closure')},'end:', {k:s.get(k) for k in ('Hc','centerD','centerF','Cmax','baryon','margin','exact_error')},flush=True)
json.dump(y,open('result_'+a.name+'.json','w'),indent=2,default=float)
