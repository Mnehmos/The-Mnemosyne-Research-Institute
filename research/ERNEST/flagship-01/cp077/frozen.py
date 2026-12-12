import json
from pairing import caps
if __name__=='__main__':
 out=[]
 for R,zeta,x,ratio,z in [(480.,.01,4.875,67.54412776129672,7.846625948158159),(640.,.003,5.125,83.80782102586574,7.015002513335316)]:
    mu=caps(.25,1,zeta)['mu_universal']
    b=2*R*mu/.25;need=x*(ratio-1.)
    out.append(dict(R=R,zeta=zeta,offset=x,available_whole_budget_2G=b,required_2G=need,shortfall=need/b,
        max_frozen_z_even_allocating_entire_budget=z/max(1,ratio-b/x)))
 print(json.dumps(out,indent=2))
