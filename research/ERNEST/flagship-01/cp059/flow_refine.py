import csv,numpy as np
from gate import frame
from flow import Flow,solve
def current_check():
    z=np.random.default_rng(590)
    x=np.linspace(.22,36,17);P=4.;B=Flow(P,12,520,.030)
    g,h,_,_,gp,hp=frame(P,12,720,x/P)
    errors=[]
    for _ in range(160):
        c=z.normal(size=12)+1j*z.normal(size=12);cw=B.W@c
        j=4*np.imag((g@cw).conj()*(gp@cw)+(h@cw).conj()*(hp@cw))
        j2=np.einsum('i,xij,j->x',c.conj(),B.J(x),c).real
        errors.append(np.max(abs(j-j2))/(1+np.max(abs(j))))
    print('scaled current matrix max defect',max(errors))
    assert max(errors)<3e-6
if __name__=='__main__':
    current_check()
    with open('flow_refine.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow('Pmax N x_target r_target case dual_upper sampled_lower cuts iters repair min_eig'.split())
        for P,N,ls in [(4.,14,[20.,28.,36.]),(8.,14,[20.,28.,36.]),(16.,14,[28.,36.]),(4.,18,[28.])]:
            M=Flow(P,N,620,.024)
            for x in ls:
                for case in ('pure','mixed'):
                    d=solve(M,x,case,88);w.writerow(d);f.flush()
