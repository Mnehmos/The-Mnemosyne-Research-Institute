import csv
from gate import Mat,solve
if __name__=='__main__':
 with open('extend.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow('Pmax N x_target dual_upper lower purity cuts iters'.split())
    for P in [4.,8.,16.,32.]:
        M=Mat(P,16,600,.03)
        for x in [36.,48.,64.]:
            a=solve(M,x,70)
            w.writerow([P,16,x,*[a[k] for k in ('upper','lower','purity','cuts','iters')]]);f.flush()
