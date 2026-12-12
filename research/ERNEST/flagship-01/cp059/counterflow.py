import csv
from flow import Flow,solve
if __name__=='__main__':
 with open('counterflow.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow('Pmax N x_target r_target case dual_upper sampled_lower cuts iters repair min_eig'.split())
    for N,ls in [(18,[40.,48.]),(24,[36.,42.])]:
        B=Flow(4.,N,750,.026)
        for x in ls:
            a=solve(B,x,'counterflow',110,outer=True);w.writerow(a);f.flush();print(a,flush=True)
