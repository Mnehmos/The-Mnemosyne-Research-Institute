# Check: for every 2-path C->K->H, every touched cycle edge lies within cycle distance 1 of R = C\H
# (i.e. shares a vertex with an edge of R), unless H == C. Also |R| in {2,3,4}.
import sys
def e(a,b): return (a,b) if a<b else (b,a)
def switches(E):
    El=sorted(E)
    for i in range(len(El)):
        a,b=El[i]
        for j in range(i+1,len(El)):
            c,d=El[j]
            if len({a,b,c,d})<4: continue
            for n1,n2 in ((e(a,c),e(b,d)),(e(a,d),e(b,c))):
                if n1 in E or n2 in E: continue
                yield (El[i],El[j]),(E-{El[i],El[j]})|{n1,n2}
for N in range(int(sys.argv[1]),int(sys.argv[2])):
    C=frozenset(e(i,(i+1)%N) for i in range(N)); bad=0; sizes=set(); n=0
    for rem1,K in switches(C):
        for rem2,H in switches(K):
            n+=1
            R=C-H; touched={x for x in rem1+rem2 if x in C}
            if H==C: continue
            sizes.add(len(R)); Rv={v for ed in R for v in ed}
            for t in touched-R:
                if not (set(t)&Rv): bad+=1
    print(N,"paths",n,"|R| sizes",sorted(sizes),"violations",bad,flush=True)
