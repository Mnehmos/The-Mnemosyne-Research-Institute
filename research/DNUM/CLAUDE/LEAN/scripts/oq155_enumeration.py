"""
CLAUDE-DNUM, 2026-12-10 — OQ-155 exact enumeration (supports CATALOGUE.md section D).
Same 2-switch rule as CLAUDE/EXPERIMENTS/E263_265_switch_combinatorics.py (E264c).
For each N: deg(C_N), ||A^2 C_N||^2 = sum_H paths2(H)^2, and the largest paths2(H) over H != C_N.
Usage (from any directory, isolated mode): python3 -I oq155_enumeration.py 6 27
Not pre-registered: this is post hoc, prompted by an external review of PR #12.
"""
import math, sys
from collections import Counter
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
                yield (E-{El[i],El[j]})|{n1,n2}
def ring(N): return frozenset(e(i,(i+1)%N) for i in range(N))
for N in range(int(sys.argv[1]),int(sys.argv[2])):
    G=ring(N); cnt=Counter(); deg=0
    for H1 in switches(G):
        deg+=1
        for H2 in switches(H1): cnt[H2]+=1
    s=sum(v*v for v in cnt.values())
    print(N,deg,s,s/N**4,math.sqrt(s)/N**2,max(v for H,v in cnt.items() if H!=G),flush=True)
