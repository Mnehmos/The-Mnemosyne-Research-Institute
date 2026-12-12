"""Directed mpmath interval enclosure of the L1 derivative inputs, up to order four."""
import csv,json,math,sys
from collections import defaultdict
from mpmath import iv
iv.dps=27
N=4
def mul(a,b):
    return [sum(a[k]*b[i-k] for k in range(i+1)) for i in range(N+1)]
def div(a,b):
    y=[]
    for i in range(N+1):y.append((a[i]-sum(b[k]*y[i-k] for k in range(1,i+1)))/b[0])
    return y
def root(a):
    y=[iv.sqrt(a[0])]
    for j in range(1,N+1):y.append((a[j]-sum(y[k]*y[j-k] for k in range(1,j)))/(2*y[0]))
    return y
one=[iv.mpf(1)]+[iv.mpf(0)]*N
def add(a,b):return [x+y for x,y in zip(a,b)]
def scale(a,c):return [x*c for x in a]
def bterms():
    rows=[{(0,0):1}]
    for i in range(N):
        nxt=defaultdict(int)
        for (j,k),c in rows[-1].items():
            if j:nxt[j-1,k]+=c*j
            nxt[j+1,k+1]+=2*c*k
            nxt[j+1,k+2]-=2*c
        rows.append({a:b for a,b in nxt.items() if b})
    return rows
BT=bterms()
case=[('g',0,0),('g',0,1),('g',1,0),('h',0,0),('h',0,1),('h',1,0),('h',-1,0),('h',-1,1)]
def cell_b(x,z,edge):
    if not edge:
        e=iv.exp(1-1/z)
        return [e*sum(c*x**j/z**k for (j,k),c in row.items()) for row in BT]
    top=z.b
    if not float(top.b)<1/(2*N):raise ValueError(top)
    e=iv.exp(1-1/top)
    b=[iv.mpf([0,e.b])]
    for row in BT[1:]:
        r=e*sum(abs(c)/top**k for (j,k),c in row.items())
        b.append(iv.mpf([-r.b,r.b]))
    return b
def go(lo,hi,panels):
    a=iv.mpf(lo);h=(iv.mpf(hi)-a)/2
    ws={str(c):[iv.mpf(0) for j in range(N+1)] for c in case}
    b2=[iv.mpf(0) for j in range(N+1)]
    L=h*2/panels; I=iv.mpf(0)
    factorial=[math.factorial(i) for i in range(N+1)]
    for i in range(panels):
        l=iv.mpf(2*i)/panels-1;r=iv.mpf(2*(i+1))/panels-1
        x=iv.mpf([l.a,r.b]);z=1-x**2
        b=[q/h**j for j,q in enumerate(cell_b(x,z,i in (0,panels-1)))]
        I+=L*b[0]**2
        for j in range(N+1):
            b2[j]+=L*abs(sum(math.comb(j,k)*b[k]*b[j-k] for k in range(j+1)))
        p=[a+h*(1+x),*one[:-1]]
        E=root(add(one,mul(p,p)));u=root(div(add(E,one),scale(E,2)));d=div(mul(p,u),add(E,one))
        inv=div(one,p)
        for f,n,ep in case:
            fun=u if f=='g' else d
            if n:fun=mul(fun,p if n==1 else inv)
            if ep:fun=mul(fun,E)
            arr=ws[str((f,n,ep))]
            for j in range(N+1):
                arr[j]+=L*abs(sum(math.comb(j,k)*b[k]*factorial[j-k]*fun[j-k] for k in range(j+1)))
    C=iv.sqrt((2/iv.pi)/I.a)
    upper=lambda x: math.nextafter(float(x.b),math.inf)
    lower=lambda x: math.nextafter(float(x.a),-math.inf)
    return dict(b2_integral_lower=lower(I),b2_integral_upper=upper(I),b2_deriv=[upper(v) for v in b2],
                weighted={k:[upper(C*v) for v in vs] for k,vs in ws.items()})
if __name__=='__main__':
    p=int(sys.argv[1]) if len(sys.argv)>1 else 1024
    d=dict(panels=p,L=go('.22','.85',p),H=go('1.03','1.70',p))
    with open('constants_interval.json','w') as f:json.dump(d,f,indent=2);f.write('\n')
