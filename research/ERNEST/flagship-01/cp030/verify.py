"""Reproduce CP030 in Python 3 + NumPy. The matter currents are free controls."""
import csv
from pathlib import Path
import numpy as np
from numpy import pi, cosh, sinh
rng=np.random.default_rng(3001)
eta=np.diag([-1.,1.,1.,1.])
sdot=lambda a,b: np.conjugate(a)@eta@b
s=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
I=np.eye(2)
Z=np.zeros((2,2))
b=np.diag([1,1,-1,-1])
a=[np.block([[Z,si],[si,Z]]) for si in s]
g5=np.block([[Z,I],[I,Z]])
def spinor(p,chi,m):
    e=np.hypot(np.linalg.norm(p),m)
    return np.sqrt(e+m)*np.r_[chi, sum(v*si for v,si in zip(p,s))@chi/(e+m)]
def trans(u,v):
    return np.array([u.conj()@(g5@v),*[u.conj()@(ai@g5@v) for ai in a]])
def kernel(q,j,k,M=1.,g=.2):
    assert abs(sdot(k,k))<1e-13
    qq=sdot(q,q)
    av=g*(j+q*sdot(q,j)/M**2)/(M**2+qq)
    qa=sdot(q,av)
    assert np.max(abs((M**2+qq)*av-q*qa-g*j))<5e-12
    qk=sdot(q,k)
    ka=sdot(k,av)
    good=.5*(qk*qk*sdot(av,av)-qk*np.conjugate(ka)*qa).real
    fv=1j*(qk*(eta@av)-ka*(eta@q))
    ep=np.exp(1j*np.arange(64)*2*pi/64)
    ff=(ep[:,None]*fv).real
    direct=np.mean(np.sum((ff@eta)*ff,axis=1)+M**2*(ep*ka).real**2-g*(ep*ka).real*(ep*sdot(k,j)).real)
    assert abs(good-direct)<2e-11
    return good

k=np.array([1.,0,0,1])
q0=np.array([0.,0,0,.4])
samples=[]
for _ in range(600):
    pp=rng.uniform(.01,.6)
    mm=rng.uniform(.03,.8)
    ee=np.hypot(pp,mm)
    ch=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
    ch/=np.linalg.norm(ch,axis=1)[:,None]
    j=trans(spinor([0,0,-pp],ch[0],mm),spinor([0,0,pp],ch[1],mm))
    expect=np.r_[0, [ch[0].conj()@si@ch[1]*u for si,u in zip(s,[2*ee,2*ee,2*mm])]]
    assert np.max(abs(j-expect))<5e-14
    q=np.array([0,0,0,2*pp])
    pval=kernel(q,j,k)
    assert pval>=-2e-14 and abs(pval-kernel(q,j,k*np.array([1,1,1,-1])))<1e-14
    samples.append(pval)

# Positive-energy transitions with opposite transverse boosts and opposite spins.
rows=[]
p=.2
m=.3
for rap in [0.,.1,.4,1.]:
    jj=[]
    for t in [-1,1]:
        chi=np.array([1,t])/np.sqrt(2)
        B=cosh(rap/2)*np.eye(4)+t*sinh(rap/2)*a[0]
        j=trans(B@spinor([0,0,-p],chi,m),B@spinor([0,0,p],chi,m))
        want=2*np.hypot(m,p)*np.array([sinh(rap),t*cosh(rap),0,0])
        assert np.max(abs(j-want))<5e-14
        jj.append(j)
    value=kernel(q0,jj[0]+jj[1],k)
    assert abs(value-kernel(q0,jj[0]+jj[1],np.array([1.,0,0,-1.])))<1e-14
    if rap>0: assert value<0
    rows.append([rap,kernel(q0,jj[0],k),kernel(q0,jj[1],k),value,(jj[0]+jj[1])[0].real])
with Path(__file__).with_name('currents.csv').open('w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['rapidity','one_pair','other_pair','coherent_sum','time_amplitude_sum'])
    w.writerows(rows)
assert kernel(q0,np.array([1.,0,0,0]),k)<0
assert kernel(q0,np.array([0.,0,0,1.]),k)==0
print(f'NumPy {np.__version__}; 600 equal-mass Breit pairs: minimum radial residual={min(samples):.9g}.')
print('Counterstream rows:',rows)
