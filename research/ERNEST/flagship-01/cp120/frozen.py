#!/usr/bin/env python3
import json
import mpmath as m
m.mp.dps=100

def bound_const(L):
    return 1+m.log(max(m.mpf(1),L-1))/2+(L**2-1)/4+(L-1)/2
def c0(L):
    return (L**2-2)/4+(L-2)/2+m.log(4*(L-1))/2
def segments(q,L):
    l=L-1
    a=q-1; b=l
    ts=sorted(set([a,b]+[x for x in [-q,0,q,l-q,l/2] if a<x<b]))
    seg=[]
    for L0,U in zip(ts,ts[1:]):
        t=(L0+U)/2
        s=m.sign(t)
        _,A,B=min([(q,q,0),(abs(t),0,s),(l-t,l,-1)],key=lambda k:k[0])
        seg.append((L0,U,s,A,B))
    return seg
def II(q,L,z):
    b=z/2; F=0
    for l,u,s,a,c in segments(q,L):
        polys=[a*(1-q*q),2*a+c*(1-q*q),a+2*c,c]
        for j,v in enumerate(polys):
            if not v:continue
            poly=sum(b**i*(u**(j-i)-l**(j-i))/(j-i) for i in range(j))
            if b**j:
                if z==0:log=m.log(abs(u/l))
                else:log=m.log(u-b)-m.log(l-b)
                poly+=b**j*log
            F+=s*v*poly/(4*q)
    return F
def qnum(q,L,z):
    F=0
    for l,u,s,a,c in segments(q,L):
        F+=m.quad(lambda t:s*((1+t)**2-q*q)*(a+c*t)/(2*q)/(2*t-z),[l,u])
    return F
def check():
    out=[]
    for L in [m.mpf('1.3'),m.mpf(2),m.mpf(4)]:
        for q in [m.mpf('1e-9'),m.mpf('.03'),m.mpf('.5'),m.mpf('.99')]:
            a=II(q,L,0); b=qnum(q,L,0)
            assert 2*a<=m.log(1/q)+bound_const(L)
            assert abs(a-b)<m.mpf('1e-65')
            out.append(dict(L=float(L),q=float(q),static=float(a),err=float(abs(a-b)),
                            asymptotic_residual=float(2*a-(c0(L)+1-m.log(2*q)))))
    return out
def G(y):
    return m.log(1+y*y)/2-1+y*m.atan(1/y)
def positive_root_for_ratio(R):
    low=m.mpf('1e-30'); hi=max(1,5/R)
    for _ in range(240):
        y=(low+hi)/2
        if G(y)>-m.log(R): hi=y
        else: low=y
    return (low+hi)/2
def qlimit():
    rows=[]
    for L in [m.mpf('1.5'),m.mpf(2),m.mpf(4)]:
        for k in [m.mpf(v) for v in ['.075','.045','.025']]:
            z0=m.exp(c0(L)-1/k)
            for R in [m.mpf(t) for t in ['.3','1','2','2.65','2.8','4.0']]:
                q=z0*R/2
                form=2*k*II(q,L,0)
                if R<m.e:
                    y=positive_root_for_ratio(R)
                    w=m.findroot(lambda w:2*k*II(q,L,2*q*w)-1,(1j*y,1j*y*1.00003),tol=m.mpf('1e-75'))
                    err=abs(2*k*II(q,L,2*q*w)-1)
                    assert m.im(w)>0 and err<m.mpf('1e-72')
                    row=dict(re_over_2q=float(m.re(w)),im_over_2q=float(m.im(w)),asymptotic_y=float(y),
                             relative_growth_error=float(abs(m.im(w)/y-1)),det_residual=float(err))
                else:
                    assert form<1
                    row={}
                rows.append(dict(L=float(L),k=float(k),R=float(R),q=m.nstr(q,18),form_coefficient=float(form),**row))
    return rows

def form_edges():
    out=[]
    for L in [m.mpf('1.5'),m.mpf(2),m.mpf(4)]:
        for k in [m.mpf(t) for t in ['.075','.045','.025']]:
            z0=m.exp(c0(L)-1/k)
            R=m.findroot(lambda R: 2*k*II(z0*R/2,L,0)-1,(m.mpf('2.6'),m.mpf('2.8')),tol=m.mpf('1e-69'))
            assert abs(R/m.e-1)<.004
            out.append(dict(L=float(L),k=float(k),R_form=float(R),relative_to_e=float(R/m.e-1)))
    return out

if __name__=='__main__':
    print(json.dumps(dict(form_checks=check(),weak_roots=qlimit(),exact_form_edges=form_edges()),indent=2))
