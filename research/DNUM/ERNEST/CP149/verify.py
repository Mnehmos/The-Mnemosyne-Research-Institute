from decimal import Decimal as D,getcontext
import json
getcontext().prec=72
o=D(1); mu=D('.25'); h=D('.1')
def case(q):
 rminus=o-(o-q*q).sqrt();rplus=2-rminus
 kap=(rplus-rminus)/(2*rminus**2)
 fo=lambda x:(x-rplus)*(x-rminus)/x**2
 fi=lambda x:1-h*h*x*x
 bi=lambda x:(2*x+mu*mu-q*q-h*h*x**4)/(2*mu*x)
 bo=lambda x:bi(x)-mu/x
 f=lambda x:bi(x)**2-fi(x)
 def bisect(a,b):
   assert f(a)<0<f(b)
   for _ in range(210):
    c=(a+b)/2
    if f(c)<0:a=c
    else:b=c
   return (a+b)/2
 lower=q*q-mu*mu
 a=lower/2
 b=rminus
 # At a the de Sitter correction makes beta_i near zero, negative potential.
 t=bisect(a,b)
 assert 0<t<rminus and fi(t)>0 and fo(t)>0
 assert bi(t)>0 and bo(t)>0 and mu/t>0
 assert abs(bi(t)-bo(t)-mu/t)<D('1e-67')
 # For these samples beta_i, beta_o are increasing from t to R=2.
 assert q*q-mu*mu>3*h*h*D(2)**4
 assert fo(D(2))>0 and f(D(2))>0
 assert abs(f(rplus)-bo(rplus)**2)<D('1e-67')
 assert abs(f(rminus)-bo(rminus)**2)<D('1e-67')
 tests=[]
 rm3=bo(rminus)
 for e in (4,6,8,10,12):
  d=(rminus-t)*D(10)**(-e); x=rminus-d
  v=f(x).sqrt()
  vin=1/(bo(x)+v)
  vout=(bo(x)+v)/fo(x)
  assert abs((bo(x)-v)*vout-1)<D('1e-50')
  tests.append(dict(d=float(d),inward_vdot=float(vin),outward_vdot=float(vout),
                    scaled_outward=float(kap*d*vout/rm3)))
 assert abs(D(str(tests[-1]['scaled_outward']))-1)<D('1e-8')
 row=dict(Q=float(q),rminus=float(rminus),rplus=float(rplus),rturn=float(t),turn_beta_out=float(bo(t)),kap=float(kap),vminus=float(rm3),tests=tests)
 return row
rows=[case(q) for q in map(D,['.8','.9','.99','.999999'])]
# Exact RN tortoise primitive for the outgoing null comparator, r<r_-.
def shift(d,rm,gap):
 rp=rm+gap
 def v(d):
  r=rm-d
  return 2*r+2*rp**2/gap*(gap+d).ln()-2*rm**2/gap*d.ln()
 a=rm/D(100)
 leading=lambda d:2*rm**2/gap*(1+gap/d).ln()
 return float(v(d)-v(a)),float(leading(d)-leading(a))
comparison=[dict(gap=float(gap),d=float(d),dv=shift(d,o,gap)) for gap in map(D,['.1','.001','.000001']) for d in map(D,['.0001','.00000001','.0000000001'])]
assert all(abs(x['dv'][1]/x['dv'][0]-1)<.03 for x in comparison)
with open('result.json','w') as out:json.dump(dict(dust=rows,null_contrast=comparison),out,indent=2);out.write('\n')
print(rows[0])
