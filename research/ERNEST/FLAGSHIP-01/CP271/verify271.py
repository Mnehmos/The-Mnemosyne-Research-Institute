import json
j=json.load(open('result271.json'));s=json.load(open('flat271.json'))
assert j['fd_errors'][-1]<1.1e-11
assert len(j['results'])==4
x,y,z,q=j['results']
for d in (x,y,z,q): assert [n['dim'] for n in d['anchored']]==[4,8,12,16]
for d in (x,y,z,q):
 r=d['anchored'][-1]
 assert r['min_eigen_tail']>.995 and .25<r['min_negative_plus_tail']<.26
 assert r['min_negative']<.00002
assert q['anchored'][0]['min_negative']>.278 and q['anchored'][0]['min_eigen_tail']<.00013
assert abs(z['anchored'][-1]['min_negative_plus_tail']-q['anchored'][-1]['min_negative_plus_tail'])<1e-8
assert s[-1]['real_negative_fraction']>.499999 and s[-1]['complex_negative_fraction']<5e-18
print('Tangent derivative, cutoff/tail controls, independent quadrature and real/complex Fourier witness verified.')
