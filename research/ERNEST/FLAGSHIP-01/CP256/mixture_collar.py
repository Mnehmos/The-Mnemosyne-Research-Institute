from collar import *
from exact import exact_rho
from model import *
a=json.load(open('mixture_exact.json'))
C=[list(map(F,c)) for c in a['coefficients']];W=list(map(F,a['widths']))
l=F(a['ell']);y0=F(a['yend']);dl=F(1,1000);dy=F(1,10000)
e=I(l-dl,l+dl);edge=I(y0-dy,y0+dy);T=(l+dl)*(y0+dy);assert T<F('1.902')
def sum_field(e,y,k):
 z=ZERO
 for c in C:z=plus(z,fields(e,y,W,c)[k])
 return z
N=1024;der=ZERO
for j in range(N):
 h=I(y0*j/N,y0*(j+1)/N);der=plus(der,times(R(y0/N),sum_field(e,h,1)))
bound=F(upper_abs(der),P);tim=F(upper_abs(sum_field(e,edge,0)),P)
x,y=a['prefix_integer_interval']
loss=R(dl*bound+dy*tim)[1]
assert y+loss<0,(y,loss)
out=dict(ell_interval=[str(l-dl),str(l+dl)],y_interval=[str(y0-dy),str(y0+dy)],prefix_range_units_1e34=[x-loss,y+loss],prefix_range=[float(F(x-loss,P)),float(F(y+loss,P))],max_time=str(T),n=N)
print(out);json.dump(out,open('mixture_collar.json','w'),indent=2,sort_keys=True)
