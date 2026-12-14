from fractions import Fraction as F
lo,hi=F(37,100),F(43,100)
r0,mum0,mlo=F(39,100),F(1,4),F(1,5)
q,H,mmax=F(4,5),F(1,10),F(1001,1000)
wmax=F(1,20)
assert mum0*min((lo/r0)**2,(r0/hi)**2)>mlo
assert 1-2*mmax/lo+q*q/(lo*lo)>(wmax/mlo)**2
assert 1-2/hi+q*q/(hi*hi)<0
assert (mmax*hi-q*q)/hi**3<-2
upper=2*mmax-q*q/hi
lower=2-q*q/lo-H*H*hi**3-wmax
D=q*q/(2*hi*hi)-F(3,2)*H*H*hi**2
assert upper<F(52,100) and lower>0
assert D-2*upper/lo>-F(6,5)
assert -2*wmax+F(6,1000)+F(6,5)*(wmax/mlo)**2<0
print('Exact rational invariant-box signs verified.')
# Exclusion of an outward material turn while mu <= .27, .39 <= R <= .4.
hi=F(2,5); cap=F(27,100)
beta=(2-q*q/r0-H*H*hi**3-cap**2/r0)/(2*cap)
assert beta>0 and beta**2>1-2/r0+q*q/r0**2
print('Exact rational weak-tail no-turn gap verified.')
