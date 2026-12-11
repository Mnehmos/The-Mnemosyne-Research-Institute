import mpmath as m
def smooth(x):
    if x<=0:return m.mpf(0)
    if x>=1:return m.mpf(1)
    return 1/(1+m.exp(1/x-1/(1-x)))
def chi(x): return 1-smooth(abs(x)-8)
def bump(x):
    if abs(x)>=1:return m.mpf(0)
    return m.exp(1-1/(1-x*x))
