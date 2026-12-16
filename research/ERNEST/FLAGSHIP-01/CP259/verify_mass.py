from mass import *
import numpy as np
from prior.model import mass_proxy
w=np.array(list(map(float,W)))
mx=0
for R0 in map(F,['.2','.74','1.25','3','9','30','60']):
    M=np.array(mass_matrix(R0)).astype('float64').mean(axis=2)/P
    # model.mass_proxy=(1/(4*pi))*[Gauss sum of r² rho].
    # (2/R)*integral r² rho exactly equals the Gauss sum.
    Q=4*np.pi*mass_proxy(float(R0),w,N=768)
    err=np.max(abs(Q-M))/np.max(abs(M));mx=max(mx,err)
    assert err<4e-11,(R0,err)
print('Independent relative mass evaluation control',mx)
