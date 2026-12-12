import json
from tests import coefficients
def controls():
    for R,zeta,x,f,z in [(480.,.01,4.875,67.54412776129672,7.846625948158159),
                         (640.,.003,5.125,83.80782102586574,7.015002513335316)]:
        mu,_=coefficients(.25,zeta)
        b=(mu/.25)*2*R
        req=(f-1)*x
        yield dict(R=R,zeta=zeta,offset=x,available_whole_star_binding=b,required_shell_mass_shift=req,shortfall_factor=req/b,
                 maximum_frozen_z_after_allocating_all_binding=z/max(1.,f-b/x))
if __name__=='__main__':print(json.dumps(list(controls()),indent=2))
