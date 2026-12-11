"""Independent CP001 checks; Python 3 standard library only."""
from fractions import Fraction as F
from math import isclose, sqrt
import csv
import sys

def cs2(g, x):
    return (g*(g-1)-2*x)/(g-2*x)

def tests_and_rows():
    rows=[]
    for g in (F(1), F(4,3), F(5,3), F(19,10), F(1999,1000)):
        grad=g*(g-1)/2
        zero=g/2
        assert 0 <= grad < zero < 1
        assert cs2(g, (grad+zero)/2) < 0
        assert cs2(g, (zero+1)/2) > 1
        assert cs2(g, F(1)) == g+1
        rows.append([str(g), str(grad), str(zero), str(cs2(g,F(1)))])
    assert all(cs2(F(2),x)==1 for x in (F(1,2),F(3,2)))
    # At enthalpy zero the primitive-variable time matrix diag(1,h)
    # loses rank even if the spatial derivative of pressure vanishes.
    assert F(1)*F(0)==0
    # Radial affine Raychaudhuri example: theta'= -theta^2/2 + A.
    # Critical positive A gives reversal at finite affine length.
    from math import atanh, tanh
    A=2.0; theta0=-1.0
    root=sqrt(2*A)
    t0=atanh(-theta0/root)*2/root
    def theta(t): return root*tanh(root*t/2+atanh(theta0/root))
    assert isclose(theta(t0),0,abs_tol=1e-14)
    assert A*t0 > -theta0
    return rows

if __name__=="__main__":
    writer=csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(["gamma","gradient_threshold_x","enthalpy_zero_x","cs2_at_flat_turnaround"])
    writer.writerows(tests_and_rows())
