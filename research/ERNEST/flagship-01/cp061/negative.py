from certify import Fr,compute
import numpy as np
try:
    # .992 is below the independent finite numerical comparator ~.994622.
    compute(*map(Fr,["9",".75","10.54",".344",".493",".992",".001"]))
except np.linalg.LinAlgError as e:
    print("Expected insufficient guard or bound:",e)
else:
    raise AssertionError("False target was not rejected")
