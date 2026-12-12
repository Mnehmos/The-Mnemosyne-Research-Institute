import json
from shell import frame,audit
if __name__=='__main__':
 for R,zeta in [(1280.,.01),(2560.,.003)]:
    for n,nr in [(int(.68*R)+32,6),(int(.77*R)+48,8)]:
        print(json.dumps(audit(frame(R,n,nr,(2.,4.,8.,16.)),zeta)),flush=True)
