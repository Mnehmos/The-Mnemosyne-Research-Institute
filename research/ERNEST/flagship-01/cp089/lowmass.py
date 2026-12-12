import json
from audit import direct
if __name__=='__main__':
    a=json.load(open('lower.json'))
    out=[dict(a=x['a'],test=direct(96.,x['best_K'],x['best_T'],260,rng=(x['a'],1.2)))
         for x in a['lower'][:4]]
    out.append(dict(a=.1,test=direct(384.,40,.58,305)))
    print(json.dumps(out,indent=2))
