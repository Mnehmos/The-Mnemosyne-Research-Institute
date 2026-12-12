"""Check exact coverage and interval-proof receipt conditions."""
import json,sys
from fractions import Fraction as F
def verify(file,L,end):
    rows=[json.loads(s) for s in open(file)]
    cur=F(1,5)
    for row in rows:
        assert F(row["lo"])==cur
        cur=F(row["hi"])
        assert cur>F(row["lo"])
        assert F(row["L"])==L and F(row["limit"])==F(197,200)
        assert F(row["t"])>=0
        assert row["ok"] and len(row["lower"])==4 and min(row["lower"])>0
    assert cur==end
    print(file,'intervals',len(rows),'min recorded pivot',min(min(r['lower']) for r in rows),'end',cur)
if __name__=='__main__':
    verify("cover100.jsonl",F(1),F(53,10))
    verify("cover075.jsonl",F(3,4),F(15,2))
