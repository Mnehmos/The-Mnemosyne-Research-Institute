"""Instantiate the previously audited CP256 interval kernel for frozen new factors."""
import json,re,sys
from fractions import Fraction as F
from pathlib import Path
r=[q for q in json.load(open('proposed_witnesses.json')) if (q['ell'],q['mix'])in [('3',10),('5',50)]]
json.dump(r,open('witness_inputs.json','w'),sort_keys=True,indent=2)
a=Path('cp256/slab_fast.cpp').read_text()
for x in r:
 n=len(x['coeffs']);print(x['ell'],n, max(abs(float(c))for v in x['coeffs']for c in v))
 z='long long k[%d][8]={%s};'%(n, ',\n'.join('{'+','.join(str(int(F(c)*10**7))for c in row)+'}'for row in x['coeffs']))
 b=re.sub(r'int k\[2\]\[8\]=\{.*?\};',z,a,flags=re.S)
 # Coefficient integer magnitudes are small enough to convert exactly to double.
 b=b.replace('inline I rat(int p,int q)','inline I rat(long long p,long long q)').replace('std::array<std::array<DA,4>,2>','std::array<std::array<DA,4>,'+str(n)+'>').replace('h<2;','h<'+str(n)+';').replace('a<2;','a<'+str(n)+';').replace('std::array<std::array<I,8>,2>','std::array<std::array<I,8>,'+str(n)+'>').replace('rat(k[a][b],100000)','rat(k[a][b],10000000)').replace('rat(951,500)','rat('+str(int(F(x['Tmax'])*1000))+',1000)').replace('count>5000000','count>15000000')
 assert '10000000)' in b and 'int k[2]' not in b and max(abs(int(F(c)*10**7))for v in x['coeffs']for c in v)<2**53
 Path(f'slab_{x["ell"]}.cpp').write_text(b)
