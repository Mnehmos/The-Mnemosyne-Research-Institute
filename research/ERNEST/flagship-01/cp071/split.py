import json
d=json.load(open('local.json'))
for i in range(0,len(d['local']),20):
    with open(f'local-{i//20+1}.json','w') as f: json.dump(d['local'][i:i+20],f,separators=(',',':'))
for k in ['witness','refinement_controls']:
    with open(k+'.json','w') as f: json.dump(d[k],f,indent=2)
