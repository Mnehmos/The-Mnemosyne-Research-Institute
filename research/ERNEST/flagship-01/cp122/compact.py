import json,sys
with open(sys.argv[1] if len(sys.argv)>1 else "dynamics.full.json") as src:
    j=json.load(src)
for a in j["ramp"]+j["dust"]:
    hist=a["history"]
    a["history"]=hist[::24]
    if a["history"][-1]!=hist[-1]:a["history"].append(hist[-1])
print(json.dumps(j,separators=(',',':')))
