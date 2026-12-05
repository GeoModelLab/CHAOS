import json,copy
REF={"gpp":{"lo":55,"hi":110,"inv":True,"voice":"sine","lp":0},"reco":{"lo":220,"hi":330,"inv":False,"voice":"sine","lp":0},"nee":{"lo":27.5,"hi":55,"inv":False,"voice":"table","lp":0},"evi":{"lo":440,"hi":880,"inv":False,"voice":"sine","lp":0}}
U={k:{"level":1,"dist":.9,"on":True} for k in REF}
V=[]
def add(name,family,vars=None,user=None,aci=1200):
    v=copy.deepcopy(REF) if vars is None else vars; u=copy.deepcopy(U) if user is None else user
    V.append({"name":name,"family":family,"vars":v,"user":u,"aci":aci,"bands":{k:[v[k]["lo"],v[k]["hi"]] for k in v}})
add("reference","reference")
for s in (0.0,0.25,0.5,0.75):
    u=copy.deepcopy(U); 
    for k in u: u[k]["dist"]=max(1e-4,.9*s)
    add(f"distortion_x{s}","distortion",user=u)
for k in REF:
    for m in (0.5,2.0):
        u=copy.deepcopy(U); u[k]["level"]=m; add(f"gain_{k}_x{m}","gain",user=u)
u=copy.deepcopy(U); u["gpp"]["level"]=1.5; u["reco"]["level"]=3.0; u["evi"]["level"]=1.16; u["nee"]["level"]=1.25; add("gain_earlier_render","gain",user=u)
v=copy.deepcopy(REF)
for k in v: v[k]["lo"]*=2; v[k]["hi"]*=2
add("pitch_octave_up","pitch",vars=v,aci=2400)
v=copy.deepcopy(REF)
for k in v: v[k]["inv"]=not v[k]["inv"]
add("pitch_direction_flipped","pitch",vars=v)
v=copy.deepcopy(REF)
for k in v: v[k]["hi"]=(v[k]["lo"]+v[k]["hi"])/2
add("pitch_half_range","pitch",vars=v)
v=copy.deepcopy(REF)
for k in v: v[k]["lo"]=v[k]["hi"]=(v[k]["lo"]+v[k]["hi"])/2
add("pitch_fixed","pitch",vars=v); V[-1]["bands"]=copy.deepcopy(V[0]["bands"])
for w in ("add2","pad"):
    v=copy.deepcopy(REF)
    for k in ("gpp","reco","evi"): v[k]["voice"]=w
    add(f"waveform_{w}","waveform",vars=v)
for k in REF:
    u=copy.deepcopy(U); u[k]["on"]=False; add(f"without_{k}","ablation",user=u)
json.dump(V,open("variants.json","w"),indent=0); print(len(V),[x["name"] for x in V])
