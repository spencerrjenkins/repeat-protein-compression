import json,subprocess,random,sys,itertools,statistics as st,numpy as np,collections as C
from concurrent.futures import ThreadPoolExecutor
import lib
def post(b):
    p=subprocess.run(["curl","-s","-m","180","-H","Content-Type: application/json","--data-binary","@-","https://search.rcsb.org/rcsbsearch/v2/query"],input=json.dumps(b).encode(),capture_output=True)
    return json.loads(p.stdout)
def t(a,o,v): return {"type":"terminal","service":"text","parameters":{"attribute":a,"operator":o,"value":v}}
base=[t("rcsb_entry_info.polymer_entity_count","equals",1),t("rcsb_entry_info.polymer_entity_count_protein","equals",1),t("rcsb_entry_info.deposited_polymer_entity_instance_count","range",{"from":2,"to":24,"include_lower":True,"include_upper":True}),t("rcsb_entry_info.deposited_atom_count","less",40000)]
BINS=[("XR <=1.5",[("X-RAY DIFFRACTION"),0,1.5]),("XR 1.5-2.0",["X-RAY DIFFRACTION",1.5,2.0]),("XR 2.0-2.5",["X-RAY DIFFRACTION",2.0,2.5]),("XR 2.5-3.0",["X-RAY DIFFRACTION",2.5,3.0]),("XR 3.0-4.0",["X-RAY DIFFRACTION",3.0,4.0]),("EM <=3.0",["ELECTRON MICROSCOPY",0,3.0]),("EM 3.0-4.0",["ELECTRON MICROSCOPY",3.0,4.0]),("EM 4.0-8.0",["ELECTRON MICROSCOPY",4.0,8.0])]
random.seed(20261209); N=int(sys.argv[2]); jobs=[]
for name,(m,lo,hi) in BINS:
    q={"type":"group","logical_operator":"and","nodes":base+[t("exptl.method","exact_match",m),t("rcsb_entry_info.resolution_combined","range",{"from":lo,"to":hi,"include_lower":False,"include_upper":True})]}
    r=post({"query":q,"return_type":"entry","request_options":{"return_all_hits":True,"results_content_type":["experimental"]}})
    ids=[x["identifier"] for x in r["result_set"]]; print(name,"pool",len(ids),flush=True)
    for i in random.sample(ids,min(N,len(ids))): jobs.append((name,i))
EXTRA=sys.argv[3].split() if len(sys.argv)>3 else []
for i in EXTRA: jobs.append(("NAMED "+i,i))
with ThreadPoolExecutor(5) as ex: list(ex.map(lambda j:lib.fetch(j[1]),jobs))
out=C.defaultdict(list)
for name,pid in jobs:
    c=lib.cas(pid)
    chs=[k for k,v in c.items() if len(v)>=20]
    if len(chs)<2: continue
    if len(chs)>8:
        rng=random.Random(1); chs=rng.sample(chs,8)
    vals=[]
    for a,b in itertools.combinations(chs,2):
        da={(r[0]):r[2] for r in c[a]}; db={(r[0]):r[2] for r in c[b]}
        co=sorted(set(da)&set(db))
        if len(co)<20: continue
        P=np.array([da[i] for i in co]);Q=np.array([db[i] for i in co]); vals.append((lib.rmsd(P,Q),len(co)))
    if vals: out[name].append(dict(pid=pid,nch=len(c),rms=[v[0] for v in vals],med=st.median(v[0] for v in vals),n=st.median(v[1] for v in vals)))
json.dump(out,open(sys.argv[1],"w"))
print("bin | entries | median of entry-median pair RMSD | p10 | p25 | p75 | p90 | % entries median<0.1 | <0.3 | <0.5 | <1.0 | >2.0")
for k,v in out.items():
    m=sorted(x['med'] for x in v); f=lambda t:round(100*sum(y<t for y in m)/len(m))
    g=lambda p:round(m[int(p*(len(m)-1))],3)
    print(k,'|',len(v),'|',g(.5),'|',g(.1),'|',g(.25),'|',g(.75),'|',g(.9),'|',f(.1),'|',f(.3),'|',f(.5),'|',f(1.),'|',100-f(2.))
