import json,sys,random,statistics as st,collections as C,numpy as np,itertools
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[3]) if 0 else None
import lib
A=json.load(open(sys.argv[1])); OUT=sys.argv[2]; random.seed(20261209)
FAM=[('ANK 3.3.1.1','3.3.1.1'),('TPR 3.3.2.1','3.3.2.1'),('HEAT 3.3.2.2','3.3.2.2'),('ARM 3.3.3.1','3.3.3.1'),('LRR 3.2.1.1','3.2.1.1'),('WD40 4.4.1.1','4.4.1.1'),('Kelch 4.4.1.2','4.4.1.2'),('beta-solenoid 3.1','3.1'),('TIM 4.1.1','4.1.1'),('trefoil 4.3','4.3'),('beta-sandwich beads 5.4','5.4'),('a/b-sandwich beads 5.5','5.5'),('alpha-beads 5.1','5.1'),('coiled coil RDB 2.2','2.2')]
N=int(sys.argv[3]) if len(sys.argv)>3 else 40
jobs=[]
for name,pre in FAM:
    pool=[];seenup=set()
    rows=[a for a in A if a['src']=='RCSB/PDB' and a['rev'] is True]; random.shuffle(rows)
    for a in rows:
        regs=[l for l in a['loci'] if l['type']=='region']
        for i,r in enumerate(regs):
            k=r.get('class') or ''
            if not (k==pre or k.startswith(pre+'.')): continue
            us=[l for l in a['loci'] if l['type']=='unit' and l.get('parent')==i]
            if len(us)<3: continue
            key=tuple(a['up'] or [a['s']])
            if key in seenup: continue
            seenup.add(key)
            try: U=[(int(u['start']),int(u['end'])) for u in us]
            except: continue
            pool.append((a['s'],a['c'],U))
    jobs+= [(name,)+j for j in pool[:N]]
    print(name,"unique-uniprot regions",len(pool),flush=True)
def manual(name,pid,ch,w,s=None,off=0):
    return (name,pid,ch,('win',w,s or w,off))
DES=[('DESIGN DARPin/ANK','1mj0','A'),('DESIGN DARPin/ANK','2qyj','A'),('DESIGN DARPin/ANK','1svx','A'),('DESIGN TPR','1na0','A'),('DESIGN ARM','4db6','A'),('DESIGN ARM','4db9','A'),('DESIGN ARM','4db8','A')]
idx={(a['s'].lower(),a['c']):a for a in A}
for n,p,c in DES:
    a=idx.get((p,c))
    if a:
        us=[l for l in a['loci'] if l['type']=='unit']
        jobs.append((n,p,c,[(int(u['start']),int(u['end'])) for u in us]))
for p,c in [('1k6f','A'),('1cgd','A'),('1bkv','A'),('1qsu','A'),('1cag','A'),('1v7h','A')]: jobs.append(manual('COLLAGEN win9',p,c,9))
for p,c in [('2zta','A'),('1ic2','A'),('2b9c','A'),('1gk6','A'),('3tnu','A'),('1c1g','A'),('1gcl','A')]: jobs.append(manual('COILED-COIL win14',p,c,14))
jobs.append(manual('DESIGN 4ANK win33 (manual)','1n0r','A',33,33,12))
NEG=[('1ubq','A'),('1crn','A'),('2lzm','A'),('1lyz','A'),('1mbn','A'),('5pti','A'),('7rsa','A'),('2ci2','I'),('1stn','A'),('2rn2','A'),('1a2p','A'),('1ake','A'),('1hrc','A'),('1bta','A'),('1pga','A')]
for w in (9,14,35):
    for p,c in NEG: jobs.append(manual(f'NEG CONTROL win{w}',p,c,w))
ids=sorted({j[1] for j in jobs})
print("entries",len(ids),flush=True)
with ThreadPoolExecutor(5) as ex: list(ex.map(lib.fetch,ids))
res=C.defaultdict(list); fail=C.Counter()
cache={}
for name,pid,ch,U in jobs:
    c=cache.setdefault(pid,lib.cas(pid)) if pid not in cache else cache[pid]
    if ch not in c:
        if c and name.startswith(('NEG','COLL','COIL')): ch=sorted(c)[0]
        else: fail[name]+=1; continue
    rows=c[ch]
    if isinstance(U,tuple):
        _,w,s,off=U; rr=rows[off:]; units=[rr[i:i+w] for i in range(0,len(rr)-w+1,s)]
    else:
        units=[[r for r in rows if a<=r[0]<=b] for a,b in U]; units=[u for u in units if len(u)>=4]
    if len(units)<2: fail[name]+=1; continue
    X=[np.array([r[2] for r in u]) for u in units]; S=[[r[1] for r in u] for u in units]
    cons=[];alls=[]
    pairs=list(itertools.combinations(range(len(units)),2))
    rng=random.Random(hash((pid,ch))&0xffff); 
    consec=[(i,i+1) for i in range(len(units)-1)]
    other=[p for p in pairs if p[1]-p[0]>1]; rng.shuffle(other)
    for (i,j) in consec[:12]+other[:12]:
        if len(X[i])>180 or len(X[j])>180: continue
        z=lib.align(X[i],X[j],S[i],S[j])
        if z: (cons if j==i+1 else alls).append(z)
    if not cons: fail[name]+=1; continue
    res[name].append(dict(pid=pid,ch=ch,nu=len(units),lens=[len(u) for u in units],cons=cons,oth=alls))
    print(name,pid,ch,len(units),round(st.median(z['core_rms'] for z in cons if z['core_n']>0) if any(z['core_n']>0 for z in cons) else -1,2),round(st.median(z['idn'] for z in cons),2),flush=True)
json.dump({'res':res,'fail':fail},open(OUT,'w'))
print("fail",fail)
