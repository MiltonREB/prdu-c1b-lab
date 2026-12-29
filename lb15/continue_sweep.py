"""Resume the public, scoped LB15-B checker. Only pinned public data is used.
BalAlperen search tree, Ercan reduction, Sonny interval checker (Zenodo 25755976).
"""
from pathlib import Path
import hashlib,sys,math,json,struct,csv,re
from scope import plan,check,prepare,report
from sweep import groups
control='0.3807603'
goal='0.3807610'
pinned='9bebb16f2e8712e2d1d1c4021393d20ad48d15dcc55681b621204801acad8628'
done={0,6,10}
def mapping(parts):
    check(hashlib.sha256(json.dumps(parts).encode()).hexdigest()==pinned,'base partitions')
    # Each intact prior shard is reused once. Replace all of an interrupted shard.
    out=[(control,parts[3][j*len(parts[3])//3:(j+1)*len(parts[3])//3]) for j in range(3)]
    weights={1:23,2:35,3:50,4:37,5:27,7:31,8:26,9:18,11:19}
    seq=[(i,w*100000//len(parts[k])) for k,w in weights.items() for i in parts[k]]
    pieces=[[] for _ in range(13)];total=sum(w for i,w in seq);current=0
    for i,w in seq:
        pieces[(13*current)//total].append(i);current+=w
    out.extend((goal,ids) for ids in pieces)
    for t in (control,goal):
        ids=[i for tt,subset in out if tt==t for i in subset]
        ids+=sum([part for k,part in enumerate(parts) if (t==control and k!=3) or (t==goal and k in done)],[])
        check(len(ids)==len(set(ids))==19980,'duplicate or missing IDs')
    return out
def start(k):
    parts=groups(*plan())
    t,ids=mapping(parts)[k]
    prepare(set(ids))
    src=Path('scope.rs').read_text()
    src=src.replace('l_imps+=1;', 'l_imps+=1;println!("STEP {} {}",id,cur_ord);')
    a=src.index('println!("LEAF ')
    b=src.index('let mut file=std::fs::File::create(format!("results/{}.box"')
    c=src.index('let dl_cnt=done_leaves',b)
    src=src[:a]+'if res.is_none(){'+src[b:c]+'}\n       '+src[a:b]+src[c:]
    Path('scope.rs').write_text(src)
    Path('results/target').write_text(t)
def join():
    base=Path('prior');data=Path('new')
    parts=json.loads((base/'LB15-shard-0/plan.json').read_text())
    layout=mapping(parts);summary=[];all_rows=[]
    for t in (control,goal):
        used=set();steps=set();seen={};partial=[]
        def inspect(path,logname,expected):
            text=(path/logname).read_text()
            check(text.startswith(f'T = {math.nextafter(float(t),math.inf):.20f} '),'threshold')
            scope=json.loads((path/'scope.json').read_text())
            check(sorted(expected)==scope['ids'],'scope mismatch')
            hits=re.findall(r'^LEAF (\d+) (\S+) ([01]) (\S+)$',text,re.M)
            failures=0
            for sid,sv,sp,_ in hits:
                i=int(sid);v=float(sv)
                check(i not in seen and i in expected and math.isfinite(v),'invalid row')
                seen[i]=(v,int(sp))
                if v<=0:failures+=1
                all_rows.append([t,i,path.name,int(sp),int(v>0),v if v>0 else ''])
            match=re.search(r'records 70133 visited (\d+) leaves (\d+).* open 0 bad 0 failed_leaves (\d+)',text)
            if not match:
                partial.append(path.name)
            else:
                check([scope['records'],len(expected),failures]==list(map(int,match.groups())) and len(hits)==len(expected),'unexpected node counts')
            used.update(re.findall(r'^USED (\d+) (\d+)$',text,re.M))
            steps.update(re.findall(r'^STEP (\d+) (\d+)$',text,re.M))
        for k,ids in enumerate(parts):
            if (t==control and k!=3) or (t==goal and k in done):
                inspect(base/f'LB15-shard-{k}',t+'.log',set(ids))
        for k,(tt,ids) in enumerate(layout):
            if tt==t:
                path=data/f'LB15-C-{k}'
                check((path/'target').read_text()==t,'label')
                inspect(path,'run.log',set(ids))
        failed=sorted(i for i,r in seen.items() if r[0]<=0)
        missing=sorted(set(sum(parts,[]))-seen.keys())
        low=min(((v,i) for i,(v,p) in seen.items() if v>0),default=None)
        complete=not missing and not partial
        obj=dict(target=t,observed=len(seen),passed=len(seen)-len(failed),failed=len(failed),missing=len(missing),partial_shards=partial,complete=complete,smallest_pass=low,leaf_patches=sum(r[1] for r in seen.values()),imp_patches=len(used),improvements=len(steps))
        if t==control:
            obj['matched_control']=bool(complete and not failed and low and low[0]>=2e-9 and low[1]==24145 and obj['leaf_patches']==1200 and len(steps)==28431 and len(used)==237)
        summary.append(obj)
        Path(t+'.pending.json').write_text(json.dumps(dict(failed=failed,missing=missing)))
    with open('audit.csv','w') as f:
        w=csv.writer(f);w.writerow(['threshold','id','source','patched','passed','margin_if_passed']);w.writerows(sorted(all_rows))
    Path('summary.json').write_text(json.dumps(summary,indent=2))
    print('UNMODIFIED PUBLIC PATCH ONLY',summary)
    check(summary[0]['matched_control'],'control incomplete or mismatch')
    check(summary[1]['complete'],'experiment incomplete')
if __name__=='__main__':
    if sys.argv[1]=='join':join()
    elif sys.argv[1]=='check':report(Path('results/target').read_text())
    else:start(int(sys.argv[1]))
