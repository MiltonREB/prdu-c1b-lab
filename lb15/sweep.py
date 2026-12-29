"""Sharded replay of a public interval certificate. No search engine or private data.
Cite Ercan (reduction), BalAlperen (tree), Sonny (checker and patches, Zenodo 25755976).
Always regenerate the certified B vector along each path from the root.
"""
import sys, json, hashlib, csv, re, math
from pathlib import Path
from collections import Counter
from scope import prepare, report, plan, check, digest

N=12
thresholds=('0.3807603','0.3807610')
def groups(par,leaves,counts):
    child={}
    for c,p in par.items():child.setdefault(p,[]).append(c)
    todo=[0];items=[];acc=0;seen=set()
    while todo:
        i=todo.pop()
        check(i not in seen,'tree cycle')
        seen.add(i)
        acc+=10*(counts[i]-1)
        if i in leaves:
            check(i not in child,'terminal split')
            items.append((i,acc+3));acc=0
        else:
            check(len(child[i])==2,'binary split')
            todo.extend(child[i])
    check(seen==set(counts) and len(items)==19980,'coverage')
    total=sum(c for i,c in items);parts=[[] for _ in range(N)];t=0
    for i,c in items:
        parts[t*N//total].append(i);t+=c
    return parts
def start(shard):
    parts=groups(*plan())
    prepare(set(parts[shard]))
    Path('results/plan.json').write_text(json.dumps(parts))
    src=Path('scope.rs').read_text()
    a=src.index('let mut file=std::fs::File::create(format!("results/{}.box"')
    b=src.index('let dl_cnt=done_leaves',a)
    src=src[:a]+src[b:]
    src=src.replace('l_imps+=1;', 'l_imps+=1;println!("STEP {} {}",id,cur_ord);')
    Path('scope.rs').write_text(src)
def aggregate(root):
    paths=sorted(root.glob('LB15-shard-*'))
    check(len(paths)==N,'missing shard')
    forms={};summaries=[];lines=[]
    for threshold in thresholds:
        data={};used=set();steps=set();mins=[];passed=0;valid=True;seen=set()
        for num in range(N):
            path=root/f'LB15-shard-{num}'
            raw=(path/'plan.json').read_bytes()
            if not forms: forms=json.loads(raw)
            check(json.loads(raw)==forms and len(forms)==N,'plan differs')
            ids=sorted(forms[num])
            check(not (set(ids)&seen),'overlap')
            seen.update(ids)
            scope=json.loads((path/'scope.json').read_text())
            check(scope['ids']==ids,'wrong shard')
            log=path/(threshold+'.log')
            if not log.exists():
                valid=False;continue
            txt=log.read_text()
            if not txt.startswith(f'T = {math.nextafter(float(threshold),math.inf):.20f} '):
                valid=False;continue
            matches=re.findall(r'^LEAF (\d+) (\S+) ([01]) (\S+)$',txt,re.M)
            stat=re.search(r'records 70133 visited (\d+) leaves (\d+).* open 0 bad 0 failed_leaves (\d+)',txt)
            ok=stat and sorted(int(m[0]) for m in matches)==ids and int(stat[1])==scope['records'] and int(stat[2])==len(ids)
            failures=0
            for id_,v,patched,seconds in matches:
                i=int(id_);x=float(v)
                check(i in ids and i not in data and math.isfinite(x),'invalid row')
                data[i]=(x,int(patched))
                if x>0: mins.append((x,i));passed+=1
                else:failures+=1
                lines.append((threshold,num,i,int(patched),int(x>0),v if x>0 else '',seconds))
            if not ok or int(stat[3])!=failures or not (path/(threshold+'.ok')).exists():valid=False
            for tag,c in [('USED',used),('STEP',steps)]:
                c.update(re.findall('^'+tag+r' (\d+) (\d+)$',txt,re.M))
        check(len(seen)==19980,'bad total')
        fail=sorted(i for i,(x,p) in data.items() if x<=0)
        complete=valid and len(data)==19980
        n_patch=sum(p for x,p in data.values())
        if threshold==thresholds[0]:
            valid=complete and not fail and n_patch==1200 and len(used)==237 and len(steps)==28431 and min(mins)[1]==24145 and min(mins)[0]>=2e-9
        summaries.append(dict(target=threshold,observed=len(data),passed=passed,failed=len(fail),missing=19980-len(data),complete=complete,
            matched_control=bool(valid) if threshold==thresholds[0] else None,smallest_pass=min(mins) if mins else None,
            leaf_patches=n_patch,imp_patches=len(used),improvements=len(steps)))
        Path(threshold+'.pending.json').write_text(json.dumps(dict(failed=fail,absent=sorted(seen-set(data)))))
    with open('audit.csv','w') as f:
        w=csv.writer(f);w.writerow(['threshold','shard','id','patched','passed','margin_if_passed','wall_seconds_since_start'])
        w.writerows(sorted(lines))
    Path('summary.json').write_text(json.dumps(summaries,indent=2))
    print('SHARDED REPLAY ONLY',summaries)
    check(summaries[0]['matched_control'],'control incomplete or different')
    check(summaries[1]['complete'],'experimental coverage incomplete')
if __name__=='__main__':
    if sys.argv[1]=='join':aggregate(Path('all'))
    else:start(int(sys.argv[1]))
