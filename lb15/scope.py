"""Instrument Sonny's MIT Rust checker for selected root-to-leaf paths.
Upstream certificate: https://doi.org/10.5281/zenodo.25755976
Continuous reduction: Ercan. Tree: BalAlperen. Only a scoped replay.
"""
from pathlib import Path
import sys,hashlib,csv,struct,json,re
from collections import Counter
def check(v,what):
    if not v: raise ValueError(what)
def digest(p,s):
    check(hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()==s,str(p))
def plan():
    digest('full.bin','55ccd0ee905819f3c40609bc25651cc62b0972a2386fd603093c33f0f5d48530')
    digest('lower/patch_v2.bin','8a1b1d46c42da0b881953a1cd13bfae7617968ebe6da7460df817e7a065d99ee')
    digest('lower/dyn_verify_v2.rs','9e2a7a70c90b7438bb860dba133b7e4b33c947d79be8fe3e167ace7883068104')
    parent={}; leaves=set(); counts=Counter()
    with open('full.bin','rb') as f:
        assert struct.unpack('<QQ',f.read(16))==(70133,60)
        for _ in range(70133):
            i,k=struct.unpack('<QQ',f.read(16));counts[i]+=1
            if k==2:
                j,a,b,v=struct.unpack('<QQQd',f.read(32))
                for c in a,b:
                    check(c not in parent and c!=0,'parent');parent[c]=i
            else:
                if k==1: leaves.add(i)
                f.seek({0:688*8,1:567*8,3:217*8}[k],1)
        check(f.tell()==Path('full.bin').stat().st_size,'layout')
    check(len(leaves)==19980 and len(parent)==39958,'tree')
    return parent,leaves,counts
def prepare(ids):
    parent,leaves,counts=plan()
    check(ids and ids<=leaves,'unknown leaf')
    keep={0}
    for i in ids:
        while i not in keep:
            keep.add(i);i=parent[i]
    print('SCOPE',len(ids),'leaves',len(keep),'nodes')
    Path('keep').write_text(' '.join(map(str,sorted(keep))))
    Path('results/scope.json').write_text(json.dumps(dict(ids=sorted(ids),records=sum(counts[i] for i in keep))))
    generate()
def generate():
    src=Path('lower/dyn_verify_v2.rs').read_text()
    def replace(old,new):
        nonlocal src
        check(src.count(old)==1,old)
        src=src.replace(old,new)
    replace('let m=Arc::new(m);','''let m=Arc::new(m);
 let keep=Arc::new(std::fs::read_to_string("keep").unwrap().split_whitespace()
  .map(|v|v.parse::<u64>().unwrap()).collect::<std::collections::HashSet<u64>>());''')
    replace('let queue=Arc::clone(&queue);','let keep=Arc::clone(&keep);let queue=Arc::clone(&queue);')
    replace('for pt in push_tasks{g.0.push_back(pt);}', 'for pt in push_tasks{if keep.contains(&pt.id){g.0.push_back(pt);}}')
    replace('let dl_cnt=done_leaves', '''println!("LEAF {} {:.17e} {} {:.3}",id,res.unwrap_or(-1.),l_lp,t0.elapsed().as_secs_f64());
       let mut file=std::fs::File::create(format!("results/{}.box",id)).unwrap();
       for v in l.iter().chain(u_.iter()).chain(b.iter()){file.write_all(&v.to_le_bytes()).unwrap();}
       let dl_cnt=done_leaves''')
    replace('l_ip+=1;', 'l_ip+=1;println!("USED {} {}",id,cur_ord);')
    replace('"ALL PROVEN"', '"SCOPE ONLY"')
    replace('"INCOMPLETE"', '"SCOPE ONLY"')
    Path('scope.rs').write_text(src)
def report(target):
    log=Path('results/run.log').read_text()
    scope=json.loads(Path('results/scope.json').read_text())
    stat=re.search(r'records 70133 visited (\d+) leaves (\d+).* open 0 bad 0 failed_leaves (\d+)',log)
    rows=[l.split() for l in log.splitlines() if l.startswith('LEAF ')]
    check(sorted(int(r[1]) for r in rows)==scope['ids'],'coverage')
    fail=sorted(int(r[1]) for r in rows if not float(r[2])>0)
    check(stat and list(map(int,stat.groups()))==[scope['records'],len(rows),len(fail)],'counts')
    result=dict(target=target,scope='paths_only',tested=len(rows),passed=len(rows)-len(fail),open_ids=fail)
    print('PATHS ONLY',json.dumps(result))
    Path('results/summary.json').write_text(json.dumps(result))
    if target=='0.3807603': check(not fail,'control failed')
if __name__=='__main__':
    if sys.argv[1]=='prepare':
        ids={int(r['nodo']) for r in csv.DictReader(open('lb15/pilot.csv'))}
        check(len(ids)==48,'pilot')
        prepare(ids)
    else: report(sys.argv[1])
