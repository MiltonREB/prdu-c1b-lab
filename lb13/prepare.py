"""Export split instructions and admissible multiplier candidates only."""
import hashlib, json, sys
from pathlib import Path
import numpy as np

root=Path.cwd()
src=Path(sys.argv[1]).resolve()
job=int(sys.argv[2])
end={28499:24542,38463:34911}[job]
out=Path(sys.argv[3]).resolve()
out.mkdir(exist_ok=True)
sys.path.insert(0,str(root/'evidence/LB04'))
import refined_replay as r
need=r.require

def check(path,expected):
    need(hashlib.sha256(path.read_bytes()).hexdigest()==expected,str(path))

check(src/'SHA256SUMS','58ab5a7011ee04148a077e5696e0f05979f0402b53d41069fe065897a07b93b2')
for line in (src/'SHA256SUMS').read_text().splitlines():
    sha,name=line.split()
    check(src/name,sha)
check(root/'priorN/checks.ndjson','65a859689b91ed29c83002851af6b47b475cc38f996ba249d5f82b8e0b7c571b')
qs=[v for v in map(json.loads,(root/'priorN/checks.ndjson').read_text().splitlines()) if v['job']==job]
need(len(qs)==1 and qs[0]['node']==end and len(qs[0]['choice'])==1,'terminal')
old,digest=r.load_patches(root/'lb03/multipliers.b64')
need(digest=='9f882fbcfae1edd5e269f5c7756566e65df8f7038759eb6e5b7b2a717aabbd06','multipliers')
tree,jobs=r.load_tree(src,use_ldl=False,fast_gram=False)
need(jobs[job][:2]==('leaf',end) and end not in {int(x['id']) for x in tree['big']},'box')
parent={}
for row in tree['spl']:
    for side in 'ab':
        child=int(row[side])
        need(child not in parent,'duplicate child')
        parent[child]=(int(row['id']),int(row['j']),float(row['cut']),side)
path=[end]
while path[-1]:
    path.append(parent[path[-1]][0])
    need(len(path)<=500,'path length')
path.reverse()
steps={n:[] for n in path}
for j,(kind,node,data) in enumerate(jobs):
    if node in steps and kind=='imp':
        steps[node].append((j,data))
with (out/'path.txt').open('w') as f:
    def emit(*args): print(*args,file=f)
    def floats(a):
        need(np.isfinite(a).all(),'finite')
        emit(*map(float,a))
    def candidate(y,ct,opt):
        # Only lambda is taken from prep. No numerical verdict or incoming B is used.
        lam=r.vt.v.prep(y,opt)[1]
        vec=np.array(y,copy=True)
        if isinstance(opt,dict): vec[:]=opt['y']
        elif isinstance(opt,list): need(len(opt)==3 and opt[1]==0,'unexpected multiplier')
        ind=r.product_indices(opt,ct)
        need(vec.shape==(447,) and lam.shape==(480,) and ind.shape==(60,2),'shape')
        floats(vec)
        floats(lam)
        emit(*map(int,ind.ravel()))
    emit(job,end)
    for n in path:
        if n:
            par,k,cut,side=parent[n]
            emit('split',par,n,k,cut,side)
        for j,(_,_,_,ct,y,goal) in steps[n]:
            opts=old[j]+r.IMP_SHIFTS+[1e-5,2e-5,5e-5,1e-4]
            emit('imp',n,j,len(old[j]),len(opts))
            floats(goal)
            for opt in opts: candidate(y,ct,opt)
    _,_,_,ct,y=jobs[job][2]
    emit('leaf',end)
    candidate(y,ct,qs[0]['choice'][0])
# Preserve BalAlperen's interval kernels. Replace only lambda generation and the driver.
code=(src/'verify/main.rs').read_text().split('fn leaf(')[0]
need(code.count('fn prep(')==1,'Rust source')
start=code.index('fn prep(')
stop=code.index(' let g:Vec<I>=lam',start)
code=code[:start]+"""fn prep(t:&Tab,y:&[f64],lam:&[f64])->Pre{
 let ka:Vec<f64>=y[..M].iter().map(|v|v.max(0.)).collect();
"""+code[stop:]
(out/'interval.rs').write_text(code+(root/'lb13/path.rs').read_text())
print('EXPORTED',job,len(path),sum(map(len,steps.values())),flush=True)
