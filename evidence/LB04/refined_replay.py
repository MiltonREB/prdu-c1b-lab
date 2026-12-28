"""Replay fixed C1b multiplier and box-tightening certificates."""
import argparse
import base64
from collections import Counter, defaultdict
from fractions import Fraction
import hashlib
import importlib
import json
import math
import os
from pathlib import Path
from multiprocessing import Pool
import sys
import zlib
from math import fsum

import numpy as np

EXPECTED = {"imp": 27559, "leaf": 19980}
RECORDS = {"imp": 29733, "leaf": 19980, "spl": 19979, "big": 441}
ORDER_SHA256 = "bcdbc2bc71f0dbb904387770aa1ffc42fe451590f9327661ff8b35599a5fbc14"
INPUT_SHA256 = "59758d53db57d5336f4e7396e955e30ccdcc74fff292538107478e08588f2e79"
LEAF_SHIFTS = [0., 5e-7, 1e-6, 2e-6, 4e-6, 6e-6, 1.5e-5, 4e-5, -1e-6, -2e-6, -4e-6]
IMP_SHIFTS = [1e-5, 2e-5, 5e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def finite_vector(data, shape, label):
    value = np.asarray(data,dtype=np.float64)
    require(value.shape == shape and np.isfinite(value).all(),f"Invalid {label}")
    return value


def prepare(original, moment_integrals=None):
    def prep(y, option=0.):
        if isinstance(option,dict):
            vec = finite_vector(option.get("y",y), y.shape, "multiplier vector")
            shift = float(option.get("dl",0.))*1e-6
            delta = finite_vector(option.get("delta",np.zeros(480)),(480,),"weight adjustment")
        elif isinstance(option,list):
            shift,mu,packed = option[:3]
            require(len(option) in (3,4,5),"Invalid multiplier choice")
            vec = y.copy()
            vec[-2:] += float(mu)*1e-6
            if len(option)==5:
                vec[337:385] = finite_vector(option[4],(48,),"barrier multipliers")
            if packed:
                raw = zlib.decompress(base64.b64decode(packed,validate=True))
                require(len(raw)==960,"Invalid compressed weight adjustment")
                delta = np.frombuffer(raw,dtype="<i2").astype(float)*1e-7
            elif len(option)>=4:
                delta = finite_vector(option[3],(480,),"weight adjustment")
            else:
                delta = None
            shift = float(shift)*1e-6
        else:
            vec=y
            shift=float(option)
            delta=None
        require(math.isfinite(shift) and np.isfinite(vec).all(),"Nonfinite multiplier choice")
        P=original(vec,shift)
        if delta is None:
            return P
        ka,lam,sm,ta,ks,mu,d,*_ = P
        lam=np.maximum(lam+delta,vt.v.FL)
        require(np.isfinite(lam).all() and (lam>0.).all(),"Invalid positive weight")
        g=1./lam
        if moment_integrals is None:
            M=np.array([fsum(g*vt.v.J[k]) for k in range(241)])
            error=4*vt.v.u*M[0]
        else:
            M,error=moment_integrals(vt.v,g)
        return ka,lam,sm,ta,ks,mu,d,g,M,error
    return prep


def product_indices(option, original):
    if not isinstance(option,dict) or "ct" not in option:
        return original
    indices=np.asarray(option["ct"])
    require(indices.shape==original.shape and indices.dtype.kind in "iu","Invalid product indices")
    require((indices>=0).all() and (indices<176).all(),"Product index outside the fixed basis")
    return indices.astype(np.intp,copy=False)


def odd_matrices(B,P,G,EG):
    """Same enclosure as upstream oddmat, with its B-independent Gram reused."""
    v=vt.v
    D=np.r_[P[6],np.bincount(v.fo,P[0],v.half)*(1-200*v.u)/B*(1-2*v.u)]
    D=np.where(np.abs(D)<1e-12,-1e-12,D)
    sn=np.sign(D)
    q=np.sqrt(np.abs(D))
    H=np.diag(sn)+q[:,None]*G*q
    EH=q[:,None]*(EG+8*v.u*np.abs(G))*q+2*v.u*np.abs(H)
    return q,sn,H,EH


def tighten(lo,up,B,ct,y,T,choices,goal,iterations=80,exclusions=None):
    """Return a proven componentwise upper bound after the proposed steps."""
    v=vt.v
    used=[]
    for option in choices:
        if (B<=goal).all():
            break
        P=v.prep(y,option)
        target_ct=product_indices(option,ct)
        val,_=v.evenval(lo,up,target_ct,P,T)
        if not math.isfinite(val):
            continue
        gp=max(0.,-val)
        G,EG,*_=v.oddmat(B,P)
        start=B
        for _ in range(iterations):
            q,sn,H,EH=odd_matrices(B,P,G,EG)
            ok,mn=v.eigcheck(H,EH,sn)
            if not ok:
                break
            if val>0. and exclusions is not None:
                exclusions.append(float(val/P[4]))
                return B,used
            X=q[:,None]*G[:,v.nh:]
            EX=q[:,None]*EG[:,v.nh:]+4*v.u*np.abs(X)
            Y=np.linalg.solve(H,X)
            R=np.abs(X-H@Y)+(EH+v.g_(len(H)+3)*np.abs(H))@np.abs(Y)+EX+2*v.u*np.abs(X)
            dg=np.diag(G)[v.nh:]
            s=(X*Y).sum(0)
            e=v.g_(len(H)+3)*(np.abs(X)*np.abs(Y)).sum(0)+(EX*np.abs(Y)).sum(0)
            e+=(R*np.abs(Y)).sum(0)*1.01+(R*R).sum(0)/mn*1.01+np.diag(EG)[v.nh:]+4*v.u*dg
            W=np.maximum(dg-s+e,0.)
            r=np.minimum(B,np.sqrt(gp*W)*(1+8*v.u))
            N=np.minimum(r,((r[:,None]+v.sqd)*(1+4*v.u)).min(0))
            N=np.maximum(N,np.minimum(B,1e-30))
            change=(B-N).max()
            B=N
            if (B<=goal).all() or change<=1e-7*B.max():
                break
        if (B<start).any():
            used.append(option)
    require(np.isfinite(B).all() and (B>=0.).all(),"Invalid proven odd bounds")
    return B,used


def check_leaf(lo,up,B,ct,y,T,choice,depth=0):
    require(depth<=24,"Excessive subdivision depth")
    if isinstance(choice,dict) and "split" in choice:
        dimension,cut=choice["split"]
        require(isinstance(dimension,int) and 0<=dimension<48,"Invalid split coordinate")
        require(lo[dimension]<cut<up[dimension],"Split outside parent box")
        left_up=up.copy()
        left_up[dimension]=cut
        right_lo=lo.copy()
        right_lo[dimension]=cut
        left=check_leaf(lo,left_up,B,ct,y,T,choice["left"],depth+1)
        right=check_leaf(right_lo,up,B,ct,y,T,choice["right"],depth+1)
        return min(left,right) if left is not None and right is not None else None
    if isinstance(choice,dict) and ("factor" in choice or "bound" in choice):
        if "bound" in choice:
            local=finite_vector(choice["bound"],B.shape,"local odd bounds")
            # An inherited bound may already be stronger on some cells.
            require((local>0.).all(),"Nonpositive local odd bounds")
            local=np.minimum(B,local)
        else:
            factor=float(choice["factor"])
            require(0.<factor<=1.,"Invalid local tightening factor")
            local=B*factor
        excluded=[]
        actual,_=tighten(lo,up,B,ct,y,T,list(choice["before"])*4,local,exclusions=excluded)
        if excluded:
            return excluded[0]
        if not (actual<=local).all():
            return None
        B=np.maximum(local,np.minimum(B,1e-6*B))
        choice=choice["after"]
    options=list(choice)+LEAF_SHIFTS
    for option in options:
        P=vt.v.prep(y,option)
        require(P[4]>0. and (P[1]>0.).all(),"Invalid proof normalization")
        value,_=vt.v.evenval(lo,up,product_indices(option,ct),P,T)
        if not math.isfinite(value) or value<=0.:
            continue
        *_,sn,H,EH=vt.v.oddmat(B,P)
        if vt.v.eigcheck(H,EH,sn)[0]:
            return value/P[4]
    return None


def threshold(text):
    T=float(np.nextafter(float(text),np.inf))
    require(math.isfinite(T) and Fraction(T)>Fraction(text),"Non-strict target")
    return T


def load_tree(source,use_ldl=False,fast_gram=False):
    global vt
    source=Path(source).resolve()
    os.chdir(source/"verify")
    sys.path.insert(0,str(source/"verify"))
    vt=importlib.import_module("ver1t")
    if fast_gram:
        from bounded_gram import cosine_moments, make_base_prep, make_oddmat
        vt.v.prep=prepare(make_base_prep(vt.v),cosine_moments)
        vt.v.oddmat=make_oddmat(vt.v)
    else:
        vt.v.prep=prepare(vt.v.prep)
    if use_ldl:
        from bounded_ldl import with_fallback
        vt.v.eigcheck=with_fallback(vt.v.eigcheck)
    E=vt.load(str(source/"tree"))
    require({k:len(rows) for k,rows in E.items()}==RECORDS,"Unexpected tree records")
    for records in E.values():
        for record in records:
            require(all(np.isfinite(x).all() for x in record.values()),"Nonfinite tree records")
    jobs,opened,bad=vt.cover(E,*vt.root())
    require(not opened and not bad,"Uncovered or inconsistent tree")
    require(Counter(j[0] for j in jobs)==EXPECTED,"Unexpected job counts")
    h=hashlib.sha256()
    order=hashlib.sha256()
    for i,(kind,node,arrays) in enumerate(jobs):
        order.update(f"{i}:{kind}:{node}\n".encode())
        h.update(f"{kind}:{node}:".encode())
        for arr in arrays:
            a=np.ascontiguousarray(arr)
            h.update(f"{a.dtype.str}:{a.shape}:".encode())
            h.update(a.tobytes())
    require(order.hexdigest()==ORDER_SHA256 and h.hexdigest()==INPUT_SHA256,"Unexpected ordered tree")
    return E,jobs


def rebuild(E,jobs,patches):
    """Propagate explicit certified odd bounds down the pinned split tree."""
    by_node=defaultdict(list)
    for i,(kind,node,arrays) in enumerate(jobs):
        by_node[node].append(i)
    splits={int(r["id"]):r for r in E["spl"]}
    larger={int(r["id"]) for r in E["big"]}
    stack=[(0,vt.root()[2])]
    changed=[None]*len(jobs)
    visited=set()
    while stack:
        node,B=stack.pop()
        require(node not in visited,"Repeated tree node")
        visited.add(node)
        for j in by_node[node]:
            kind,n,arrays=jobs[j]
            lo,up,original,ct,y,*extra=arrays
            if kind=="imp":
                desired=extra[0]
                option=patches.get(j,[])
                if isinstance(option,dict) and "limit" in option:
                    new=finite_vector(option["limit"],B.shape,"odd target")
                    require((new>=0.).all() and (new>=np.minimum(B,desired)).all(),"Invalid relaxed odd target")
                    desired=np.minimum(B,new)
                else:
                    desired=np.minimum(B,desired)
                changed[j]=(kind,n,(lo,up,B,ct,y,desired))
                B=desired
            else:
                largeB=np.maximum(B,original) if node in larger else B
                changed[j]=(kind,n,(lo,up,largeB,ct,y))
        if node in splits:
            row=splits[node]
            stack.append((int(row["a"]),B))
            stack.append((int(row["b"]),B))
    require(len(visited)==RECORDS["leaf"]+RECORDS["spl"] and all(j is not None for j in changed),"Incomplete adjusted coverage")
    return changed


def load_patches(path):
    raw=Path(path).read_bytes()
    pairs=json.loads(zlib.decompress(base64.b64decode(raw)))
    patches=dict(pairs)
    require(len(patches)==len(pairs) and all(isinstance(i,int) and 0<=i<sum(EXPECTED.values()) for i in patches),"Invalid certificate job identifiers")
    return patches,hashlib.sha256(raw).hexdigest()


def check_job(j):
    kind,node,arrays=JOBS[j]
    try:
        choice=PATCHES.get(j,[])
        if kind=="leaf":
            val=check_leaf(*arrays,T,choice)
        else:
            lo,up,B,ct,y,goal=arrays
            options=choice["choices"] if isinstance(choice,dict) else choice
            actual,_=tighten(lo,up,B,ct,y,T,list(options)*3+IMP_SHIFTS,goal)
            val=0. if (actual<=goal).all() else None
        return [j,kind,node,val]
    except Exception as exc:
        return [j,kind,node,None,f"{type(exc).__name__}: {exc}"]


def run(args):
    global JOBS,PATCHES,T
    out=Path(args.out).resolve()
    out.mkdir(parents=True,exist_ok=True)
    target=args.target
    T=threshold(target)
    PATCHES,sha=load_patches(Path(args.data).resolve())
    E,original=load_tree(args.source,args.ldl,args.fast_gram)
    JOBS=rebuild(E,original,PATCHES)
    planned=list(range(args.shard,len(JOBS),args.shards))
    if args.selected:
        planned=[j for j in planned if j in args.selected]
    meta={"candidate_sha256":sha,"target":target,"shard":args.shard,"shards":args.shards,
          "expected_ids":planned,"order_sha256":ORDER_SHA256,"input_sha256":INPUT_SHA256}
    (out/"meta.json").write_text(json.dumps(meta,separators=(",",":"))+"\n")
    failed=0
    with (out/"results.ndjson").open("w",buffering=1) as file,Pool(args.workers) as pool:
        for n,result in enumerate(pool.imap_unordered(check_job,planned,chunksize=1),1):
            file.write(json.dumps(result,allow_nan=False,separators=(",",":"))+"\n")
            if result[3] is None:
                failed+=1
                print("FAILED",result,flush=True)
            if n%100==0:
                print("checked",n,"of",len(planned),"failed",failed,flush=True)
    print("checked",len(planned),"failed",failed,flush=True)
    return failed


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("source")
    p.add_argument("data")
    p.add_argument("target")
    p.add_argument("out")
    p.add_argument("--ldl",action="store_true")
    p.add_argument("--fast-gram",action="store_true")
    p.add_argument("--shards",type=int,default=1)
    p.add_argument("--shard",type=int,default=0)
    p.add_argument("--workers",type=int,default=4)
    p.add_argument("--selected",type=int,nargs="+")
    args=p.parse_args()
    require(0<=args.shard<args.shards and args.workers>0,"Invalid replay partition")
    raise SystemExit(1 if run(args) else 0)
