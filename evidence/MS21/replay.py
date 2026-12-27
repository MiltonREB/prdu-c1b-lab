#!/usr/bin/env python3
"""Verify the C1b witness and saved hashes."""
import sys, subprocess, tempfile, json, hashlib
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
from pathlib import Path
from math import prod
getcontext().prec=75
root=Path(__file__).resolve().parent
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def require(cond,where):
    if not cond:
        raise ValueError(where)
def decimal(q):
    return str(D(q.numerator)/D(q.denominator))
def ceil24(q):
    a,b=divmod(q.numerator*10**24,q.denominator)
    x=a+int(b!=0)
    return f'{x//10**24}.{x%10**24:024d}'
def run(cmd):
    return subprocess.run([str(x) for x in cmd],check=True,text=True,capture_output=True).stdout
def replay():
    require(sys.byteorder=='little','Requires little endian')
    for line in (root/'SHA256SUMS').read_text().splitlines():
        h,name=line.split('  ',1)
        p=(root/name).resolve()
        require(root in p.parents and sha(p)==h,name)
    print('SHA256 PASS')
    j=json.loads((root/'certificate.json').read_text())
    with tempfile.TemporaryDirectory() as tmp:
        tmp=Path(tmp)
        for name in ['profile','verify_ntt64']:
            run(['g++','-std=c++17','-O3',root/(name+'.cpp'),'-lgmpxx','-lgmp','-o',tmp/name])
        def profile(p):
            m,k,d,s=run([tmp/'profile',p,tmp/'check.prof']).split()
            require(s=='PASS' and int(d)==(p.stat().st_size//16)*(1<<127),'GMP')
            return int(m),int(k),int(d)
        p=root/'witness.bin'
        require(sha(p)==j['witness_sha256'] and p.stat().st_size==16*j['n'] and int(j['D'])==1<<64,'witness')
        m,k,d=profile(p)
        require((m,k,d)==(int(j['M']),j['lag'],int(j['denominator'])),'peak')
        ntt=run([tmp/'verify_ntt64',p,tmp/'check.prof'])
        print(ntt,end='')
        primes=[int(row.split()[1]) for row in ntt.splitlines() if row.startswith('PASS ')]
        require(len(set(primes))==6 and prod(primes)>j['n']*(1<<128) and 'zero discrepancies' in ntt,'NTT/CRT')
        # Python direct sum with a separate coefficient reader.
        raw=p.read_bytes()
        h=[int.from_bytes(raw[i:i+16],'little') for i in range(0,len(raw),16)]
        n=len(h)
        require(max(h)<=2**64 and 2*sum(h)==n*(1<<64),'range/mass')
        chk=(tmp/'check.prof').read_bytes()
        require(len(chk)==24*(2*n-1)==24*j['n_coefficients'],'length')
        for r in [k,-k,0,-1,1,123456,-123456,n-1,1-n]:
            direct=sum(h[i]*((1<<64)-h[i+r]) for i in range(max(0,-r),min(n,n-r)))
            off=24*(r+n-1)
            require(direct==int.from_bytes(chk[off:off+24],'little'),'direct check')
            if r==k:require(direct==m,'maximum')
        print('Python direct checks PASS')
        q=F(m,d)
        require(ceil24(q)==j['upper_24'],'integer ceiling')
        print('Upper bound (ceiling)',ceil24(q))
        print('CERTIFICATE PASS')
if __name__=='__main__':replay()
