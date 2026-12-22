import json, sys, math
j=json.load(open(sys.argv[1]))
a=j["heights_int"]; n=j["n"]; D=j["D"]
L=1<<(2*n-2).bit_length()
w=((n*D*D).bit_length()+7)//8
A=int.from_bytes(b"".join(x.to_bytes(w,"little") for x in reversed(a)),"little")
B=int.from_bytes(b"".join((D-x).to_bytes(w,"little") for x in a),"little")
raw=(A*B).to_bytes(w*(2*n-1),"little")
c=[int.from_bytes(raw[i:i+w],"little") for i in range(0,len(raw),w)]+[0]*(L-2*n+1)
primes=[998244353,1004535809,469762049,167772161]
assert math.prod(primes)>n*D*D
def ntt(v,p,inv=False):
    j=0
    for i in range(1,L):
        b=L>>1
        while j&b:
            j^=b; b>>=1
        j^=b
        if i<j: v[i],v[j]=v[j],v[i]
    m=2
    while m<=L:
        root=pow(3,(p-1)//m,p)
        if inv: root=pow(root,-1,p)
        assert pow(root,m,p)==1 and pow(root,m//2,p)!=1
        for i in range(0,L,m):
            t=1
            for k in range(i,i+m//2):
                x=v[k]; y=v[k+m//2]*t%p
                v[k]=(x+y)%p; v[k+m//2]=(x-y)%p
                t=t*root%p
        m*=2
    if inv:
        z=pow(L,-1,p)
        for i in range(L): v[i]=v[i]*z%p
for p in primes:
    assert (p-1)%L==0
    x=[v%p for v in reversed(a)]+[0]*(L-n)
    y=[(D-v)%p for v in a]+[0]*(L-n)
    ntt(x,p); ntt(y,p)
    x=[u*v%p for u,v in zip(x,y)]
    ntt(x,p,True)
    assert all(u==v%p for u,v in zip(x,c))
    print("PASS",p,L,flush=True)
print("PASS CRT uniqueness",math.prod(primes),flush=True)
