"""Terminal even certificate in the projected representer basis."""
import sys,json,math,flint
from pathlib import Path
from flint import arb as A, arb_mat as Mat, ctx
ctx.prec=1536
def require(ok,msg):
    if not ok: raise ValueError(msg)
def exact(x):
    n,d=float(x).as_integer_ratio()
    return A(n)/d
out=Path(sys.argv[1])
lines=(out/'path.txt').read_text().splitlines()
job,node=map(int,lines[0].split())
require(lines[-4]==f'leaf {node}', 'terminal')
mu,lo,hi=[list(map(exact,json.loads(s))) for s in (out/'terminal.txt').read_text().replace(r'\n','\n').splitlines()]
y=[exact(max(0.,float(x))) for x in lines[-3].split()]
lam=list(map(exact,lines[-2].split()))
ct=list(map(int,lines[-1].split()))
require(list(map(len,[mu,lo,hi,y,lam,ct]))==[2,48,48,447,480,120],'shape')
require(all(x>0 for x in lam) and all(a<b for a,b in zip(lo,hi)),'domain')
ka,sm,ta=y[:240],y[337:385],y[385:445]
require(sum(ka)>0 and all(x>=0 for x in mu),'weights')
T=A(6859165979350063)/18014398509481984
require(T>=A(3807602)/10000000,'threshold')
print('Arb',flint.__version__,ctx.prec,'bits',job,T)
pi=A.pi()
s=[(pi*i/1920).sin() for i in range(3840)]
J=[[1/(480*x) for x in lam]]
for l in range(1,241):
    J.append([4*s[l]*s[(960+l*(2*c+1))%3840]/(pi*l*x) for c,x in enumerate(lam)])
M=list(map(sum,J))
Q=[[sum(row[468-12*i:480-12*i]) for i in range(40)] for row in J[:121]]
r=M[1:121]+Q[0]
def gram(i,j):
    if i>j: return gram(j,i)
    if j<120: return (M[j-i]+M[i+j+2])/2
    if i<120: return Q[i+1][j-120]
    return r[i] if i==j else A(0)
N=160
R=Mat([[gram(i,j)-r[i]*r[j]/M[0] for j in range(N)] for i in range(N)])
D=Mat(N,N)
g=Mat(N,1)
for l in range(1,241):
    c=(s[4*l]*480/(pi*l))**2*sum(x*s[(960+8*l*j)%3840] for j,x in enumerate(ka))
    tail=2*c*(A(l)/(480-l))**2 if l<=120 else 2*c
    require(mu[l%2]>=tail, f'tail {l}')
    if l<=120: D[l-1,l-1]=mu[l%2]-2*c
k=sum(x*((A(240-j)/480 if j else A(719)/1440)-T) for j,x in enumerate(ka))-sum(lam)/1920-sum(mu)/8
idx=[1,0]+list(range(2,48))
for i,u in enumerate(idx):
    D[u,u]+=4*sm[i]
    g[u,0]-=2*sm[i]*(lo[i]+hi[i])
    k+=sm[i]*lo[i]*hi[i]
def side(t):
    require(0<=t<176,'side')
    if t>=96: return 120+(t-96)%40,A(80 if t<136 else -80),A(1)
    i=t%48
    a=A(1 if t<48 else -1)/((hi[i]-lo[i])/2)
    return idx[i],2*a,1-a*(hi[i]+lo[i])/2
for h,v in enumerate(ta):
    i,a,x=side(ct[2*h])
    j,b,z=side(ct[2*h+1])
    tau=v*9/10000
    D[i,j]-=tau*a*b/2
    D[j,i]-=tau*a*b/2
    g[i,0]-=tau*a*z
    g[j,0]-=tau*b*x
    k-=tau*x*z
# The 40 projected indicators sum to zero. Drop the last representer.
n=N-1
H=R+R*D*R
B=R*g
H=Mat([[H[i,j] for j in range(n)] for i in range(n)])
B=Mat([[B[i,0]] for i in range(n)])
# Construct a point preconditioner only. Never use its pivots as evidence.
P=[[H[i,j].mid() for j in range(n)] for i in range(n)]
W=[[A(int(i==j)) for j in range(n)] for i in range(n)]
for t in range(n):
    require(P[t][t]>0,f'pivot {t}')
    for i in range(t+1,n):
        m=(P[i][t]/P[t][t]).mid()
        for j in range(t+1,i+1): P[i][j]=(P[i][j]-m*P[j][t]).mid()
        for j in range(t+1): W[i][j]=(W[i][j]-m*W[t][j]).mid()
W=Mat(W)
C=W*H*W.transpose()
b=W*B
lower=k
for i in range(n):
    delta=C[i,i]-sum(abs(C[i,j]) for j in range(n) if j!=i)
    require(delta>0,f'row {i}')
    lower-=b[i,0]**2/(4*delta)
margin=lower/sum(ka)
print('EVEN normalized bound expression',margin)
require(margin.is_finite() and margin>0,'even inconclusive')
print('PASS even',job)
