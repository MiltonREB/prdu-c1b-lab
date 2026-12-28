"""Compressed Gram sums with bounds enlarged for the new summation order."""
import numpy as np


def cosine_moments(v, g):
    """Return the centers of the 241 integrals and a uniform error bound."""
    M=v.J@g
    # Each absolute cosine moment is bounded by the mass integral M[0].
    # This allowance exceeds both the 480-term dot product error and
    # the upstream errors in the table and reciprocal weights.
    return M,2e-12*M[0]+1e-180


def make_base_prep(v):
    def prep(y,shift=0.):
        y=np.asarray(y)
        ka=np.maximum(y[:240],0.)
        lam=np.maximum(v.I@(y[240:337]+shift),v.FL)
        sm=np.maximum(y[337:385],0.)
        ta=np.maximum(y[385:445],0.)
        ks=ka.sum()
        c=v.C@ka
        ec=600*v.u*ks+1e-180
        need=(c+ec)*v.fac*(1+8*v.u)
        mu=np.array([max(y[-2+h],need[v.par==h].max(),0.) for h in (0,1)])
        d=mu[v.par[:120]]-2*c[:120]-2*ec-4*v.u*(np.abs(mu).max()+2*np.abs(c[:120]))
        g=1./lam
        M,error=cosine_moments(v,g)
        return ka,lam,sm,ta,ks,mu,d,g,M,error
    return prep


def make_oddmat(v):
    cells,half,nh=v.NC,v.half,v.nh
    q=np.arange(half)
    head=4*(120-q)-4
    indices=head[:,None]+np.arange(8)
    valid=(indices>=0)&(indices<cells)
    selected=np.clip(indices,0,cells-1)
    tails=np.minimum(cells,head+8)

    def suffix_product(table):
        full=table[:,-1,:].copy()
        partial=table[selected,q[:,None],:]*valid[:,:,None]
        for j in q:
            if np.any(table[:max(0,head[j]),j]) or not np.array_equal(table[tails[j]:,j],full[tails[j]:]):
                raise ValueError("Unexpected piecewise tent table")
        def product(g):
            sums=np.zeros((cells+1,nh))
            np.cumsum((full*g[:,None])[::-1],axis=0,out=sums[-2::-1])
            return sums[tails]+np.einsum("ijk,ij->ik",partial,g[selected])
        return product

    weighted_sines=suffix_product(v.WS)
    absolute_sines=suffix_product(v.AWS)
    i,j=np.indices((half,half))
    location=3*np.minimum(i,j)+np.minimum(2,np.abs(i-j))
    tents=v.WW[:,q[:,None],np.minimum(q[:,None]+np.arange(3),half-1)].reshape(cells,-1).copy(order="C")
    for c in range(cells):
        if not np.array_equal(tents[c,location],v.WW[c]):
            raise ValueError("Unexpected compressed tent products")
    if (tents<0).any() or (v.AWS<0).any():
        raise ValueError("Negative absolute tent weight")

    def gram(B,P):
        _,_,_,_,_,_,d,g,M,eM=P
        if not ((g>0.).all() and np.isfinite(g).all() and g.max()<=1e7 and g.min()>=1e-30):
            return original(B,P)
        n=nh+half
        G=np.zeros((n,n))
        EG=np.full((n,n),2*eM)
        ell=v.a_
        G[:nh,:nh]=(M[np.abs(ell[:,None]-ell)]-M[ell[:,None]+ell])/2
        s=weighted_sines(g)
        err=2e-12*absolute_sines(g)+1e-180
        G[nh:,:nh]=s
        G[:nh,nh:]=s.T
        EG[nh:,:nh]=err
        EG[:nh,nh:]=err.T
        w=(g@tents)[location]
        G[nh:,nh:]=w
        EG[nh:,nh:]=2e-12*w+1e-180
        D=np.r_[d,np.bincount(v.fo,P[0],half)*(1-200*v.u)/B*(1-2*v.u)]
        D=np.where(np.abs(D)<1e-12,-1e-12,D)
        sn=np.sign(D)
        scale=np.sqrt(np.abs(D))
        H=np.diag(sn)+scale[:,None]*G*scale
        EH=scale[:,None]*(EG+8*v.u*np.abs(G))*scale+2*v.u*np.abs(H)
        return G,EG,scale,sn,H,EH
    original=v.oddmat
    return gram
