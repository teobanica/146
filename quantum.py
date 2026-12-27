# Lower bound for the smallest energy per atom of H, proved with integers. H is a sum over the pieces of 15 atoms of an operator L,
# and we prove that L+1.044 is positive, as a sum of squares plus a matrix with dominant diagonal. Energies in millikelvins.
import itertools, numpy as np, scipy.sparse as sp
S=list(itertools.product((-1,1),repeat=3))+[(0,0,0)]+[tuple(2*e*(i==d) for i in range(3)) for d in range(3) for e in (-1,1)]; ix={s:i for i,s in enumerate(S)}
d2=lambda x,y:sum((a-b)**2 for a,b in zip(x,y)); R=range(15)
ex={}
def put(k,c): # cycle, up to rotation and direction, classified by its position in the piece
    ex.setdefault((k,sum(i>8 for i in c),8 in c),set()).add(min(tuple(z[r:]+z[:r]) for z in (c,c[::-1]) for r in range(len(c))))
for x,y in itertools.combinations(R,2):
    q=d2(S[x],S[y])
    if q==3: put('J1',(x,y))
    if q==4:
        put('J2',(x,y)); com=[z for z in R if d2(S[x],S[z])==3==d2(S[y],S[z])]
        for z in com: put('J3',(x,y,z))
        for u,v in itertools.combinations(com,2): put('K' if d2(S[u],S[v])==8 else 'F',(x,u,y,v))
# shares in percents, the sum for each type of exchange being 100, and energies per atom of the parallel spins, in microkelvins
share={('J1',1,False):132,('J1',0,True):-32,('J2',0,False):-262,('J2',1,True):362,('J3',0,True):-31,('J3',1,False):50,('J3',1,True):81,('K',2,False):25,('K',1,True):75,('F',1,True):100}
per=dict(J1=480*4,J2=67*3,J3=-200*24,K=280*12,F=28*12)
b=np.array([x for x in range(1<<15) if bin(x).count('1')==7]); pos=np.full(1<<15,-1); pos[b]=np.arange(len(b)); n=len(b)   # every total spin is seen here
def move(p): # the spin of the atom i goes to p[i]
    r=np.zeros_like(b)
    for i,k in enumerate(p): r|=((b>>i)&1)<<k
    return pos[r]
def op(c): return sp.csr_matrix((np.ones(n,dtype=np.int64),(move([c[(c.index(i)+1)%len(c)] if i in c else i for i in R]),np.arange(n))),shape=(n,n))
if __name__=='__main__':
    D=400000; H=sp.csr_matrix((n,n),dtype=np.int64)      # H=D*L, an integer matrix
    for k in per: assert sum(v for q,v in share.items() if q[0]==k)==100
    assert set(share)==set(ex)
    for q,l in ex.items():
        w,r=divmod(D*per[q[0]]*share[q],100*1000*2*len(l)); assert r==0
        for c in l: P=op(c); H=H+w*(P+P.T)
    act=[move([ix[tuple(-x if m>>i&1 else x for i,x in enumerate(s))] for s in S]) for m in range(8)]    # changes of signs of the coordinates
    for a in act: assert (H[a][:,a]!=H).nnz==0
    A=np.array(act); first=np.nonzero(A.min(0)==np.arange(n))[0]; tot=0; s=2*10**6
    for ch in range(8):
        chi=np.array([(-1)**bin(ch&m).count('1') for m in range(8)]); keep=[x for x in first if all(chi[m]==1 for m in range(8) if A[m,x]==x)]; k=len(keep); tot+=k
        rows=[];cols=[];val=[]
        for j,x in enumerate(keep):
            for y,m in {int(A[m,x]):m for m in range(8)}.items(): rows.append(y);cols.append(j);val.append(int(chi[m]))
        B=sp.csr_matrix((np.array(val,dtype=np.int64),(rows,cols)),shape=(n,k)); X=(B.T@H@B).toarray(); G=(B.T@B).diagonal()
        assert X.dtype==np.int64 and abs(X).max()<2**27
        Q=np.rint(s*np.linalg.cholesky(X/D+np.diag(1.0438*G))).astype(np.int64)      # only a guess, what follows is exact
        assert k*int(abs(Q).max())**2<2**62
        Z=(X+np.diag(D*1044//1000*G))*(s*s//D)-Q@Q.T        # s^2 B^t(L+1.044)B-QQ^t
        assert (2*np.diag(Z)-abs(Z).sum(1)).min()>0           # dominant diagonal
    assert tot==n; print("the smallest energy per atom of H is bigger than -1.044 mK, proved on",n,"dimensions")
