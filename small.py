# A periodic crystal with 16 atoms, exactly: helium-3 against bosons. Sectors: 3 translations and the spin flip, with total spin 0 along z.
import numpy as np, itertools, scipy.sparse as sp
from collections import defaultdict
at=[p for p in itertools.product(range(4),repeat=3) if len({x%2 for x in p})==1]; ix={p:i for i,p in enumerate(at)}; N=16
nn=[v for v in itertools.product((-1,1),repeat=3)]; m2=[tuple(e*(i==d) for i in range(3)) for d in range(3) for e in (-2,2)]
add=lambda a,b:tuple((x+y) for x,y in zip(a,b)); md=lambda a:tuple(x%4 for x in a); d2=lambda a,b:sum((x-y)**2 for x,y in zip(a,b))
J=dict(n=.48,m=.067,t=.20,p=.28,f=.028); Cy=defaultdict(float); O=(0,0,0)
pts=nn+m2
def addc(c,j):  # c: cycle starting at 0, moved everywhere; each cycle obtained len(c) times
    for a in at:
        q=[ix[md(add(a,y))] for y in c]
        assert len(set(q))==len(q); i=q.index(min(q)); Cy[tuple(q[i:]+q[:i])]+=j/len(c)
for v in nn: addc((O,v),J['n'])
for v in m2: addc((O,v),J['m'])
for a in pts:
    for b in pts:
        if a!=b and sorted((d2(O,a),d2(a,b),d2(b,O)))==[3,3,4]: addc((O,a,b),J['t'])
for a in nn:
    for u in nn:
        b=add(a,u)
        if b==O: continue
        for v in nn:
            c=add(b,v)
            if c in (O,a) or d2(c,O)!=3: continue
            q=sorted((d2(O,b),d2(a,c)))
            if q in ([4,8],[4,4]):
                w=[ix[md(x)] for x in (O,a,b,c)]
                addc((O,a,b,c),J['p'] if q==[4,8] else J['f'])
print("cycles",len(Cy))
cyc=[(c,j,(-1)**(len(c)-1)) for c,j in Cy.items()]
trans=[[ix[md(add(a,t))] for a in at] for t in ((2,0,0),(0,2,0),(0,0,2))]
def mv(b,g):
    r=np.zeros_like(b)
    for i,k in enumerate(g): r|=((b>>i)&1)<<k
    return r
full=np.arange(1<<N); pop=np.array([bin(x).count('1') for x in full])
b=full[pop==8]; pos=np.full(1<<N,-1); pos[b]=np.arange(len(b)); n=len(b)
def oper(c):
    r=b.copy()
    for i in c: r&=~(1<<i)
    for i,k in zip(c,c[1:]+c[:1]): r|=((b>>i)&1)<<k
    return pos[r]
Hs={}
for name in ('he','bo'):
    M=sp.csr_matrix((n,n))
    rows=[];cols=[];val=[]
    for c,j,e in cyc: rows.append(oper(c));cols.append(np.arange(n));val.append(np.full(n,-(e if name=='he' else 1)*j))
    Hs[name]=sp.coo_matrix((np.concatenate(val),(np.concatenate(rows),np.concatenate(cols))),shape=(n,n)).tocsr()
S2=sp.csr_matrix((n,n)); rows=[];cols=[];val=[]
for i,k in itertools.combinations(range(N),2): rows.append(oper((i,k)));cols.append(np.arange(n));val.append(np.ones(n))
S2=sp.coo_matrix((np.concatenate(val),(np.concatenate(rows),np.concatenate(cols))),shape=(n,n)).tocsr()  # sum of swaps = S(S+1)+N(N-4)/4
gens=[pos[mv(b,g)] for g in trans]+[pos[(1<<N)-1-b]]
dist={}
for i in range(N):
    dd=min(d2(at[0],add(at[i],tuple(4*x for x in t))) for t in itertools.product((-1,0,1),repeat=3)); dist.setdefault(dd,[]).append(i)
PD={}
for dd in dist:
    if dd==0: continue
    rows=[];cols=[];val=[];l=[(i,k) for i,k in itertools.combinations(range(N),2) if min(d2(at[i],add(at[k],tuple(4*x for x in t))) for t in itertools.product((-1,0,1),repeat=3))==dd]
    for i,k in l: rows.append(oper((i,k)));cols.append(np.arange(n));val.append(np.full(n,1/len(l)))
    PD[dd]=sp.coo_matrix((np.concatenate(val),(np.concatenate(rows),np.concatenate(cols))),shape=(n,n)).tocsr(); print('distance^2',dd,'neighbors',len(dist[dd]))
CL={}
def cls(q): # sum over pairs of cos(q x) swap /N , isotropic structure factor at q=(q,0,0)
    rows=[];cols=[];val=[];c0=0
    for i,k in itertools.combinations(range(N),2):
        c=np.mean([np.cos(q*(at[i][d]-at[k][d])) for d in range(3)]); c0+=c
        rows.append(oper((i,k)));cols.append(np.arange(n));val.append(np.full(n,c))
    M=sp.coo_matrix((np.concatenate(val),(np.concatenate(rows),np.concatenate(cols))),shape=(n,n)).tocsr(); return M,c0
QS={'parallel':cls(0),'up-down':cls(np.pi),'up-up-down-down':cls(np.pi/2)}
ev=defaultdict(list)
for ch in itertools.product((1,-1),repeat=4):
    seen=np.zeros(n,bool);vec=[];k=0;R=[];CC=[];VV=[]
    els=[np.arange(n)];sg=[1]
    for g,s in zip(gens,ch): els=els+[g[e] for e in els]; sg=sg+[s*x for x in sg]
    E=np.array(els);sg=np.array(sg);first=E.min(0)==np.arange(n)
    for x in np.nonzero(first)[0]:
        o=E[:,x];w=defaultdict(int)
        for y,s in zip(o,sg): w[y]+=s
        nr=sum(v*v for v in w.values())**.5
        if nr==0: continue
        for y,v in w.items():
            if v: R.append(y);CC.append(k);VV.append(v/nr)
        k+=1
    if k==0: continue
    V=sp.csr_matrix((VV,(R,CC)),shape=(n,k))
    for name in ('he','bo'):
        h=(V.T@Hs[name]@V).toarray(); s2=(V.T@S2@V).toarray()
        e,u=np.linalg.eigh(h+1e-6*s2)     # splits the spins
        sv=np.einsum('ij,ij->j',u,s2@u); S=(-1+np.sqrt(np.maximum(1+4*(sv-N*(N-4)/4),0)))/2
        if np.abs(S-np.round(S)).max()>1e-3: print("spin mixing",name,ch,np.abs(S-np.round(S)).max())
        S=np.round(S); e=e-1e-6*sv; psi=(V@u)**2
        U=V@u; r={dd:np.einsum('ij,ij->j',U,M@U) for dd,M in PD.items()}
        for q,(M,c0) in QS.items(): r[q]=1+2*(2*np.einsum('ij,ij->j',U,M@U)-c0)/3/N
        ev[name].append((e,S,r))
np.save('/tmp/ev.npy',np.array([dict(ev)],dtype=object),allow_pickle=True)

lz={}
for name in ('he','bo'):
    e0=min(e.min() for e,_,_ in ev[name])
    for T in (10,5,3,2,1.5,1.4,1.35,1.3,1,.7):
        W=[(2*S+1)*np.exp(-(e-e0)/T) for e,S,_ in ev[name]]; Z=sum(w.sum() for w in W); lz[name,T]=np.log(Z)-e0/T
        av=lambda f:sum((w*f(r)).sum() for w,(_,_,r) in zip(W,ev[name]))/Z
        print(name,"T=%5.2f"%T,"same cycle, by distance^2:",*["%d: %.3f"%(dd,av(lambda r:(2*r[dd]-1)/3)) for dd in sorted(PD)]," correlations:",*["%s %.3f"%(q,av(lambda r:r[q])) for q in QS])
for T in (10,5,3,2,1): print("T=%d: ln(Z/Z+) per atom %.2f"%(T,(lz['he',T]-lz['bo',T])/N))
