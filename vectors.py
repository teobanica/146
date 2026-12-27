# Spins in arbitrary directions, exact proof on the piece of 15 atoms. The energy of the piece is a polynomial of degree 2 in the
# scalar products g_ij, and energy+450 microkelvins is a sum of squares, given by certificate.txt. Everything is checked with fractions.
import itertools
from collections import defaultdict
from fractions import Fraction as Fr
S=list(itertools.product((-1,1),repeat=3))+[(0,0,0)]+[tuple(2*e*(i==d) for i in range(3)) for d in range(3) for e in (-1,1)]; n=15; ix={s:i for i,s in enumerate(S)}
d2=lambda x,y:sum((a-b)**2 for a,b in zip(x,y)); pp=lambda a,b:(min(a,b),max(a,b)); pr=[(i,j) for i in range(n) for j in range(i+1,n)]
SY=list(itertools.product(itertools.permutations(range(3)),itertools.product((-1,1),repeat=3)))
G=[[ix[tuple(s[i]*x[p[i]] for i in range(3))] for x in S] for p,s in SY]
# the energy, with 5/16 and 1/16 of J1 for the inner and outer pairs
J1,J2,J3,K,F=map(Fr,(480,67,200,280,28)); P=defaultdict(Fr)
def pair(x,y,w): P[()]+=w/2; P[(pp(x,y),)]+=w/2
def quad(c,w): # average of (P+P^-1)/2 for the cycle c
    a,b,x,e=c; P[()]+=w/8
    for u,v in itertools.combinations(c,2): P[(pp(u,v),)]+=w/8
    for A,B,s in ((pp(a,b),pp(x,e),1),(pp(b,x),pp(e,a),1),(pp(a,x),pp(b,e),-1)): P[tuple(sorted((A,B)))]+=s*w/8
for x,y in pr:
    if d2(S[x],S[y])==3: pair(x,y,J1*(5 if 8 in (x,y) else 1)/16)
    if d2(S[x],S[y])==4:
        pair(x,y,J2/6); com=[z for z in range(n) if d2(S[x],S[z])==3==d2(S[y],S[z])]
        for z in com:
            P[()]-=2*J3/5/4
            for u,v in ((x,y),(x,z),(y,z)): P[(pp(u,v),)]-=2*J3/5/4
        for u,v in itertools.combinations(com,2):
            if d2(S[u],S[v])==8: quad((x,u,y,v),K/2)
            if d2(S[u],S[v])==4: quad((x,u,y,v),F/4)     # seen twice, from its 2 pairs at distance 1
# monomials in g up to the 48 symmetries
orb={}; count=0
def oid(m):
    global count
    if m not in orb:
        for g in G: orb[tuple(sorted(pp(g[a],g[b]) for a,b in m))]=count
        count+=1
    return orb[m]
mon=lambda *l:oid(tuple(sorted(pp(*x) for x in l if x[0]!=x[1])))
target=defaultdict(Fr); target[oid(())]+=450
for m,w in P.items(): target[oid(m)]+=w
# 3 families of positive matrices, valid in any dimension: products of (1,g_ij), then v_i.v_j, then (v_i x v_j).(v_k x v_l)
b1=[(0,0)]+pr
fam=[(b1,lambda a,b:[(mon(a,b),1)],[[b1.index(pp(g[i],g[j])) if i!=j else 0 for i,j in b1] for g in G],None),
     (list(range(n)),lambda a,b:[(mon((a,b)),1)],G,None),
     (pr,lambda a,b:[(mon((a[0],b[0]),(a[1],b[1])),1),(mon((a[0],b[1]),(a[1],b[0])),-1)],[[pr.index(pp(g[i],g[j])) for i,j in pr] for g in G],[[1 if g[i]<g[j] else -1 for i,j in pr] for g in G])]
def coefficients(p,s): # first diagonal coefficient of the 10 irreducible representations of the group of the cube
    a=1
    for i in range(3):
        for j in range(i): a*=-1 if p[j]>p[i] else 1
    c=s[0]*s[1]*s[2]; q=(2,-1,-1); e=Fr(sum(q[p[i]]*q[i] for i in range(3)),6); v=s[0] if p[0]==0 else 0; d=s[1]*s[2] if p[0]==0 else 0
    return [Fr(x) for x in (1,a,c,a*c,e,e*c,v,v*a,d,d*a)]
CO=[coefficients(p,s) for p,s in SY]; DIM=[1,1,1,1,2,2,3,3,3,3]
def reduced(rows):
    rows=[r[:] for r in rows]; rk=0
    for c in range(len(rows[0])):
        k=next((r for r in range(rk,len(rows)) if rows[r][c]),None)
        if k is None: continue
        rows[rk],rows[k]=rows[k],rows[rk]; z=rows[rk][c]; rows[rk]=[a/z for a in rows[rk]]
        for r in range(len(rows)):
            if r!=rk and rows[r][c]: z=rows[r][c]; rows[r]=[a-z*b if b else a for a,b in zip(rows[r],rows[rk])]
        rk+=1
    return rows[:rk]
def kernel(M,k): # vectors z with M z=0
    M=reduced(M); piv=[next(i for i,x in enumerate(r) if x) for r in M]; out=[]
    for f in range(k):
        if f not in piv:
            z=[Fr(0)]*k; z[f]=Fr(1)
            for r,p in zip(M,piv): z[p]=-r[f]
            out.append(z)
    return out
def blocks(): # the matrices split according to the symmetries, and orthogonally to the up-up-down-down patterns
    pat=[[1 if (S[i][d]+s)%4<2 else -1 for i in range(n)] for d in range(3) for s in (0,1)]
    zero=[[[1]+[v[i]*v[j] for i,j in pr] for v in pat],pat,[]]; out=[]
    for f,(basis,E,perm,sign) in enumerate(fam):
        N=len(basis); tot=0
        for l in range(10):
            X=[[Fr(0)]*N for _ in range(N)]
            for t,p in enumerate(perm):
                if CO[t][l]:
                    for i in range(N): X[i][p[i]]+=CO[t][l]*(sign[t][i] if sign else 1)
            r=reduced(X); tot+=len(r)*DIM[l]
            M=[[sum(a*b for a,b in zip(row,z)) for row in r] for z in zero[f]] if r else []; M=[m for m in M if any(m)]
            if M: r=[[sum(z[a]*r[a][q] for a in range(len(r)) if z[a]) for q in range(N)] for z in kernel(M,len(r))]
            if r: out.append((f,l,r,E,basis))
        assert tot==N     # nothing is lost
    return out
def form(r,a,b,E,basis):
    d=defaultdict(Fr)
    for x,i in zip(r[a],basis):
        if x:
            for y,j in zip(r[b],basis):
                if y:
                    for m,s in E(i,j): d[m]+=x*y*s
    return d
if __name__=='__main__':
    Z=defaultdict(dict)
    for l in open('certificate.txt'): f,r,a,b,x=l.split(); Z[int(f),int(r)][int(a),int(b)]=Fr(x)
    total=defaultdict(Fr); sizes=[]
    for f,l,r,E,basis in blocks():
        k=len(r); z=Z.pop((f,l)); assert len(z)==k*(k+1)//2; sizes.append(k)
        for (a,b),x in z.items():
            for m,c in form(r,a,b,E,basis).items(): total[m]+=x*c*(1 if a==b else 2)
        M=[[z[max(a,b),min(a,b)] for b in range(k)] for a in range(k)]
        for j in range(k):          # positive definite, by elimination
            assert M[j][j]>0
            for i in range(j+1,k): t=M[i][j]/M[j][j]; M[i]=[u-t*v for u,v in zip(M[i],M[j])]
    # equality case: the vectors kept in the third family, moved by the symmetries, generate everything (checked modulo a prime)
    p=1009; md=lambda x:x.numerator*pow(x.denominator,-1,p)%p; B=[r for f,l,r,E,basis in blocks() if f==2]; rows=[]
    for z in itertools.chain(*B):
        for q,s in zip(fam[2][2],fam[2][3]):
            w=[0]*105
            for i,x,e in zip(q,z,s): w[i]=md(x)*e%p
            for piv,o in rows:
                if w[piv]: k=w[piv]; w=[(g-k*h)%p for g,h in zip(w,o)]
            if any(w): i=next(j for j,x in enumerate(w) if x); k=pow(w[i],-1,p); rows.append((i,[x*k%p for x in w]))
    assert len(rows)==105
    assert not Z and all(total[m]==target[m] for m in range(count))
    print("energy+450 microkelvins = sum of squares, checked exactly:",count,"monomials,",len(sizes),"positive definite matrices, of sizes",sizes)
