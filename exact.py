# Check of count.c on a piece of the crystal, with exact matrices: python3 exact.py 10
import numpy as np, scipy.sparse as sp, itertools
import sys
S=([v for v in itertools.product((-1,1),repeat=3)]+[(0,0,0)]+[tuple(2*e*(i==d) for i in range(3)) for d in range(3) for e in (-1,1)])[:int(sys.argv[1])]
ix={s:i for i,s in enumerate(S)}; N=len(S); D=1<<N; b=np.arange(D)
d2=lambda x,y:sum((p-q)**2 for p,q in zip(x,y))
def perm(c):  # operator moving the spins along the cycle
    r=b.copy()
    for i in c: r&=~(1<<i)
    for i,j in zip(c,c[1:]+c[:1]): r|=((b>>i)&1)<<j
    return sp.csr_matrix((np.ones(D),(r,b)),shape=(D,D))
j=(-.7,-.5,.3,.11); H=sp.csr_matrix((D,D)); c4={2:set(),3:set()}
for x,y in itertools.combinations(S,2):
    if d2(x,y)==3: H=H+j[0]*perm((ix[x],ix[y]))
    if d2(x,y)==4: H=H+j[1]*perm((ix[x],ix[y]))
for x,y in itertools.combinations(S,2):
    if d2(x,y)==4:
        com=[z for z in S if d2(x,z)==3 and d2(y,z)==3]
        for u,v in itertools.combinations(com,2):
            t=2 if d2(u,v)==8 else 3
            for c in ((x,u,y,v),(x,v,y,u)):
                k=[ix[z] for z in c]; q=k.index(min(k)); c4[t].add(tuple(k[q:]+k[:q]))
for t in (2,3):
    for c in c4[t]: H=H+j[t]*perm(c)
M2=(2*np.array([bin(x).count('1') for x in b])-N)**2.
H2=H@H; H3=H2@H; I=sp.identity(D,format='csr')
pw=[(I,I),(H,I),(H,H),(H2,H),(H2,H2),(H3,H2)]; m=[];q=[]
for A,B in pw:
    dg=np.asarray(A.multiply(B.T).sum(axis=1)).ravel(); m.append(dg.sum()/D); q.append((dg*M2).sum()/D)
def cum(m):
    from math import comb
    k=[0]*len(m)
    for n in range(1,len(m)): k[n]=m[n]-sum(comb(n-1,i-1)*k[i]*m[n-i] for i in range(1,n))
    return k
e=1e-6; k=cum(m); kp=[(x-y)/(2*e) for x,y in zip(cum([(u+e*v)/(1+e*q[0]) for u,v in zip(m,q)]),cum([(u-e*v)/(1-e*q[0]) for u,v in zip(m,q)]))]
r=np.zeros((6,2))
for l in open('piece.txt'):
    v=l.split(); n,a,B_,c,d=map(int,v[:5]); f=j[0]**a*j[1]**B_*j[2]**c*j[3]**d; r[n]+=[float(v[5])*f,float(v[6])*f]
for n in range(1,6): print(n,"cumulants: exact %.8g, cycles %.8g    with field: exact %.6g, cycles %.6g"%(k[n],r[n,0],kp[n],r[n,1]))
