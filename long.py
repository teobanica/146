# Exchanges of 6 atoms along nearest neighbors: number, types, and effect on kappa2, theta, and on the field which aligns all the spins.
import numpy as np
import itertools, collections
nn=[v for v in itertools.product((-1,1),repeat=3)]
add=lambda a,b:tuple(x+y for x,y in zip(a,b)); d2=lambda x,y:sum((a-b)**2 for a,b in zip(x,y))
def polys(l):
    out=[]
    def rec(p):
        if len(p)==l:
            if d2(p[-1],p[0])==3: out.append(tuple(p))
            return
        for v in nn:
            q=add(p[-1],v)
            if q not in p: rec(p+[q])
    rec([(0,0,0)]); return out   # directed cycles through 0
J=dict(n=.48,m=.067,t=.20,p=.28,f=.028)
O=(0,0,0)
def cyc0():  # directed small cycles through 0, starting at 0 (pairs once)
    L=[]
    for v in nn: L.append(((O,v),J['n']))
    for d in range(3):
        for e in (-2,2): L.append(((O,tuple(e*(i==d) for i in range(3))),J['m']))
    pts=nn+[tuple(e*(i==d) for i in range(3)) for d in range(3) for e in (-2,2)]
    for a in pts:
        for b in pts:
            if a!=b and sorted((d2(O,a),d2(a,b),d2(b,O)))==[3,3,4]: L.append(((O,a,b),J['t']))
    for c in polys(4):
        q=sorted((d2(c[0],c[2]),d2(c[1],c[3]))); L.append((c,J['p'] if q==[4,8] else J['f'] if q==[4,4] else None))
    return L
C=cyc0(); assert all(j for _,j in C); print("through 0:",collections.Counter((len(c),j) for c,j in C))
def compo(P,Q):
    f=lambda c:{c[i]:c[(i+1)%len(c)] for i in range(len(c))}
    p,q=f(P),f(Q); s=set(p)|set(q); g={x:p.get(q.get(x,x),q.get(x,x)) for x in s}; seen=set(); n=0
    for x in s:
        if x not in seen:
            k=0
            while x not in seen: seen.add(x); x=g[x]; k+=1
            n+=k-1
    return n
def cross(P): # sum over small cycles Q sharing at least 2 atoms with P
    tot=0; done=set()
    for x in P:
        for c,j in C:
            Q=tuple(add(x,y) for y in c); i=Q.index(min(Q)); Q=Q[i:]+Q[:i]
            if Q in done: continue
            done.add(Q)
            if len(set(P)&set(Q))>=2: tot+=j*((-2.)**-compo(P,Q)-(-2.)**-(len(P)+len(Q)-2))
    return tot
def pair(P,Q): return (-2.)**-compo(P,Q)-(-2.)**-(len(P)+len(Q)-2)
base=sum(j/len(c)*cross(c) for c,j in C); print("kappa2 check",base)
H=polys(6); print("directed hexagons per atom",len(H)/6)
syms=[(p,s) for p in itertools.permutations(range(3)) for s in itertools.product((-1,1),repeat=3)]
def key(c):
    best=None
    for p,s in syms:
        e=[tuple(s[i]*x[p[i]] for i in range(3)) for x in c]
        for o in (e,e[::-1]):
            for r in range(len(o)):
                w=o[r:]+o[:r]; w=tuple(tuple(a-b for a,b in zip(x,w[0])) for x in w)
                if best is None or w<best: best=w
    return best
T=collections.defaultdict(list)
for h in H: T[key(h)].append(h)
print("types",len(T))
for k,v in sorted(T.items(),key=lambda t:-len(t[1])): print("  %3d per atom, effect on kappa2 with the small exchanges %.4f"%(len(v)/6,2*cross(k)),k)
av=sum(len(v)*2*cross(k) for k,v in T.items())/len(H); print("average cross",av)
# (1/N) sum over pairs of hexagons with >=2 common atoms, all having frequency J6=g6/296
S0=0
reps=[(k,len(v)/6) for k,v in T.items()]
for k,n in reps:
    done=set(); s=0
    for x in k:
        for c in H:
            Q=tuple(add(x,y) for y in c); i=Q.index(min(Q)); Q=Q[i:]+Q[:i]
            if Q in done: continue
            done.add(Q)
            if len(set(k)&set(Q))>=2: s+=pair(k,Q)
    S0+=n*s
print("hexagon-hexagon: kappa2 +=",S0/296**2,"* g6^2")
# saturation: 2 h_c = max over q of sum over P through x of -eps J (1-cos q.(Px-x))
qs=np.array(list(itertools.product(np.linspace(0,np.pi,17),repeat=3)))   # atoms at integer points, edge 2, q in units where step=1
def f(cy,w): 
    d=np.array([c[1] for c,_ in cy]); jj=np.array([j*w(len(c)) for c,j in cy]); return ((1-np.cos(qs@d.T))*jj).sum(1)
w=lambda l:(-1)**l
A00=sum((-1)**(len(c)-1)*j*(len(c)-1)/2**(len(c)-1) for c,j in C)
A0=f(C,w); H6=f([(h,1/296) for h in H],w)
from use import kap,J as JJ
from entropy import Ss,L
k=kap(JJ); temp=np.arange(5,13); c=[0,0,-1/2,1/3,-1/8,1/30]
for g6 in (0,.8,.9,1.,1.05,1.1):
    t=A0+g6*H6; i=t.argmax(); k[2]=base+g6*av+S0/296**2*g6**2; S=1+sum(c[n]*k[n]/temp**n for n in range(2,6))/L
    print("g=%.2f: field %.2f T, at q/pi=%s, theta %.2f, kappa2 %.3f, entropy against the official scale %.4f"%(g6,t[i]/2/.77834,np.round(qs[i]/np.pi,2),A00-15/16*g6,k[2],np.abs(S-Ss(temp*1e-3)/L).max()))
print("the same with g=1.05, for each type alone:")
for h,v in sorted(T.items(),key=lambda t:-len(t[1])):   # all the frequency on one type
    done=set(); s=0
    for x in h:
        for q in v:
            Q=tuple(add(x,y) for y in q); m=Q.index(min(Q)); Q=Q[m:]+Q[:m]
            if Q not in done:
                done.add(Q)
                if len(set(h)&set(Q))>=2: s+=pair(h,Q)
    u,z=2*cross(h),s*6/len(v); k[2]=base+u*1.05+z*1.05**2; S=1+sum(c[n]*k[n]/temp**n for n in range(2,6))/L
    print("  %3d per atom: kappa2=%.3f+%.4fg+%.4fg^2, entropy against the official scale %.4f"%(len(v)/6,base,u,z,np.abs(S-Ss(temp*1e-3)/L).max()))
