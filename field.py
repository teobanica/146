# The tilted orders in a magnetic field. The energy is the sum over the exchanges of -eps J m^(number of changes of color along the cycle).
import collections, itertools, numpy as np
from scipy.optimize import brentq
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()): from long import C,H,add     # small exchanges, and exchanges of 6 atoms, through 0
at=[p for p in itertools.product(range(4),repeat=3) if len({x%2 for x in p})==1]
def poly(f,L):
    r=collections.defaultdict(float)
    for a in at:
        for c,j in L:
            col=[f(add(a,x)) for x in c]; l=len(c); r[sum(col[i]!=col[(i+1)%l] for i in range(l))]+=(-1)**l*j/l/len(at)
    return dict(r)
UD,UU=(lambda p:p[0]%2),(lambda p:p[0]%4<2); six=[(h,1/296) for h in H]; M=np.linspace(0,1,200001); mu=.77834
P=[poly(f,L) for f in (UD,UU) for L in (C,six)]
for q,t in zip(P,("up-down","up-down, 6 atoms","up-up-down-down","up-up-down-down, 6 atoms")): print(t,{k:round(v,5) for k,v in sorted(q.items())})
ev=lambda q:sum(v*M**k for k,v in q.items())
for g in (0,1.05):
    A,B=ev(P[0])+g*ev(P[1]),ev(P[2])+g*ev(P[3]); h=brentq(lambda h:(A-h*M).min()-(B-h*M).min(),0,3)
    print("g=%.2f: transition at %.2f T, magnetization from %.3f to %.3f; up-down at 0 field: %.3f, energy %.3f"%(g,h/mu,M[(B-h*M).argmin()],M[(A-h*M).argmin()],M[A.argmin()],A.min()))
    print("  magnetization:"," ".join("(%.2f,%.3f)"%(b,M[(B-b*mu*M).argmin()] if b*mu<h else M[(A-b*mu*M).argmin()]) for b in [0,h/mu-1e-6,h/mu+1e-6,1,2,3,4,6,8,10,11,11.5,12,14,16,18,19,19.5,20,21]))
