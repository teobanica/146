# The colorings of the crystal, via its octahedra: 2 atoms at distance 1 (the axis), and their 4 common neighbors (the square).
# Everything is exact. The energy is shared between the octahedra as in the paper, with a parameter b for the triples.
import itertools
from sympy import Rational as R, symbols, expand
J1,J2,J3,K,F,b=v=symbols('J1 J2 J3 K F b')
near=[(a,s) for a in (0,1) for s in (2,3,4,5)]; axis=[(0,1)]; edges=[(2,3),(3,4),(4,5),(5,2)]
triples=[(0,1,s) for s in (2,3,4,5)]; others=[(a,)+e for a in (0,1) for e in edges]; planar=[(0,1,2,4),(0,1,3,5)]; folded=[(0,1)+e for e in edges]
same=lambda c,S:sum(len({c[i] for i in e})==1 for e in S)
def energy(c,d=0): # d: what is taken from the edges of the square, and given to the axis
    return expand(R(same(c,near),6)*J1+(J2+d)*same(c,axis)-R(d)/4*same(c,edges)-b*same(c,triples)-(2*J3-b)*R(same(c,others),2)+2*K*same(c,planar)+F*same(c,folded))
colorings=lambda n:[c for c in itertools.product(range(n),repeat=6) if all(c[i]<=max(c[:i],default=-1)+1 for i in range(6))]
helium={J1:480,J2:67,J3:200,K:280,F:28}
print("2 colors: energies of the octahedra, and values for helium-3 with b=165, in microkelvins")
t={}
for c in colorings(2): t.setdefault(energy(c),c)
for e,c in t.items(): print("  ",c,e,"   ",e.subs(helium).subs(b,165))
sym=[p for p in itertools.permutations(range(6)) if {p[0],p[1]}=={0,1} and all({p[a],p[b]} in map(set,edges) for a,b in edges)]
print(len(sym),"symmetries,",len({min(tuple(c[i]^e for i in p) for p in sym for e in (0,1)) for c in itertools.product((0,1),repeat=6)}),"types up to symmetries and exchanging the colors,",len(t),"energies")
# the 4 inequalities in the classification, with e the smallest of e1,...,e4
e1,e2,e3,e4=R(2,3)*J1,J2,R(4,3)*J1+J2-8*J3+4*K,R(2,3)*(J1+J2-4*J3)
low=2*J3-R(1,3)*J1                     # b >= low+e/2
for up,w in ((J1+J2-4*J3+2*K,(R(1,4),0,R(1,2),R(3,4))),(R(2,3)*J1+J2-2*J3,(0,0,0,R(3,2))),(R(1,3)*J1+J2/2+K,(R(1,2),R(1,4),R(1,4),0)),(R(1,3)*J1+J2,(R(1,4),R(1,2),0,R(3,4)))):
    assert expand(up-low-w[0]*e1-w[1]*e2-w[2]*e3-w[3]*e4)==0; print("inequality checked, weights",w,"total",sum(w))
for n in range(2,7): # helium-3 with n colors; d=20 and b=175 separate the minimal types from the other ones
    r={}
    for c in colorings(n): r.setdefault(energy(c,20).subs(helium).subs(b,175),[]).append(c)
    k=sorted(r); print(n,"colors: minimum",k[0],"attained by",r[k[0]],"then",k[1])
