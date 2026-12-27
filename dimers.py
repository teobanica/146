# Upper bound for the smallest energy per atom of H, exact. Each odd atom x is coupled to x+(1,1,1), and the state of each such dimer is
# (r+t*r')/sqrt(1+t^2), with r being the up-up-down-down state, where the 2 spins are opposite, and r' being r with the 2 spins flipped.
import itertools, collections
from sympy import symbols, Rational as R, simplify, expand
t,u=symbols('t u'); O=(0,0,0); near=list(itertools.product((-1,1),repeat=3)); second=[tuple(2*e*(i==d) for i in range(3)) for d in range(3) for e in (-1,1)]
add=lambda a,b:tuple(x+y for x,y in zip(a,b)); d2=lambda a,b:sum((x-y)**2 for x,y in zip(a,b))
other=lambda x:add(x,(1,1,1)) if x[0]%2 else add(x,(-1,-1,-1)); up=lambda x:x[0]%4<2
C=[('a',(O,v)) for v in near]+[('b',(O,v)) for v in second]          # cycles through 0, after replacing the triples by pairs
for a,b in itertools.permutations(near,2):
    for v in near:
        c=add(a,v)
        if c!=O and d2(c,b)==3: C.append(('K' if 8 in (d2(O,c),d2(a,b)) else 'F',(O,a,c,b)))
def average(c): # average of the cycle c, as a sum over the states of the dimers
    D=sorted({min(x,other(x)) for x in c}); e=0
    for f in itertools.product((0,1),repeat=len(D)):
        s={y:up(y)^z for x,z in zip(D,f) for y in (x,other(x))}; new=dict(s)
        for x,y in zip(c,c[1:]+c[:1]): new[y]=s[x]
        g=[(new[x]^up(x),new[other(x)]^up(other(x))) for x in D]
        if all(p==q for p,q in g): e+=t**(sum(f)+sum(p for p,_ in g))
    return e/(1+t*t)**len(D)
sums=collections.defaultdict(int)
for k in range(4):                                                 # the 4 planes of atoms
    for q,c in C: sums[q]+=average(tuple(add(x,(k,k,k)) for x in c))/4/len(c)
target=dict(a=2+u-u**2,b=2-2*u**2,K=6*u*(1+u)*(1-2*u**2),F=2+4*u-4*u**2-4*u**3-4*u**4)
for q in target: assert simplify(sums[q]-target[q].subs(u,t/(1+t*t)))==0
J1,J2,J3,K,F=480,67,200,280,28
E=expand(12*J3+(J1-6*J3)*target['a']+(J2-4*J3)*target['b']+K*target['K']+F*target['F']); print("energy, in microkelvins, with u=t/(1+t^2):",E)
print("at u=-1/8:",E.subs(u,R(-1,8)),"=",float(E.subs(u,R(-1,8))))
