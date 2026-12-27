# Transition temperature of the coloring model: free energies integrated from T=infinity, and from T=0, using jump.c.
# gcc -O3 -march=native -o jump jump.c -lm, then python3 jump.py 8 3000
import subprocess,sys,numpy as np
L,sw=int(sys.argv[1]),sys.argv[2]
def run(T,seed=1): 
    o=subprocess.run(['./jump',str(L),sw,str(seed)]+['%.5f'%t for t in T],capture_output=True,text=True).stdout.split('\n'); r={}
    for l in o:
        w=l.split()
        if w: r[(float(w[1][2:]),w[2])]=(float(w[4]),float(w[8]))
    return r
# free energies: from T=infinity for the disordered one, from T=0 for the ordered one
b=np.r_[np.linspace(0,.8,9)[1:],.85,.9,.95,1.]; T=1/b; r=run(T); Ed=[r[(round(t,3),'random')][0] for t in T]
E0=.48*2+.067*1.5-.2*24/4+12*(.28+.028)/8
bb=np.r_[0,b]; e=np.r_[E0,Ed]; from scipy.interpolate import CubicSpline
Id=CubicSpline(bb,e).antiderivative()         # beta F = -ln2 + int E d beta
To=np.array([.35,.45,.55,.65,.75,.8,.85,.9,.95,1.]); r=run(To); eo=[r[(round(t,3),'ordered')][0] for t in To]; print("ordered",list(zip(To,eo,[r[(round(t,3),'ordered')][1] for t in To])))
c=CubicSpline(np.r_[1/To[::-1]],np.array(eo)[::-1]); C=c.antiderivative(); b1=1/To[0]
from scipy.optimize import brentq
f=lambda x:(-.45*b1-(C(b1)-C(x)))-(-np.log(2)+Id(x))
x=brentq(f,.985,1.053)
if x: Eo,Ed_=float(c(x)),float(CubicSpline(bb,e)(x)); print("transition T=%.3f, energies %.3f %.3f, entropy jump %.3f ln2, entropies/ln2: %.3f -> %.3f"%(1/x,Eo,Ed_,(Ed_-Eo)*x/np.log(2),(x*Eo-(-.45*b1-(C(b1)-C(x))))/np.log(2),(x*Ed_+np.log(2)-Id(x))/np.log(2)))
