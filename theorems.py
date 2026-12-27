# Numbers for the theorems: disorder at high temperature, bosons against fermions, and the solvable model.
import numpy as np
from scipy.optimize import brentq,minimize_scalar
from use import kap,J
c={2:[(8,J['J1']),(6,J['J2'])],3:[(72,J['T'])],4:[(48,J['KP']),(48,J['KF'])]}   # directed cycles through a site
def lhs(b,a): return sum(n*np.expm1(b*x)*np.exp(a*l)*(1+a)**(l-1) for l,v in c.items() for n,x in v)
def b0(a): return brentq(lambda b:lhs(b,a)-np.log1p(a),1e-9,1)
r=minimize_scalar(lambda a:-b0(a),bounds=(.01,.9),method='bounded'); print("disorder above T=%.0f mK, with a=%.3f"%(1/b0(r.x),r.x))
th=lambda s:sum((s**(l-1))*n*x/l*l*(l-1)/2**(l-1) for l,v in c.items() for n,x in v)
print("theta, sum of J*l*(l-1)/2^(l-1): helium-3 %.3f, bosons with spin 1/2 %.3f mK"%(th(-1),th(1)))
for l in range(2,9):
    # energy -((1+m)/2)^l-((1-m)/2)^l, entropy S(m); critical T where m=0 is not a minimum anymore
    E=lambda m:-((1+m)/2)**l-((1-m)/2)**l
    S=lambda m:np.log(2)-((1+m)*np.log1p(m)+(1-m)*np.log(np.maximum(1-m,1e-300)))/2
    m=np.linspace(1e-3,1,200001); T=(E(0)-E(m))/(np.log(2)-S(m)); i=T.argmax(); print(l,"T_spinodal",l*(l-1)/2**(l-1),"T_c %.5f at m=%.4f"%(T[i],m[i]))

c={2:[(8,6*J['T']-J['J1']),(6,4*J['T']-J['J2'])],4:c[4]}   # with the triples replaced by pairs
r=minimize_scalar(lambda a:-b0(a),bounds=(.01,.9),method='bounded'); print('with triples as pairs: disorder above T=%.0f mK, with a=%.3f'%(1/b0(r.x),r.x))
