# Entropy of solid helium-3 along the melting curve: official scale PLTS-2000 against the cycles.
import numpy as np
from use import kap,J
a={-3:-1.3855442e-12,-2:4.5557026e-9,-1:-6.4430869e-6,1:-4.4176438,2:15.417437,3:-35.789853,4:71.499125,5:-104.14379,6:105.18538,7:-69.443767,8:26.833087,9:-4.5875709}
dp=lambda T:sum(i*c*T**(i-1) for i,c in a.items())
g={1:(-2.9190414,5.2893401e2,-1.8869641e4,2.6031315e5),3:(-2.4752597e3,1.8377260e5,-3.4946553e6,0),4:(3.8887481e4,-2.8649769e6,5.2526785e7,0),5:(-1.7505655e5,1.2809001e7,-2.3037701e8,0)}
R=8.314463; L=np.log(2)
def Sl(T,V=25.54): return sum(sum(c/V**j for j,c in enumerate(v))*T**i/i for i,v in g.items())
def Ss(T,dV=1.314,gl=1.): return gl*Sl(T)-dV*dp(T)/R
def Sc(T,s=1,order=5):                                 # cycles, T in mK, all the frequencies multiplied by s
    k=kap(J); c=[0,0,-1/2,1/3,-1/8,1/30]; return L+sum(c[n]*k[n]*(s/T)**n for n in range(2,order+1))
if __name__=='__main__':
    T=np.array([3,3.5,4,4.5,5,6,7,8,9,10,11,12]); p=lambda t,x:print("%-28s"%t,*["%7.4f"%y for y in x])
    p("T (mK)",T); p("official scale",Ss(T*1e-3)/L)
    for s in (1,1.04,1.08,1.1):
        for o in (4,5): p("cycles, s=%.2f, order %d"%(s,o),Sc(T,s,o)/L)
