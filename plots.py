# Coordinates for the pictures.
import numpy as np
from entropy import Ss,Sc,L
f=lambda n,X,Y:print(n," ".join("(%.2f,%.4f)"%z for z in zip(X,Y)))
T=np.array([3,3.5,4,4.5,5,6,7,8,9,10,11,12]); f("official scale",T,Ss(T*1e-3)/L)
T=np.r_[np.arange(2.8,5,.2),np.arange(5,12.1,.5)]
for o in (4,5): f("order %d"%o,T,Sc(T,1.08,o)/L)
for l in (3,4,5):
    E=lambda m:-((1+m)/2)**l-((1-m)/2)**l
    S=lambda m:np.log(2)-((1+m)*np.log1p(m)+(1-m)*np.log(np.maximum(1-m,1e-300)))/2
    m=np.linspace(0,1,100001); out=[]
    for T in list(np.arange(.5,1.4,.1))+[1.42,1.435,1.44,1.45,1.47,1.485,1.495,1.4995]:
        x=m[(E(m)-T*S(m)).argmin()]; out.append("(%.4f,%.3f)"%(T,x))
    print(l," ".join(out))
