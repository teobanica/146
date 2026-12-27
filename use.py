# Cumulants of helium-3 per atom, from the coefficients in series.txt, computed by count.c.
from math import factorial
P={}
for l in open('series.txt'):
    v=l.split(); P[tuple(map(int,v[:5]))]=(float(v[5]),float(v[6]))
J=dict(J1=.48,J2=.067,T=.20,KP=.28,KF=.028)   # frequencies in mK
def kap(J,h=0,N=5):
    j=(J['J1']-6*J['T'],J['J2']-4*J['T'],J['KP'],J['KF']); r=[0.]*(N+1)
    for (n,a,b,c,d),v in P.items():
        if n<=N: r[n]+=v[h]*j[0]**a*j[1]**b*j[2]**c*j[3]**d
    return r
if __name__=='__main__':
    k=kap(J); q=kap(J,1); print("kappa 2-5:",k[2:]); print("X, orders 1-5:",[round((-1)**n*q[n]/factorial(n),4) for n in range(1,6)])
