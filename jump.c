// The coloring model at temperature T, by simulation, on L^3 cubes, starting from up-up-down-down, and from random colors.
// Usage: ./jump L sweeps seed T1 T2 ...
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s[2]={88172645463325252ull,1234567ull};static inline uint64_t nx(){uint64_t a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return s[1]+b;}
static inline double ru(){return (nx()>>11)*1.1102230246251565e-16;}
int L,N;int8_t*c;int*nb;int ne;typedef struct{int l;int v[3][3];double j;}X;X x[400];int*tb;
int D;static int id(int a,int b,int d){a=(a%D+D)%D;b=(b%D+D)%D;d=(d%D+D)%D;return (a/2*L*L+b/2*L+d/2)*2+(a&1);}
int d2(int*a,int*b){int r=0;for(int i=0;i<3;i++)r+=(a[i]-b[i])*(a[i]-b[i]);return r;}
int main(int ac,char**av){L=atoi(av[1]);long sw=atol(av[2]);D=2*L;N=2*L*L*L;s[1]+=atoi(av[3]);
 int O[3]={0,0,0},n[8][3],m[6][3];for(int i=0;i<8;i++)for(int j=0;j<3;j++)n[i][j]=(i>>j&1)?1:-1;for(int i=0;i<6;i++)for(int j=0;j<3;j++)m[i][j]=(i/2==j)?(i&1?2:-2):0;
 double J1=.48,J2=.067,J3=.2,K=.28,F=.028;
 #define A(l_,j_,p,q,r) {x[ne].l=l_;x[ne].j=j_;for(int z=0;z<3;z++){x[ne].v[0][z]=(p)[z];x[ne].v[1][z]=(q)[z];x[ne].v[2][z]=(r)[z];}ne++;}
 for(int i=0;i<8;i++)A(1,J1,n[i],O,O); for(int i=0;i<6;i++)A(1,J2,m[i],O,O);
 for(int i=0;i<8;i++)for(int k=0;k<6;k++)if(d2(n[i],m[k])==3)A(2,-2*J3,n[i],m[k],O);
 for(int i=0;i<8;i++)for(int k=i+1;k<8;k++)if(d2(n[i],n[k])==4)A(2,-2*J3,n[i],n[k],O);
 for(int i=0;i<8;i++)for(int k=i+1;k<8;k++)for(int a=-3;a<4;a++)for(int b=-3;b<4;b++)for(int d=-3;d<4;d++){int w[3]={a,b,d};if((a&1)!=(b&1)||(a&1)!=(d&1)||(!a&&!b&&!d))continue;
   if(d2(w,n[i])!=3||d2(w,n[k])!=3)continue; int p=d2(w,O),q=d2(n[i],n[k]);double j=0;if((p==4&&q==8)||(p==8&&q==4))j=2*K;if(p==4&&q==4)j=2*F;if(j>0)A(3,j,n[i],n[k],w);}
 int c1=0,c2=0,c3=0;for(int i=0;i<ne;i++){c1+=x[i].l==1;c2+=x[i].l==2;c3+=x[i].l==3;} if(atoi(av[3])==0)fprintf(stderr,"exchanges through an atom: %d %d %d\n",c1,c2,c3);
 tb=malloc(sizeof(int)*N*(long)ne*3);c=malloc(N);
 for(int a=0;a<D;a++)for(int b=0;b<D;b++)for(int d=0;d<D;d++)if((a&1)==(b&1)&&(a&1)==(d&1)){int q=id(a,b,d);for(int i=0;i<ne;i++)for(int z=0;z<3;z++)tb[(q*(long)ne+i)*3+z]=id(a+x[i].v[z][0],b+x[i].v[z][1],d+x[i].v[z][2]);}
 for(int ar=4;ar<ac;ar++){double T=atof(av[ar]);for(int st=0;st<2;st++){
  for(int a=0;a<D;a++)for(int b=0;b<D;b++)for(int d=0;d<D;d++)if((a&1)==(b&1)&&(a&1)==(d&1))c[id(a,b,d)]=st?(nx()>>40&1):(a%4<2);
  double Es=0,Os=0,E2=0;long cn=0;
  for(long t=0;t<sw;t++){for(int r=0;r<N;r++){int q=(int)(ru()*N);int*tt=tb+q*(long)ne*3;int me=c[q];double dE=0;
     for(int i=0;i<ne;i++,tt+=3){int a=c[tt[0]];if(x[i].l==1)dE+=a==me?-x[i].j:x[i].j;else if(x[i].l==2){if(a==c[tt[1]])dE+=a==me?-x[i].j:x[i].j;}else if(a==c[tt[1]]&&a==c[tt[2]])dE+=a==me?-x[i].j:x[i].j;}
     if(dE<=0||ru()<exp(-dE/T))c[q]^=1;}
   if(t>=sw/2&&t%5==0){double E=0;for(int q=0;q<N;q++){int*tt=tb+q*(long)ne*3;int me=c[q];for(int i=0;i<ne;i++,tt+=3){if(c[tt[0]]!=me)continue;if(x[i].l>1&&c[tt[1]]!=me)continue;if(x[i].l>2&&c[tt[2]]!=me)continue;E+=x[i].j/(x[i].l+1);}}
     double re[3]={0},im[3]={0};for(int a=0;a<D;a++)for(int b=0;b<D;b++)for(int d=0;d<D;d++)if((a&1)==(b&1)&&(a&1)==(d&1)){double g=2*c[id(a,b,d)]-1;int y[3]={a,b,d};for(int z=0;z<3;z++){re[z]+=g*cos(M_PI/2*y[z]);im[z]+=g*sin(M_PI/2*y[z]);}}
     double o=0;for(int z=0;z<3;z++){double v=sqrt((re[z]*re[z]+im[z]*im[z])*2)/N/1.0;if(v>o)o=v;} Es+=E/N;E2+=E/N*E/N;Os+=o;cn++;}}
  printf("L=%d T=%.3f %s energy %.4f heat %.2f order %.3f\n",L,T,st?"random ":"ordered",Es/cn,(E2/cn-Es/cn*Es/cn)*N/T/T,Os/cn);fflush(stdout);}}
}
