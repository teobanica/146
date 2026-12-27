// Cumulants of the energy of solid helium-3 on the bcc lattice, by counting connected sets of exchanges.
// H = j1*sum(nn swaps) + j2*sum(2nn swaps) + KP*sum(planar 4-cycles) + KF*sum(folded 4-cycles), both directions for the 4-cycles.
// Here a 4-cycle and its inverse are counted together, which gives fewer sets.
// Usage: ./count order types [root] [piece] [atoms], where types is a mask: 1 nn, 2 2nn, 4 planar, 8 folded.
// With root=0,1,2,3 only the sets containing a given exchange of that type are counted, and the 4 results must be added.
// With piece=1 (and root=-1) the crystal is replaced by a piece of it, having at most 15 atoms, for comparison with exact.py.
// Output: order, powers of a,b,K,F, coefficient in the cumulant, and coefficient of h^2/2 in the cumulant with a field.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef unsigned __int128 K;
#define B 48
#define NS (B*B*B)
int ORD,MASK;
typedef struct{int l,t;int s[4];}G; G g[64]; int ng=0;            // generators up to translation, sites as offsets
static inline int id(int x,int y,int z){return (x*B+y)*B+z;}
int inc[4096],incg[4096],ninc=0;                                    // generators through a site: (generator, shift)
typedef struct{double a,b;}D;                                       // value and coefficient of h^2/2
static inline D mul(D x,D y){D r={x.a*y.a,x.a*y.b+x.b*y.a};return r;}
// cumulant of an ordered tuple of permutations of 16 labels
static D tuple(int n,const unsigned char p[][16],int m){
  D w[32],k[32]; unsigned char q[32][16]; for(int i=0;i<m;i++)q[0][i]=i;
  w[0].a=1;w[0].b=0;
  for(int S=1;S<(1<<n);S++){int h=31-__builtin_clz(S),R=S^(1<<h); for(int i=0;i<m;i++)q[S][i]=q[R][p[h][i]];
    int seen=0;double a=1,b=0; for(int i=0;i<m;i++)if(!(seen>>i&1)){int l=0,j=i;while(!(seen>>j&1)){seen|=1<<j;j=q[S][j];l++;} a*=1./(1<<(l-1)); b+=l*(l-1);}
    w[S].a=a;w[S].b=a*b;}
  for(int S=1;S<(1<<n);S++){int f=S&-S,R=S^f; D x=w[S]; for(int T=(R-1)&R;R;T=(T-1)&R){D y=mul(k[T|f],w[R^T]);x.a-=y.a;x.b-=y.b;if(!T)break;} k[S]=x;}
  return k[(1<<n)-1];}
// all multiplicities of a set of k generators, up to order ORD
typedef struct{int cnt;int mult[70];D v[70];}Val; 
int comps[6][70][5],nc[6];
static void mkcomps(){for(int k=1;k<=5;k++){nc[k]=0;int m[5]={1,1,1,1,1};
  int lim=ORD; for(int c=0;c<3125;c++){int x=c,s=0;for(int i=0;i<k;i++){m[i]=1+x%5;x/=5;s+=m[i];} if(x)continue; if(s<=lim){memcpy(comps[k][nc[k]],m,sizeof m);nc[k]++;}}}}
static D sym(int n,int*sq,const unsigned char p[][16],int m,int*mu,int k,int*len){ // sum over distinct orders, first one fixed, times n
  int perm[5]={0,1,2,3,4};D r={0,0};unsigned char t[5][16];int c[5]={0};
  int a[4];int N=n-1;for(int i=0;i<N;i++)a[i]=i+1;
  // Heap's algorithm
  #define EV {int w[5],f4=-1,no=0,ps[5];int lq=0;while(lq<n&&len[sq[lq]]!=4)lq++;w[0]=sq[0];for(int i=0;i<N;i++)w[i+1]=sq[a[i]];for(int i=0;i<n;i++)if(len[w[i]]==4){if((i?a[i-1]:0)==lq)f4=i;else ps[no++]=i;}\
    for(int o=0;o<(1<<no);o++){int rv[5]={0};for(int i=0;i<no;i++)rv[ps[i]]=o>>i&1;for(int i=0;i<n;i++)memcpy(t[i],p[w[i]+(rv[i]?5:0)],16);\
    D x=tuple(n,(const unsigned char(*)[16])t,m);double z=f4<0?1:2;r.a+=z*x.a;r.b+=z*x.b;}}
  EV; int i=0;while(i<N){if(c[i]<i){int u=(i%2)?c[i]:0,z=a[u];a[u]=a[i];a[i]=z;EV;c[i]++;i=0;}else{c[i]=0;i++;}}
  double f=n;for(int j=0;j<k;j++)for(int q=2;q<=mu[j];q++)f/=q; r.a*=f;r.b*=f;return r;}
// hash table
#define HB 25
typedef struct{K key;int off;}H; H*ht; D*pool;long np=0,cap=0,nk=0;
static D* val(K key,int k,int lab[][4],int*len,int m){
  uint64_t h=(uint64_t)key*0x9E3779B97F4A7C15ull^(uint64_t)(key>>64)*0xC2B2AE3D27D4EB4Full;h^=h>>29;h*=0xBF58476D1CE4E5B9ull;h>>=64-HB;
  while(ht[h].off>=0){if(ht[h].key==key)return pool+ht[h].off;h=(h+1)&((1<<HB)-1);}
  if(++nk>(1l<<HB)*0.8){fprintf(stderr,"table full\n");exit(1);}
  if(np+nc[k]>cap){cap=cap*2+1000000;pool=realloc(pool,cap*sizeof(D));}
  unsigned char p[10][16];for(int i=0;i<k;i++){for(int j=0;j<16;j++)p[i][j]=p[i+5][j]=j;for(int j=0;j<len[i];j++){p[i][lab[i][j]]=lab[i][(j+1)%len[i]];p[i+5][lab[i][(j+1)%len[i]]]=lab[i][j];}}
  ht[h].key=key;ht[h].off=np;
  for(int c=0;c<nc[k];c++){int sq[5],n=0;for(int i=0;i<k;i++)for(int j=0;j<comps[k][c][i];j++)sq[n++]=i; pool[np++]=sym(n,sq,p,m,comps[k][c],k,len);}
  return pool+ht[h].off;}
double res[6][6][6][6][6][2];                                       // [n][e1][e2][eP] , eF=n-others
int ss[5][4],sl[5],st[5];
static unsigned char lb[NS];                                        // label+1 of a site
static inline uint64_t mx(uint64_t x){x^=x>>32;x*=0xd6e8feb86659fd93ull;x^=x>>32;x*=0xd6e8feb86659fd93ull;x^=x>>32;return x;}
static void eval(int k,double wt){ // the patterns are sorted by using hashes of the sites, so that equal patterns get usually equal keys
  int L0[5][4],m=0,used[20];uint64_t h[20],e[20],gh[5];
  for(int i=0;i<k;i++)for(int j=0;j<sl[i];j++){int s=ss[i][j];if(!lb[s]){used[m]=s;h[m]=1;lb[s]=++m;}L0[i][j]=lb[s]-1;}
  for(int i=0;i<m;i++)lb[used[i]]=0;
  for(int r=0;r<4;r++){for(int i=0;i<m;i++)e[i]=mx(h[i]+7);
    for(int i=0;i<k;i++){if(sl[i]==2)gh[i]=mx(h[L0[i][0]]+h[L0[i][1]]+(h[L0[i][0]]^h[L0[i][1]])*5+11);
      else{uint64_t x=0;for(int j=0;j<4;j++)x+=mx(h[L0[i][j]]*3+(h[L0[i][(j+1)&3]]+h[L0[i][(j+3)&3]])*0x9E3779B97F4A7C15ull+h[L0[i][(j+2)&3]]*0xC2B2AE3D27D4EB4Full);gh[i]=mx(x+5);}}
    if(r==3)break;
    for(int i=0;i<k;i++)for(int j=0;j<sl[i];j++){int a=L0[i][j];if(sl[i]==2)e[a]+=mx(gh[i]+h[L0[i][1-j]]*9);else e[a]+=mx(gh[i]+(h[L0[i][(j+1)&3]]+h[L0[i][(j+3)&3]])*9+h[L0[i][(j+2)&3]]*0x94D049BB133111EBull);}
    for(int i=0;i<m;i++)h[i]=mx(e[i]);}
  int o[5];for(int i=0;i<k;i++){int j=i;while(j>0&&gh[o[j-1]]>gh[i]){o[j]=o[j-1];j--;}o[j]=i;}
  int lab[5][4],len[5],nl[20],M=0;K key=0;for(int i=0;i<m;i++)nl[i]=-1;
  for(int u=0;u<k;u++){int i=o[u],l=sl[i],b=0;len[u]=l;
    #define KY(r) (h[L0[i][(r)%l]]>>8<<1|(nl[L0[i][(r)%l]]<0))
    int bd=1; for(int d=1;d<=(l==4?3:1);d+=2)for(int r=0;r<l;r++)for(int j=0;j<l;j++){uint64_t x=KY(r+d*j),y=KY(b+bd*j);if(x!=y){if(x<y){b=r;bd=d;}break;}
      int X=nl[L0[i][(r+d*j)%l]],Y=nl[L0[i][(b+bd*j)%l]];if(X!=Y){if(X>Y){b=r;bd=d;}break;}}
    for(int j=0;j<l;j++){int q=L0[i][(b+bd*j)%l];if(nl[q]<0)nl[q]=M++;lab[u][j]=nl[q];}
    for(int j=l;j<4;j++)lab[u][j]=lab[u][1]; for(int j=0;j<4;j++)key=key<<4|lab[u][j];}
  key|=(K)k<<100;
  D*v=val(key,k,lab,len,m);
  for(int c=0;c<nc[k];c++){int e[4]={0},n=0;for(int i=0;i<k;i++){e[st[o[i]]]+=comps[k][c][i];n+=comps[k][c][i];}
    res[n][e[0]][e[1]][e[2]][e[3]][0]+=wt*v[c].a/k;res[n][e[0]][e[1]][e[2]][e[3]][1]+=wt*v[c].b/k;}}
// connected sets containing the root, each one once
static unsigned char *seen; typedef struct{int g,s;}N_; static N_ *un[6];
static unsigned char *al=0; static int okg(int a,int s){if(!al)return 1;for(int j=0;j<g[a].l;j++)if(!al[s+g[a].s[j]])return 0;return 1;}
static inline long gi(int a,int s){return (long)a*NS+s;}
long long cntsets[6];
static void push(int k,int a,int s){st[k]=g[a].t;sl[k]=g[a].l;for(int j=0;j<g[a].l;j++)ss[k][j]=s+g[a].s[j];}
static void rec(int k,int nu,double wt){ // k chosen, un[k] has nu untried
  if(k==ORD)return;
  while(nu>0){N_ x=un[k][--nu]; push(k,x.g,x.s); cntsets[k+1]++; eval(k+1,wt);
    if(k+1<ORD){memcpy(un[k+1],un[k],nu*sizeof(N_));int m=nu,m0=nu;
      for(int j=0;j<sl[k];j++){int s=ss[k][j];for(int q=0;q<ninc;q++){int a=incg[q],b=s+inc[q];long z=gi(a,b);if(!seen[z]&&okg(a,b)){seen[z]=1;un[k+1][m].g=a;un[k+1][m++].s=b;}}}
      N_ *nw=malloc((m-m0)*sizeof(N_)+8);int nn=m-m0;memcpy(nw,un[k+1]+m0,nn*sizeof(N_));
      rec(k+1,m,wt); for(int i=0;i<nn;i++)seen[gi(nw[i].g,nw[i].s)]=0; free(nw);}}}
static void addg(int t,int l,int c[][3]){for(int i=0;i<ng;i++)if(g[i].l==l&&g[i].t==t){ // same up to translation and rotation of the cycle?
    for(int r=0;r<l;r++){int ok=1;for(int j=0;j<l&&ok;j++){int o=id(c[(j+r)%l][0],c[(j+r)%l][1],c[(j+r)%l][2])-id(c[r][0],c[r][1],c[r][2]);if(o!=g[i].s[j]-g[i].s[0])ok=0;}if(ok)return;
      ok=1;for(int j=0;j<l&&ok;j++){int q=(r+l-j)%l,o=id(c[q][0],c[q][1],c[q][2])-id(c[r][0],c[r][1],c[r][2]);if(o!=g[i].s[j]-g[i].s[0])ok=0;}if(ok)return;}}
  g[ng].l=l;g[ng].t=t;for(int j=0;j<l;j++)g[ng].s[j]=id(c[j][0],c[j][1],c[j][2])-id(c[0][0],c[0][1],c[0][2]);ng++;}
int main(int ac,char**av){ORD=atoi(av[1]);MASK=atoi(av[2]);int only=ac>3?atoi(av[3]):-1;
  int nn[8][3];for(int i=0;i<8;i++)for(int j=0;j<3;j++)nn[i][j]=(i>>j&1)?1:-1;
  if(MASK&1)for(int i=0;i<8;i++){int c[2][3]={{0,0,0},{nn[i][0],nn[i][1],nn[i][2]}};addg(0,2,c);}
  for(int d=0;d<3;d++){int s[3]={0,0,0};s[d]=2;if(MASK&2){int c[2][3]={{0,0,0},{s[0],s[1],s[2]}};addg(1,2,c);}
    for(int i=0;i<8;i++)for(int j=0;j<8;j++)if(i!=j&&nn[i][d]==1&&nn[j][d]==1){int r=0;for(int q=0;q<3;q++)r+=(nn[i][q]-nn[j][q])*(nn[i][q]-nn[j][q]);
      int c[4][3];for(int q=0;q<3;q++){c[0][q]=0;c[1][q]=nn[i][q];c[2][q]=s[q];c[3][q]=nn[j][q];} if(r==8&&(MASK&4))addg(2,4,c); if(r==4&&(MASK&8))addg(3,4,c);}}
  int per[4]={0};for(int i=0;i<ng;i++)per[g[i].t]++; fprintf(stderr,"generators per site %d %d %d %d\n",per[0],per[1],per[2],per[3]);
  for(int i=0;i<ng;i++)for(int j=0;j<g[i].l;j++){incg[ninc]=i;inc[ninc++]=-g[i].s[j];}
  mkcomps();ht=malloc(sizeof(H)<<HB);for(long i=0;i<(1l<<HB);i++)ht[i].off=-1; seen=calloc((long)ng*NS,1);for(int i=0;i<6;i++)un[i]=malloc(sizeof(N_)*200000);
  int c0=id(B/2,B/2,B/2),done=0;
  if(ac>4){ // finite piece of the crystal: the cube with its center, and the 6 centers around
    al=calloc(NS,1);int R[15][3],n=0;for(int i=0;i<8;i++){for(int j=0;j<3;j++)R[n][j]=nn[i][j];n++;}for(int j=0;j<3;j++)R[n][j]=0;n++;
    for(int d=0;d<3;d++)for(int e=-1;e<2;e+=2){for(int j=0;j<3;j++)R[n][j]=0;R[n++][d]=2*e;} if(ac>5)n=atoi(av[5]);for(int i=0;i<n;i++)al[c0+id(R[i][0],R[i][1],R[i][2])]=1;
    for(int i=0;i<ng;i++)for(int s=0;s<NS;s++){int in=1;for(int j=0;j<g[i].l;j++){int q=s+g[i].s[j];if(q<0||q>=NS||!al[q])in=0;}if(!in)continue;
      push(0,i,s);cntsets[1]++;eval(1,1.);seen[gi(i,s)]=1;int m=0;
      for(int j=0;j<sl[0];j++)for(int q=0;q<ninc;q++){int a=incg[q],b=ss[0][j]+inc[q];if(!seen[gi(a,b)]&&okg(a,b)){seen[gi(a,b)]=1;un[1][m].g=a;un[1][m++].s=b;}}
      N_*sv=malloc(m*sizeof(N_)+8);memcpy(sv,un[1],m*sizeof(N_));rec(1,m,1.);for(int j=0;j<m;j++)seen[gi(sv[j].g,sv[j].s)]=0;seen[gi(i,s)]=0;free(sv);}
  } else
  for(int i=0;i<ng;i++){if(done>>g[i].t&1)continue;done|=1<<g[i].t;if(only>=0&&g[i].t!=only)continue;
    push(0,i,c0);double wt=per[g[i].t];cntsets[1]++;eval(1,wt);seen[gi(i,c0)]=1;int m=0;
    for(int j=0;j<sl[0];j++)for(int q=0;q<ninc;q++){int a=incg[q],b=ss[0][j]+inc[q];if(!seen[gi(a,b)]&&okg(a,b)){seen[gi(a,b)]=1;un[1][m].g=a;un[1][m++].s=b;}}
    N_*sv=malloc(m*sizeof(N_)+8);memcpy(sv,un[1],m*sizeof(N_));rec(1,m,wt);for(int j=0;j<m;j++)seen[gi(sv[j].g,sv[j].s)]=0;seen[gi(i,c0)]=0;free(sv);}
  fprintf(stderr,"sets %lld %lld %lld %lld %lld keys %ld\n",cntsets[1],cntsets[2],cntsets[3],cntsets[4],cntsets[5],nk);
  for(int n=1;n<=ORD;n++)for(int a=0;a<=n;a++)for(int b=0;a+b<=n;b++)for(int c=0;a+b+c<=n;c++){double*r=res[n][a][b][c][n-a-b-c];if(r[0]!=0||r[1]!=0)printf("%d %d %d %d %d %.15g %.15g\n",n,a,b,c,n-a-b-c,r[0],r[1]);}
}
