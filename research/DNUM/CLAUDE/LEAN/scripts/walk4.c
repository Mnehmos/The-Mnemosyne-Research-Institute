/* ||A^2 C_N||^2 = sum_H p(H)^2, p(H) = #{K : C->K->H}, 2-switch graph on labeled 2-regular simple graphs.
   Zobrist hashing with two independent 64-bit keys (128-bit fingerprint). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#define MAXN 128
static int N; static int nb[MAXN][2];
static uint64_t k1[MAXN][MAXN], k2[MAXN][MAXN];
static uint64_t rng=88172645463325252ULL; static uint64_t rnd(){rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;return rng;}
static int adj(int u,int v){return nb[u][0]==v||nb[u][1]==v;}
static void rep(int u,int old,int nw){ if(nb[u][0]==old) nb[u][0]=nw; else nb[u][1]=nw; }
/* table */
static uint64_t *T1,*T2; static uint32_t *Tc; static size_t TS;
static void ins(uint64_t h1,uint64_t h2){ size_t i=h1&(TS-1); while(Tc[i]){ if(T1[i]==h1&&T2[i]==h2){Tc[i]++;return;} i=(i+1)&(TS-1);} T1[i]=h1;T2[i]=h2;Tc[i]=1; }
typedef void (*cb)(uint64_t,uint64_t,int,int,int,int,int,int,int,int);
/* enumerate switches of current graph; for each, apply, call f, undo */
static long deg_count;
static void each_switch(uint64_t h1,uint64_t h2,int depth);
static void visit(uint64_t h1,uint64_t h2,int depth){ if(depth==0){ ins(h1,h2); } else each_switch(h1,h2,depth-1); }
static void each_switch(uint64_t h1,uint64_t h2,int depth){
  int ea[MAXN],eb[MAXN],m=0;
  for(int u=0;u<N;u++) for(int t=0;t<2;t++){int v=nb[u][t]; if(u<v){ea[m]=u;eb[m]=v;m++;}}
  for(int i=0;i<m;i++) for(int j=i+1;j<m;j++){
    int a=ea[i],b=eb[i],c=ea[j],d=eb[j];
    if(a==c||a==d||b==c||b==d) continue;
    for(int r=0;r<2;r++){
      int p1=a,q1=(r?d:c),p2=b,q2=(r?c:d);   /* new edges {p1,q1},{p2,q2} */
      if(adj(p1,q1)||adj(p2,q2)) continue;
      uint64_t g1=h1^k1[a][b]^k1[c][d]^k1[p1][q1]^k1[p2][q2], g2=h2^k2[a][b]^k2[c][d]^k2[p1][q1]^k2[p2][q2];
      /* apply: a-b, c-d removed; p1-q1, p2-q2 added. a=p1, b=p2. */
      rep(a,b,q1); rep(b,a,q2); rep(c,d,(r?b:a)); rep(d,c,(r?a:b));
      if(depth==1) deg_count++;
      visit(g1,g2,depth);
      rep(a,q1,b); rep(b,q2,a); rep(c,(r?b:a),d); rep(d,(r?a:b),c);
    }
  }
}
int main(int argc,char**argv){
  N=atoi(argv[1]);
  for(int u=0;u<MAXN;u++)for(int v=u;v<MAXN;v++){k1[u][v]=k1[v][u]=rnd();k2[u][v]=k2[v][u]=rnd();}
  for(int i=0;i<N;i++){nb[i][0]=(i+N-1)%N; nb[i][1]=(i+1)%N;}
  TS=1; while(TS< (size_t)8*N*N*N*N/2+1024) TS<<=1;
  T1=calloc(TS,8);T2=calloc(TS,8);Tc=calloc(TS,4);
  uint64_t h1=0,h2=0; for(int i=0;i<N;i++){int j=(i+1)%N; h1^=k1[i][j]; h2^=k2[i][j];}
  deg_count=0; each_switch(h1,h2,1);   /* depth 1: two switch levels, insert H */
  unsigned long long S=0; long distinct=0; unsigned maxp=0, pC=0;
  for(size_t i=0;i<TS;i++) if(Tc[i]){ S+=(unsigned long long)Tc[i]*Tc[i]; distinct++; if(T1[i]==h1&&T2[i]==h2) pC=Tc[i]; else if(Tc[i]>maxp) maxp=Tc[i]; }
  long long n=N; long long f=3*n*n*n*n-20*n*n*n+31*n*n-8*n;
  printf("%d deg=%ld S=%llu formula=%lld diff=%lld pC=%u maxp_nonreturn=%u distinctH=%ld\n",N,deg_count,S,f,(long long)S-f,pC,maxp,distinct);
  return 0;
}
