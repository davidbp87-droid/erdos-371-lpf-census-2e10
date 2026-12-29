// Erdos #371 exact census to X (default 3e10): A(X)=#{1<=n<=X:P(n)<P(n+1)},
// P=largest prime factor (P(1)=1); 6 strict triple patterns; joint Dickman
// counts #{2<=n<=X:P(n)<=n^a, P(n+1)<=n^b}, a,b in {1/4,1/2,3/4} (exact
// integer tests). Segmented divide-out sieve, primes to 200000 (>sqrt(3e10+2)).
// Checkpoint after each 1e9 segment (atomic rename); --resume continues.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <omp.h>
#include <math.h>
static uint32_t primes[30000]; static int nprimes;
static void sieve_primes(void){const int LIM=200000;char*comp=calloc(LIM+1,1);
 for(int i=2;i<=LIM;i++)if(!comp[i]){primes[nprimes++]=(uint32_t)i;
  if((int64_t)i*i<=LIM)for(int j=i*i;j<=LIM;j+=i)comp[j]=1;}free(comp);}
typedef struct{uint64_t pair,perm[6],tie,joint[3][3],firstP[2],lastP[2];} BlockRes;
static int pattern(uint64_t a,uint64_t b,uint64_t c){
 if(a>b)return b>c?0:(a>c?1:4); return a>c?2:(b>c?3:5);}
// level of P wrt n: bit0 P<=n^(1/4), bit1 P<=n^(1/2), bit2 P<=n^(3/4)
static int level(uint64_t P,uint64_t n){
 __uint128_t p2=(__uint128_t)P*P; int l=0;
 if(p2*p2<=n)l|=1; if(p2<=n)l|=2; if(p2*p2<=(__uint128_t)n*n*n)l|=4; return l;}
// thresholds floor(n^e), e=1/4,1/2,3/4, exact via correction
static uint64_t thr(uint64_t n,int e){
 double v=pow((double)n,e==0?0.25:e==1?0.5:0.75); uint64_t t=(uint64_t)v;
 while(1){uint64_t u=t+1;__uint128_t u2=(__uint128_t)u*u;int le=e==0?u2*u2<=n:e==1?u2<=n:u2*u2<=(__uint128_t)n*n*n;if(!le)break;t=u;}
 while(t){__uint128_t t2=(__uint128_t)t*t;int le=e==0?t2*t2<=n:e==1?t2<=n:t2*t2<=(__uint128_t)n*n*n;if(le)break;t--;}
 return t;}
static int level_b(uint64_t P,uint64_t n,uint64_t tlo[3],uint64_t thi[3]){
 int l=0,amb=0;
 for(int e=0;e<3;e++){if(P<=tlo[e])l|=1<<e;else if(P<=thi[e])amb=1;}
 return amb?level(P,n):l;}
static uint64_t totPair,totPerm[6],totTie,totJoint[3][3];
static void checkpoint(uint64_t done){
 FILE*f=fopen("checkpoint.txt.tmp","w");
 fprintf(f,"%llu %llu %llu",(unsigned long long)done,(unsigned long long)totPair,(unsigned long long)totTie);
 for(int k=0;k<6;k++)fprintf(f," %llu",(unsigned long long)totPerm[k]);
 for(int i=0;i<3;i++)for(int j=0;j<3;j++)fprintf(f," %llu",(unsigned long long)totJoint[i][j]);
 fprintf(f,"\n");fclose(f);rename("checkpoint.txt.tmp","checkpoint.txt");}
int main(int argc,char**argv){
 uint64_t LIMIT=30000000000ULL; int resume=0;
 if(argc>1)LIMIT=strtoull(argv[1],0,10);
 if(argc>2&&!strcmp(argv[2],"--resume"))resume=1;
 if(LIMIT>30000000000ULL){fprintf(stderr,"limit>3e10 unsupported\n");return 1;}
 sieve_primes(); double t0=omp_get_wtime();
 uint64_t segStart=2; totPair=1; // n=1
 if(resume){FILE*f=fopen("checkpoint.txt","r");
  if(f){unsigned long long d;int ok=fscanf(f,"%llu %llu %llu",&d,&totPair,&totTie)==3;
   for(int k=0;k<6;k++)ok&=fscanf(f,"%llu",&totPerm[k])==1;
   for(int i=0;i<3;i++)for(int j=0;j<3;j++)ok&=fscanf(f,"%llu",&totJoint[i][j])==1;
   fclose(f); if(ok&&d>=2&&d<LIMIT){segStart=d+1;printf("resumed after %llu\n",(unsigned long long)d);}}}
 const uint64_t BLOCK=1ULL<<19, SEG=1000000000ULL;
 printf("limit=%llu threads=%d primes=%d\n",(unsigned long long)LIMIT,omp_get_max_threads(),nprimes);
 printf("X pair_inc perm[a>b>c,a>c>b,b>a>c,b>c>a,c>a>b,c>b>a] tie joint[a][b] a,b=1/4,1/2,3/4\n");
 while(segStart<=LIMIT){
  uint64_t segEnd=segStart+SEG-1; if(segEnd>LIMIT)segEnd=LIMIT;
  // also stop at decades for anchors
  for(uint64_t x=10;x<=LIMIT;x*=10){if(x>=segStart&&x<segEnd)segEnd=x; if(x>LIMIT/10)break;}
  uint64_t lo=segStart,hi=segEnd+2;
  uint64_t nblocks=(hi-lo+1+BLOCK-1)/BLOCK;
  BlockRes*res=calloc(nblocks,sizeof(BlockRes));
  #pragma omp parallel
  {int tid=omp_get_thread_num(),nt=omp_get_num_threads();
   uint64_t b0=nblocks*tid/nt,b1=nblocks*(tid+1)/nt;
   if(b0<b1){uint64_t chunkLo=lo+b0*BLOCK;
    uint64_t*rem=malloc(BLOCK*8),*lpf=malloc(BLOCK*8);
    uint32_t*off=malloc(nprimes*4);
    for(int i=0;i<nprimes;i++){uint32_t p=primes[i];uint64_t r=chunkLo%p;off[i]=r?p-r:0;}
    for(uint64_t b=b0;b<b1;b++){uint64_t L=lo+b*BLOCK,R=L+BLOCK-1;if(R>hi)R=hi;
     uint64_t sz=R-L+1;
     for(uint64_t i=0;i<sz;i++){rem[i]=L+i;lpf[i]=1;}
     {uint64_t j=off[0];for(;j<sz;j+=2){rem[j]>>=__builtin_ctzll(rem[j]);lpf[j]=2;}off[0]=j-sz;}
     for(int i=1;i<nprimes;i++){uint32_t p=primes[i];uint64_t j=off[i];
      for(;j<sz;j+=p){uint64_t m=rem[j]/p;while(m%p==0)m/=p;rem[j]=m;lpf[j]=p;}
      off[i]=j-sz;}
     for(uint64_t i=0;i<sz;i++)if(rem[i]>1)lpf[i]=rem[i];
     BlockRes*br=&res[b];
     uint64_t tlo[3],thi[3]; for(int e=0;e<3;e++){tlo[e]=thr(L,e);thi[e]=thr(R,e);}
     br->firstP[0]=lpf[0];br->firstP[1]=sz>1?lpf[1]:0;
     br->lastP[0]=sz>1?lpf[sz-2]:0;br->lastP[1]=lpf[sz-1];
     for(uint64_t i=0;i<sz;i++){uint64_t n=L+i;if(n>segEnd)break;
      if(i+1<sz){if(lpf[i]<lpf[i+1])br->pair++;
       int la=level_b(lpf[i],n,tlo,thi),lb=level_b(lpf[i+1],n,tlo,thi);
       for(int x=0;x<3;x++)if(la>>x&1)for(int y=0;y<3;y++)if(lb>>y&1)br->joint[x][y]++;}
      if(i+2<sz){uint64_t a=lpf[i],bb=lpf[i+1],c=lpf[i+2];
       if(a==c)br->tie++;else br->perm[pattern(a,bb,c)]++;}}
    }
    free(rem);free(lpf);free(off);}}
  for(uint64_t b=0;b<nblocks;b++){BlockRes*br=&res[b];
   uint64_t L=lo+b*BLOCK,R=L+BLOCK-1;if(R>hi)R=hi;uint64_t sz=R-L+1;
   totPair+=br->pair;totTie+=br->tie;
   for(int k=0;k<6;k++)totPerm[k]+=br->perm[k];
   for(int i=0;i<3;i++)for(int j=0;j<3;j++)totJoint[i][j]+=br->joint[i][j];
   if(b+1<nblocks){
    // boundary n=R (pair+joint) and triples starting R-1,R
    if(R<=segEnd){uint64_t a=br->lastP[1],bb=res[b+1].firstP[0];
     if(a<bb)totPair++;
     int la=level(a,R),lb=level(bb,R);
     for(int x=0;x<3;x++)if(la>>x&1)for(int y=0;y<3;y++)if(lb>>y&1)totJoint[x][y]++;}
    struct{uint64_t n,a,bb,c;}bd[2];int nbd=0;
    if(sz>=2&&R-1<=segEnd)bd[nbd++]=(typeof(bd[0])){R-1,br->lastP[0],br->lastP[1],res[b+1].firstP[0]};
    if(R<=segEnd)bd[nbd++]=(typeof(bd[0])){R,br->lastP[1],res[b+1].firstP[0],res[b+1].firstP[1]};
    for(int t=0;t<nbd;t++){if(bd[t].a==bd[t].c)totTie++;
     else totPerm[pattern(bd[t].a,bd[t].bb,bd[t].c)]++;}}}
  free(res);
  printf("%llu %llu [%llu %llu %llu %llu %llu %llu] %llu [[%llu %llu %llu][%llu %llu %llu][%llu %llu %llu]] elapsed=%.1f\n",
   (unsigned long long)segEnd,(unsigned long long)totPair,
   (unsigned long long)totPerm[0],(unsigned long long)totPerm[1],(unsigned long long)totPerm[2],
   (unsigned long long)totPerm[3],(unsigned long long)totPerm[4],(unsigned long long)totPerm[5],
   (unsigned long long)totTie,
   (unsigned long long)totJoint[0][0],(unsigned long long)totJoint[0][1],(unsigned long long)totJoint[0][2],
   (unsigned long long)totJoint[1][0],(unsigned long long)totJoint[1][1],(unsigned long long)totJoint[1][2],
   (unsigned long long)totJoint[2][0],(unsigned long long)totJoint[2][1],(unsigned long long)totJoint[2][2],
   omp_get_wtime()-t0);
  fflush(stdout); checkpoint(segEnd); segStart=segEnd+1;
 }
 return 0;}
