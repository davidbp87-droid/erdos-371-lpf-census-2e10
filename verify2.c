// Independent second implementation: full-array marking (no divide-out,
// no segmentation/OpenMP). lpf[m] overwritten by each prime divisor in
// increasing order, so the last write is the largest prime factor.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
static int pattern(uint64_t a,uint64_t b,uint64_t c){
 if(a>b)return b>c?0:(a>c?1:4); return a>c?2:(b>c?3:5);}
static int level(uint64_t P,uint64_t n){__uint128_t p2=(__uint128_t)P*P;int l=0;
 if(p2*p2<=n)l|=1; if(p2<=n)l|=2; if(p2*p2<=(__uint128_t)n*n*n)l|=4; return l;}
int main(int argc,char**argv){
 uint64_t X=argc>1?strtoull(argv[1],0,10):100000000ULL;
 uint64_t N=X+2; uint32_t*lpf=calloc(N+1,4); char*comp=calloc(N+1,1);
 for(uint64_t p=2;p<=N;p++)if(!comp[p]){
  if(p*p<=N)for(uint64_t j=p*p;j<=N;j+=p)comp[j]=1;
  for(uint64_t m=p;m<=N;m+=p)lpf[m]=(uint32_t)p;}
 lpf[1]=1;
 uint64_t pair=1,perm[6]={0},tie=0,joint[3][3]={{0}};
 for(uint64_t n=2;n<=X;n++){
  if(lpf[n]<lpf[n+1])pair++;
  int la=level(lpf[n],n),lb=level(lpf[n+1],n);
  for(int x=0;x<3;x++)if(la>>x&1)for(int y=0;y<3;y++)if(lb>>y&1)joint[x][y]++;
  uint64_t a=lpf[n],b=lpf[n+1],c=lpf[n+2];
  if(a==c)tie++;else perm[pattern(a,b,c)]++;}
 printf("%llu %llu [%llu %llu %llu %llu %llu %llu] %llu [[%llu %llu %llu][%llu %llu %llu][%llu %llu %llu]]\n",
  (unsigned long long)X,(unsigned long long)pair,
  (unsigned long long)perm[0],(unsigned long long)perm[1],(unsigned long long)perm[2],
  (unsigned long long)perm[3],(unsigned long long)perm[4],(unsigned long long)perm[5],
  (unsigned long long)tie,
  (unsigned long long)joint[0][0],(unsigned long long)joint[0][1],(unsigned long long)joint[0][2],
  (unsigned long long)joint[1][0],(unsigned long long)joint[1][1],(unsigned long long)joint[1][2],
  (unsigned long long)joint[2][0],(unsigned long long)joint[2][1],(unsigned long long)joint[2][2]);
 return 0;}
