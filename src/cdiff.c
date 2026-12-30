/* c-differential census of power functions x^d over GF(p^n).
   Usage: ./cdiff P N   (build: gcc -O2 -o cdiff cdiff.c)
   For every cyclotomic class of d (d -> p*d mod q-1, 1<=d<=q-2) and every c in GF(q)\{0,1}
   it computes Delta_c = max(max_b #{x:(x+1)^d - c x^d = b}, gcd(d,q-1)).
   Output: lines "d=.. cl=.. g=.. nPcN=.. nAPcN=.. minD=.." for classes having a PcN or APcN c,
   then "DONE ...". Memory: 2*q*q bytes (q <= ~7000). */
#include <stdio.h>
#include <stdlib.h>
int p,n,q; int *ex,*lg,*inc; unsigned short *sb;
int gcd(int a,int b){return b?gcd(b,a%b):a;}
int main(int ac,char**av){p=atoi(av[1]);n=atoi(av[2]);q=1;for(int i=0;i<n;i++)q*=p;
ex=malloc(4*q);lg=malloc(4*q);inc=malloc(4*q);sb=malloc(2L*q*q);
int co[16];int found=0;long tot=q;
for(long m=0;m<tot&&!found;m++){long t=m;for(int i=0;i<n;i++){co[i]=t%p;t/=p;}
 if(co[0]==0)continue;int cur[16]={0};cur[0]=1;int ok=1;
 for(int k=0;k<q-1;k++){int e=0,pw=1;for(int i=0;i<n;i++){e+=cur[i]*pw;pw*=p;}
  if(k>0&&e==1){ok=0;break;} ex[k]=e;
  int top=cur[n-1];for(int i=n-1;i>0;i--)cur[i]=cur[i-1];cur[0]=0;
  for(int i=0;i<n;i++)cur[i]=((cur[i]-top*co[i])%p+p)%p;}
 if(ok){int e=0,pw=1;for(int i=0;i<n;i++){e+=cur[i]*pw;pw*=p;} if(e==1)found=1;}}
if(!found){printf("noprim\n");return 1;}
for(int k=0;k<q-1;k++)lg[ex[k]]=k; lg[0]=0;
for(int x=0;x<q;x++)inc[x]=x-x%p+(x%p+1)%p;
for(int a=0;a<q;a++)for(int b=0;b<q;b++){int r=0,pw=1,aa=a,bb=b;for(int i=0;i<n;i++){r+=(((aa%p)-(bb%p)+p)%p)*pw;pw*=p;aa/=p;bb/=p;}sb[(long)a*q+b]=r;}
char*vis=calloc(q,1);int*P=malloc(4*q);int*cnt=malloc(4*q);
int ncl=0,npc=0,nap=0,gmin=99;
for(int d=1;d<q-1;d++){if(vis[d])continue;int e=d,cl=0;do{vis[e]=1;cl++;e=(int)(((long)e*p)%(q-1));}while(e!=d);
 ncl++;int g=gcd(d,q-1);P[0]=0;for(int x=1;x<q;x++)P[x]=ex[(int)(((long)lg[x]*d)%(q-1))];
 int n1=0,n2=0,mn=99;
 for(int c=2;c<q;c++){for(int i=0;i<q;i++)cnt[i]=0;int lc=lg[c],mx=0;
  for(int x=0;x<q;x++){int y=P[x];int cy=y?ex[(lc+lg[y])%(q-1)]:0;int v=sb[(long)P[inc[x]]*q+cy];if(++cnt[v]>mx)mx=cnt[v];}
  if(g>mx)mx=g; if(mx==1)n1++; if(mx==2)n2++; if(mx<mn)mn=mx;}
 if(n1)npc++; if(n2)nap++; if(mn<gmin)gmin=mn;
 if(n1||n2)printf("d=%d cl=%d g=%d nPcN=%d nAPcN=%d minD=%d\n",d,cl,g,n1,n2,mn);fflush(stdout);}
printf("DONE p=%d n=%d q=%d classes=%d withPcN=%d withAPcN=%d minDelta=%d\n",p,n,q,ncl,npc,nap,gmin);return 0;}
