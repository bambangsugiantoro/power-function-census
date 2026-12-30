#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int P,n,q,m,PL,PH;
static int *ex,*lg,*pw,*inc,*cnt,*hist;
static unsigned short *Tlo,*Thi;
static int dsub(int a,int b,int k){int r=0,p=1,i;for(i=0;i<k;i++){r+=((a%P-b%P+P)%P)*p;a/=P;b/=P;p*=P;}return r;}
static inline int sub(int u,int v){return Tlo[(u%PL)*PL+(v%PL)]+PL*Thi[(u/PL)*PH+(v/PL)];}
static int gcd(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}
int main(int argc,char**argv){
 P=atoi(argv[1]);n=atoi(argv[2]);int maxD=atoi(argv[3]);int i,k;
 q=1;for(i=0;i<n;i++)q*=P;m=q-1;
 int hl=(n+1)/2,hh=n-hl;PL=1;for(i=0;i<hl;i++)PL*=P;PH=1;for(i=0;i<hh;i++)PH*=P;
 Tlo=malloc(sizeof(unsigned short)*PL*PL);Thi=malloc(sizeof(unsigned short)*PH*PH);
 for(i=0;i<PL;i++)for(k=0;k<PL;k++)Tlo[i*PL+k]=dsub(i,k,hl);
 for(i=0;i<PH;i++)for(k=0;k<PH;k++)Thi[i*PH+k]=dsub(i,k,hh);
 ex=malloc(sizeof(int)*q);lg=calloc(q,sizeof(int));
 int c[32],cur[32];long code;int found=0;
 for(code=0;code<q&&!found;code++){
  long t=code;for(i=0;i<n;i++){c[i]=t%P;t/=P;}
  if(c[0]==0)continue;
  memset(cur,0,sizeof(cur));cur[0]=1;int ok=1;
  for(k=0;k<m;k++){
   int v=0,p=1;for(i=0;i<n;i++){v+=cur[i]*p;p*=P;}ex[k]=v;
   int top=cur[n-1];for(i=n-1;i>0;i--)cur[i]=cur[i-1];cur[0]=0;
   if(top)for(i=0;i<n;i++)cur[i]=(cur[i]+top*c[i])%P;
   int one=(cur[0]==1);for(i=1;i<n&&one;i++)if(cur[i])one=0;
   if(one&&k<m-1){ok=0;break;}
  }
  if(ok){int one=(cur[0]==1);for(i=1;i<n&&one;i++)if(cur[i])one=0;if(one)found=1;}
 }
 if(!found){printf("no primitive poly\n");return 1;}
 for(k=0;k<m;k++)lg[ex[k]]=k;
 pw=calloc(q,sizeof(int));inc=malloc(sizeof(int)*q);cnt=malloc(sizeof(int)*q);hist=malloc(sizeof(int)*(q+2));
 for(i=0;i<q;i++)inc[i]=(i/P)*P+((i%P)+1)%P;
 char*vis=calloc(m+1,1);long ncls=0;
 long *dd=calloc(q+2,sizeof(long));
 printf("p=%d n=%d q=%d\n",P,n,q);
 for(int d=1;d<m;d++){
  if(vis[d])continue;
  int cl=0;long e=d;while(!vis[e]){vis[e]=1;cl++;e=(e*P)%m;}
  ncls++;
  for(i=1;i<q;i++)pw[i]=ex[(int)(((long)d*lg[i])%m)];
  pw[0]=0;
  memset(cnt,0,sizeof(int)*q);
  for(i=0;i<q;i++)cnt[sub(pw[inc[i]],pw[i])]++;
  int D=0;for(i=0;i<q;i++)if(cnt[i]>D)D=cnt[i];
  dd[D]++;
  if(D<=maxD){
   memset(hist,0,sizeof(int)*(D+2));
   for(i=0;i<q;i++)hist[cnt[i]]++;
   printf("d=%d gcd=%d clen=%d Delta=%d spec:",d,gcd(d,m),cl,D);
   for(k=0;k<=D;k++)if(hist[k])printf(" %d:%d",k,hist[k]);
   printf("\n");fflush(stdout);
  }
 }
 printf("classes=%ld Delta-distribution(small):",ncls);
 for(i=1;i<=40;i++)if(dd[i])printf(" %d:%ld",i,dd[i]);
 printf("\nDONE p=%d n=%d\n",P,n);return 0;}
