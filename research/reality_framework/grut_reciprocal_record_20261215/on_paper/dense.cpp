// rank of a system mod p, unknowns in the order given; prints the rank and how many of the last `few` unknowns stay free. Blocks of 48 pivots, exact products by fused multiply-add
#include <cstdio>
#include <vector>
#include <cmath>
#include <algorithm>
using namespace std;typedef double d;const d P=2147483629.,I=1/P;
static inline d mm(d a,d b){d h=a*b,l=fma(a,b,-h),q=floor(h*I);d r=fma(-q,P,h)+l;return r;}static inline d fix(d r){return r<0?r+P:r>=P?r-P:r;}
d pw(d a,unsigned long e){d r=1;for(;e;e>>=1,a=fix(mm(a,a)))if(e&1)r=fix(mm(r,a));return r;}
int main(){int n,m,few;if(scanf("%d %d %d",&n,&m,&few)!=3)return 1;vector<d> A((size_t)n*m,0.);int r,c;long long v;while(scanf("%d %d %lld",&r,&c,&v)==3)A[(size_t)r*m+c]=fix(A[(size_t)r*m+c]+(d)v);vector<d*> R(n);for(int i=0;i<n;i++)R[i]=&A[(size_t)i*m];
 int row=0,late=0,j=0;const int B=48;while(j<m&&row<n){int top=row,j0=j;vector<int> pc;// pivots of this block, found on columns j0..j0+B-1
  int j1=min(m,j0+B);
  // eliminate inside the block of columns, remembering the factors
  vector<vector<d>> F;// F[k][i]: how much of pivot k goes into row i
  for(;j<j1&&row<n;j++){int b=-1;for(int i=row;i<n;i++)if(R[i][j]!=0){b=i;break;}if(b<0)continue;swap(R[row],R[b]);for(auto&f:F)swap(f[row],f[b]);d w=pw(R[row][j],(unsigned long)P-2);F.emplace_back(n,0.);auto&f=F.back();d*p=R[row];
   #pragma omp parallel for schedule(static)
   for(int i=row+1;i<n;i++){d x=R[i][j];if(x==0)continue;x=fix(mm(x,w));f[i]=P-x;d g=P-x;d*q=R[i];for(int k=j;k<j1;k++){d y=mm(g,p[k])+q[k];y=y<0?y+P:y;y=y>=P?y-P:y;y=y>=P?y-P:y;q[k]=y;}}
   pc.push_back(row);row++;late+=j>=m-few;}
  int K=pc.size();if(!K||j1>=m)continue;
  for(int a=0;a<K;a++)for(int b=a+1;b<K;b++){d g=F[a][pc[b]];if(g==0)continue;d*p=R[pc[a]],*q=R[pc[b]];for(int k=j1;k<m;k++){d y=mm(g,p[k])+q[k];y=y<0?y+P:y;y=y>=P?y-P:y;y=y>=P?y-P:y;q[k]=y;}}
  #pragma omp parallel for schedule(dynamic,32)
  for(int i=row;i<n;i++){d*q=R[i];for(int k0=j1;k0<m;k0+=1024){int k1=min(m,k0+1024);for(int a=0;a<K;a++){d g=F[a][i];if(g==0)continue;const d*p=R[pc[a]];for(int k=k0;k<k1;k++){d y=mm(g,p[k])+q[k];y=y<0?y+P:y;y=y>=P?y-P:y;y=y>=P?y-P:y;q[k]=y;}}}}
 }printf("%d %d\n",row,few-late);}
