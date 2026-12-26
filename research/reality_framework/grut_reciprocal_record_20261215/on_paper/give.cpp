// Between two neighbours one gives and one receives, and every cell gives as much as it receives: two out, two in.
// Two cells are let out of balance, one that gives three times and one that receives three times. All such states count the same. How often are the two r steps apart, for each pair of cells that lies r steps apart?
// give steps seed < cells, then for each cell its four neighbours      prints r, pairs of cells at r, share of the time for each such pair
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <random>
using namespace std;typedef unsigned char B;
int main(int c,char**v){long T=atol(v[1]);mt19937_64 g(atol(v[2])*7919+5);int n;if(scanf("%d",&n)!=1)return 1;vector<int> N(4*n),K(4*n);for(int&x:N)if(scanf("%d",&x)!=1)return 1;
 vector<B> u(4*n,0);for(int a=0;a<n;a++)for(int j=0;j<4;j++)if(!u[4*a+j]){int b=N[4*a+j];for(int k=0;k<4;k++)if(!u[4*b+k]&&N[4*b+k]==a&&(b!=a||k!=j)){K[4*a+j]=k;K[4*b+k]=j;u[4*a+j]=u[4*b+k]=1;break;}}
 vector<B> D((size_t)n*n,255);{vector<int> q(n);for(int s=0;s<n;s++){B*d=&D[(size_t)s*n];int h=0,t=0;q[t++]=s;d[s]=0;while(h<t){int x=q[h++];for(int j=0;j<4;j++){int y=N[4*x+j];if(d[y]==255){d[y]=d[x]+1;q[t++]=y;}}}if(t<n)return 2;}}
 vector<B> o(n,0);{vector<B> e(4*n,0);for(int s=0;s<n;s++)for(;;){int x=s,j=0;bool any=false;for(;;){for(j=0;j<4&&e[4*x+j];j++);if(j==4)break;any=true;int y=N[4*x+j],k=K[4*x+j];e[4*x+j]=e[4*y+k]=1;o[x]|=1<<j;x=y;}if(!any)break;}}// closed walks: each cell is left as often as it is entered
 for(int a=0;a<n;a++)if(__builtin_popcount(o[a])!=2)return 3;
 vector<double> h(256,0),w(256,0);for(size_t i=0;i<D.size();i++)w[D[i]]++;
 int a=-1,b=-1;unsigned long r=0;int left=0;auto bits=[&](int k){if(left<k){r=g();left=64;}unsigned long x=r&((1ul<<k)-1);r>>=k;left-=k;return (int)x;};
 for(long t=-T/20;t<T;t++){if(a<0){int x=g()%n,j;do j=bits(2);while(!(o[x]>>j&1));int y=N[4*x+j];if(y!=x){o[x]&=~(1<<j);o[y]|=1<<K[4*x+j];a=x;b=y;}}
  else if(bits(1)){int j;do j=bits(2);while(!(o[b]>>j&1));int y=N[4*b+j];o[b]&=~(1<<j);o[y]|=1<<K[4*b+j];b=y;}
  else{int j;do j=bits(2);while(o[a]>>j&1);int y=N[4*a+j];o[a]|=1<<j;o[y]&=~(1<<K[4*a+j]);a=y;}
  if(a==b)a=b=-1;if(t>=0&&a>=0)h[D[(size_t)a*n+b]]++;}
 double s=0;for(double x:h)s+=x;for(int i=1;i<255;i++)if(w[i]>0)printf("%d %.0f %.10g\n",i,w[i],h[i]/s/w[i]);}
