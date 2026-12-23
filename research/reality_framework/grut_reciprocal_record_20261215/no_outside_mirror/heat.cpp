// ./heat side J sweeps local start seed   prints sweep, share of broken squares, share of links kept, sites within four steps
// Three permutations X,Y,Z on N sites. Energy J per broken square (site where two of them fail to commute). Swap heads of two links of one axis.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <random>
#include <algorithm>
using namespace std;typedef vector<int> V;int N,L;V p[3],q[3];
int bad(int v){int c=0;for(int a=0;a<3;a++)for(int b=a+1;b<3;b++)c+=p[a][p[b][v]]!=p[b][p[a][v]];return c;}
int main(int c,char**a){L=atoi(a[1]);double J=atof(a[2]);long sweeps=atol(a[3]);int local=atoi(a[4]),start=atoi(a[5]);mt19937_64 g(atol(a[6]));N=L*L*L;
 auto u=[&]{return (g()>>11)*0x1p-53;};
 for(int d=0;d<3;d++){p[d].resize(N);q[d].resize(N);}
 for(int x=0;x<L;x++)for(int y=0;y<L;y++)for(int z=0;z<L;z++){int v=(x*L+y)*L+z;p[0][v]=((x+1)%L*L+y)*L+z;p[1][v]=(x*L+(y+1)%L)*L+z;p[2][v]=(x*L+y)*L+(z+1)%L;}
 if(start)for(int d=0;d<3;d++)shuffle(p[d].begin(),p[d].end(),g);
 V o[3];for(int d=0;d<3;d++){for(int v=0;v<N;v++)q[d][p[d][v]]=v;o[d]=p[d];}
 long tot=0;for(int v=0;v<N;v++)tot+=bad(v);
 auto near=[&](int x,int y){for(int d=0;d<3;d++)if(p[d][x]==y||q[d][x]==y)return true;return false;};
 for(long s=0;s<=sweeps;s++){
  if((s&(s-1))==0||s%max(1L,sweeps/64)==0||s==sweeps){double same=0,ball=0;for(int d=0;d<3;d++)for(int v=0;v<N;v++)same+=p[d][v]==o[d][v];int R=4,T=20;
   for(int k=0;k<T;k++){V D(N,-1),Q{int(g()%N)};D[Q[0]]=0;for(size_t i=0;i<Q.size();i++){int v=Q[i];if(D[v]==R)continue;for(int d=0;d<3;d++)for(int n:{p[d][v],q[d][v]})if(D[n]<0){D[n]=D[v]+1;Q.push_back(n);}}ball+=Q.size();}
   printf("%ld %.4f %.4f %.1f\n",s,tot/3./N,same/3/N,ball/T);}
  if(s==sweeps)break;
  for(int k=0;k<3*N;k++){int d=g()%3,i=g()%N,j;
   if(local){int e=(d+1+g()%2)%3;j=g()&1?p[e][i]:q[e][i];if(j==i||!near(p[d][i],p[d][j]))continue;}else j=g()%N;
   if(i==j)continue;int S[64],m=0;auto add=[&](int v){S[m++]=v;};
   auto put=[&]{for(int v:{i,j}){add(v);for(int e=0;e<3;e++)if(e!=d)add(q[e][v]);}};// sites whose commutator reads link v->p[d][v]
   put();sort(S,S+m);m=unique(S,S+m)-S;int b=0;for(int k=0;k<m;k++)b-=bad(S[k]);
   int x=p[d][i],y=p[d][j];p[d][i]=y;p[d][j]=x;q[d][y]=i;q[d][x]=j;for(int k=0;k<m;k++)b+=bad(S[k]);
   if(b<=0||u()<exp(-J*b))tot+=b;else{p[d][i]=x;p[d][j]=y;q[d][x]=i;q[d][y]=j;}}}
}
