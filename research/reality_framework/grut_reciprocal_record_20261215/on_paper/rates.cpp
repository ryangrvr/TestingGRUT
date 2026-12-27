// the same steps as plain chances: how often each ring could turn. rates sweeps seed < rings, start
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <random>
using namespace std;int main(int c,char**v){long T=atol(v[1]);mt19937_64 g(atol(v[2]));int R,W;if(scanf("%d %d",&R,&W)!=2)return 1;vector<vector<int>> w(R),s(R);for(int p=0;p<R;p++){int k;scanf("%d",&k);w[p].resize(k);s[p].resize(k);for(int i=0;i<k;i++)scanf("%d %d",&w[p][i],&s[p][i]);}vector<int> z(W);for(int&x:z)scanf("%d",&x);vector<double> n(R,0),m(R,0);
 for(long t=-T/5;t<T;t++){for(int i=0;i<R;i++){int p=g()%R,q=0;for(size_t j=0;j<w[p].size();j++)q+=s[p][j]*z[w[p][j]];if(abs(q)==(int)w[p].size()&&(g()&1))for(int x:w[p])z[x]=-z[x];}if(t>=0)for(int p=0;p<R;p++){int q=0;for(size_t j=0;j<w[p].size();j++)q+=s[p][j]*z[w[p][j]];n[p]+=abs(q)==(int)w[p].size();m[p]+=q*q;}}
 for(int p=0;p<R;p++)printf("%.6f %.5f\n",n[p]/T,m[p]/T);}
