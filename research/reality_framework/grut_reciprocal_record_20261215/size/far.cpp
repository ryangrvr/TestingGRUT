// The mean number of steps between two cells of a space. In: one closed three-dimensional space per line, as its number of cells and four sites for each. Out: cells, sites, 100 times the logarithm of the mean distance.
// It is the reading "measure" of the earlier tests without the other readings, so that spaces of 2,000 cells take a fraction of a second. It stops if a space is not closed and whole.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <array>
#include <algorithm>
using namespace std;
int main(){int n;while(scanf("%d",&n)==1){vector<array<int,4>> v(n);vector<int> s;for(auto&c:v)for(int&x:c){if(scanf("%d",&x)!=1)return 2;s.push_back(x);}sort(s.begin(),s.end());s.erase(unique(s.begin(),s.end()),s.end());
    vector<array<int,5>> f;vector<array<int,2>> l;for(int c=0;c<n;c++){sort(v[c].begin(),v[c].end());for(int j=0;j<4;j++){int t[3],p=0;for(int q=0;q<4;q++)if(q!=j){t[p++]=v[c][q];if(q>j)l.push_back({v[c][j],v[c][q]});}f.push_back({t[0],t[1],t[2],c,j});}}
    sort(f.begin(),f.end());sort(l.begin(),l.end());l.erase(unique(l.begin(),l.end()),l.end());vector<array<int,4>> g(n);
    for(size_t i=0;i<f.size();i+=2){auto same=[&](size_t a,size_t b){return f[a][0]==f[b][0]&&f[a][1]==f[b][1]&&f[a][2]==f[b][2];};if(!same(i,i+1)||(i+2<f.size()&&same(i,i+2))){fprintf(stderr,"a wall is not shared by exactly two cells\n");return 3;}g[f[i][3]][f[i][4]]=f[i+1][3];g[f[i+1][3]][f[i+1][4]]=f[i][3];}
    if(long(s.size())-long(l.size())+n!=0){fprintf(stderr,"Euler\n");return 3;}
    vector<int> q(n),seen(n,-1);vector<int> d(n);double sum=0;for(int o=0;o<n;o++){int e=1;q[0]=o;seen[o]=o;d[o]=0;for(int i=0;i<e;i++){int c=q[i],a=d[c]+1;for(int w:g[c])if(seen[w]!=o){seen[w]=o;d[w]=a;sum+=a;q[e++]=w;}}if(e!=n){fprintf(stderr,"in pieces\n");return 3;}}
    printf("%d %zu %.4f\n",n,s.size(),100*log(sum/n/n));fflush(stdout);}}
