// For each space (a line: cells, then four sites for each cell): how many cells lie within r steps of a cell on average, and how crowded sites and links are.
// Output for each space: cells, sites, 100 log of the mean distance, crowd at a site as a cell sees it, the same at a link, share of cells at the busiest site, then the cells at r = 1, 2, ... up to 40, or up to the number given
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <map>
#include <array>
#include <algorithm>
#include <cmath>
using namespace std;
int main(int argc,char**argv){int last=argc>1?atoi(argv[1]):40,n;while(scanf("%d",&n)==1){vector<array<int,4>> c(n);map<int,int> name;for(auto&x:c)for(int&v:x){if(scanf("%d",&v)!=1)return 1;auto it=name.emplace(v,int(name.size())).first;v=it->second;}for(auto&x:c)sort(x.begin(),x.end());
    int m=name.size();vector<long> site(m,0);map<pair<int,int>,long> link;map<array<int,3>,int> wall;vector<array<int,4>> nb(n);vector<int> deg(n,0);
    for(int i=0;i<n;i++)for(int a=0;a<4;a++){site[c[i][a]]++;for(int b=a+1;b<4;b++)link[{c[i][a],c[i][b]}]++;array<int,3> w;int k=0;for(int b=0;b<4;b++)if(b!=a)w[k++]=c[i][b];auto r=wall.emplace(w,i);if(!r.second){int j=r.first->second;nb[i][deg[i]++]=j;nb[j][deg[j]++]=i;}}
    for(int i=0;i<n;i++)if(deg[i]!=4)return 2;
    double a=0,b=0;long big=0;for(long x:site){a+=double(x)*x;big=max(big,x);}for(auto&x:link)b+=double(x.second)*x.second;
    vector<double> at(400,0);vector<int> d(n),q(n);for(int s=0;s<n;s++){fill(d.begin(),d.end(),-1);int h=0,t=0;q[t++]=s;d[s]=0;while(h<t){int x=q[h++];at[d[x]]++;for(int y:nb[x])if(d[y]<0){d[y]=d[x]+1;q[t++]=y;}}}
    double sum=0;for(int r=0;r<400;r++)sum+=r*at[r];printf("%d %d %.4f %.4f %.4f %.5f",n,m,100*log(sum/n/double(n)),a/(4.*n),b/(6.*n),double(big)/n);for(int r=1;r<=last;r++)printf(" %.4f",at[r]/n);printf("\n");}}
