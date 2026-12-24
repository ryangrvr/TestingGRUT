// One reading for every kind of space. In: one closed three-dimensional space per line, as its number of cells and four sites for each.
// Out: cells, sites, mean distance between cells, cells touching the busiest site, sites linked to the most linked one,
//      cells shut when the busiest 3% of sites are closed, how much longer the ways between the other cells become, and the same when random sites are closed instead until as many cells are shut.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <random>
#include <algorithm>
#include <numeric>
using namespace std;
typedef vector<array<int,4>> Graph;static mt19937_64 rng(1);
static void from(const Graph&g,const vector<char>&shut,int o,vector<int>&d,vector<int>&q){fill(d.begin(),d.end(),-1);q.clear();q.push_back(o);d[o]=0;for(size_t i=0;i<q.size();i++)for(int w:g[q[i]])if(!shut[w]&&d[w]<0){d[w]=d[q[i]]+1;q.push_back(w);}}
static double stretch(const Graph&g,const vector<char>&shut,const vector<char>&open){// over the largest piece left
    int n=g.size();vector<int> d(n),e(n),q,big;vector<char> seen(shut);for(int o=0;o<n;o++)if(!seen[o]){from(g,shut,o,d,q);for(int x:q)seen[x]=1;if(q.size()>big.size())big=q;}
    double a=0,b=0;for(int o:big){from(g,shut,o,d,q);from(g,open,o,e,q);for(int x:big){a+=d[x];b+=e[x];}}return big.size()>1?a/b-1:0;}
int main(){int n;while(scanf("%d",&n)==1){
    vector<array<int,4>> v(n);vector<int> names;for(auto&c:v)for(int&x:c){if(scanf("%d",&x)!=1)return 2;names.push_back(x);}sort(names.begin(),names.end());names.erase(unique(names.begin(),names.end()),names.end());int m=names.size();for(auto&c:v)for(int&x:c)x=lower_bound(names.begin(),names.end(),x)-names.begin();
    vector<array<int,5>> f;for(int c=0;c<n;c++)for(int j=0;j<4;j++){int t[3],p=0;for(int q=0;q<4;q++)if(q!=j)t[p++]=v[c][q];sort(t,t+3);f.push_back({t[0],t[1],t[2],c,j});}sort(f.begin(),f.end());Graph g(n);
    for(size_t i=0;i<f.size();i+=2){bool pair=f[i][0]==f[i+1][0]&&f[i][1]==f[i+1][1]&&f[i][2]==f[i+1][2],third=i+2<f.size()&&f[i][0]==f[i+2][0]&&f[i][1]==f[i+2][1]&&f[i][2]==f[i+2][2];if(!pair||third){fprintf(stderr,"a wall is not shared by exactly two cells\n");return 3;}g[f[i][3]][f[i][4]]=f[i+1][3];g[f[i+1][3]][f[i+1][4]]=f[i][3];}
    vector<vector<int>> of(m);vector<vector<char>> l(m,vector<char>(m,0));long links=0;for(int c=0;c<n;c++)for(int x:v[c]){of[x].push_back(c);for(int y:v[c])if(x!=y&&!l[x][y]){l[x][y]=1;links++;}}if(m-links/2+n!=0){fprintf(stderr,"Euler\n");return 3;}
    vector<char> open(n,0),shut(n,0);vector<int> d(n),q;double sum=0;for(int o=0;o<n;o++){from(g,open,o,d,q);if(int(q.size())!=n){fprintf(stderr,"in pieces\n");return 3;}for(int x:d)sum+=x;}
    vector<int> s(m);iota(s.begin(),s.end(),0);stable_sort(s.begin(),s.end(),[&](int a,int b){return of[a].size()>of[b].size();});int top=0;for(auto&r:l)top=max(top,int(accumulate(r.begin(),r.end(),0)));
    int k=max(1,int(.03*m+.5)),want=0;for(int i=0;i<k;i++)for(int c:of[s[i]])if(!shut[c]){shut[c]=1;want++;}double busy=stretch(g,shut,open),any=0;
    for(int t=0;t<4;t++){shuffle(s.begin(),s.end(),rng);fill(shut.begin(),shut.end(),0);int z=0;for(int x:s){if(z>=want)break;for(int c:of[x])if(!shut[c]){shut[c]=1;z++;}}any+=stretch(g,shut,open)/4;}
    printf("%d %d %.5f %zu %d %d %.5f %.5f\n",n,m,sum/n/n,max_element(of.begin(),of.end(),[](auto&a,auto&b){return a.size()<b.size();})->size(),top,want,busy,any);fflush(stdout);}}
