// Two-dimensional closed spaces, for the arm with cells of four sites. A space is a sphere of triangles in which two sites share at most one link.
//   flat read                               in: one space per line, its number of triangles and three sites for each. out: triangles, sites, mean distance between triangles, triangles at the busiest site
//   flat warm= every= readings= seed=       in: one starting space. out: typical spaces with the same counts, every shape weighted by one over its symmetries
//   flat ... tally=1                        out: how often each list of links per site comes up, for the check against a full list
// The only move swaps the link between two neighbouring triangles for the other one. Every link is as likely to be tried as any other and the number of links never changes, so all labelled spaces are equally likely.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <map>
#include <string>
#include <array>
#include <random>
#include <algorithm>
using namespace std;
struct Tri{int v[3],n[3];};// n[j] lies across the side opposite site j
static vector<Tri> C;static vector<int> deg;static vector<vector<char>> L;static mt19937_64 rng;static int m=0;
static void die(const char*w){fprintf(stderr,"broken: %s\n",w);exit(3);}
static int slot(const Tri&c,int v){for(int j=0;j<3;j++)if(c.v[j]==v)return j;return -1;}
static bool load(){int n;if(scanf("%d",&n)!=1)return false;C.assign(n,Tri());map<int,int> name;for(auto&c:C)for(int&x:c.v){if(scanf("%d",&x)!=1)die("input");name[x]=0;}m=0;for(auto&x:name)x.second=m++;deg.assign(m,0);L.assign(m,vector<char>(m,0));map<pair<int,int>,vector<pair<int,int>>> s;
    for(int i=0;i<n;i++)for(int j=0;j<3;j++){C[i].v[j]=name[C[i].v[j]];deg[C[i].v[j]]++;}
    for(int i=0;i<n;i++)for(int j=0;j<3;j++){int a=C[i].v[(j+1)%3],b=C[i].v[(j+2)%3];s[{min(a,b),max(a,b)}].push_back({i,j});}
    for(auto&x:s){if(x.second.size()!=2)die("a side is not shared by exactly two triangles");auto a=x.second[0],b=x.second[1];C[a.first].n[a.second]=b.first;C[b.first].n[b.second]=a.first;L[x.first.first][x.first.second]=L[x.first.second][x.first.first]=1;}
    if(m-int(s.size())+n!=2)die("not a sphere");
    return true;}
static void read(){int n=C.size();vector<int> d(n),q;double sum=0;for(int o=0;o<n;o++){fill(d.begin(),d.end(),-1);q.assign(1,o);d[o]=0;for(size_t i=0;i<q.size();i++)for(int w:C[q[i]].n)if(d[w]<0){d[w]=d[q[i]]+1;q.push_back(w);}if(int(q.size())!=n)die("in pieces");for(int x:d)sum+=x;}printf("%d %d %.5f %d\n",n,m,sum/n/n,*max_element(deg.begin(),deg.end()));}
static void swap_link(){int n=C.size(),c=rng()%n,j=rng()%3,d=C[c].n[j],a=C[c].v[j],p=C[c].v[(j+1)%3],q=C[c].v[(j+2)%3],k=-1;for(int i=0;i<3;i++)if(C[d].v[i]!=p&&C[d].v[i]!=q)k=i;int b=C[d].v[k];if(a==b||L[a][b])return;// triangles c = a p q and d = b p q become a b p and a b q
    int cp=C[c].n[slot(C[c],q)],cq=C[c].n[slot(C[c],p)],dp=C[d].n[slot(C[d],q)],dq=C[d].n[slot(C[d],p)];// cp lies across the side a p, and so on
    C[c]={{a,b,p},{dp,cp,d}};C[d]={{a,b,q},{dq,cq,c}};for(int&x:C[dp].n)if(x==d){x=c;break;}for(int&x:C[cq].n)if(x==c){x=d;break;}
    L[p][q]=L[q][p]=0;L[a][b]=L[b][a]=1;deg[a]++;deg[b]++;deg[p]--;deg[q]--;}
int main(int argc,char**argv){if(argc>1&&!strcmp(argv[1],"read")){while(load())read();return 0;}
    map<string,long> a={{"warm",1000},{"every",100},{"readings",100},{"seed",1},{"tally",0}};for(int i=1;i<argc;i++){string s=argv[i];size_t e=s.find('=');if(!a.count(s.substr(0,e)))return fprintf(stderr,"unknown %s\n",argv[i]),1;a[s.substr(0,e)]=atol(s.c_str()+e+1);}
    rng.seed(a["seed"]*7919+13);if(!load())return 2;long n=C.size();for(long i=0;i<a["warm"]*n;i++)swap_link();map<vector<int>,long> h;
    for(long k=0;k<a["readings"];k++){for(long i=0;i<a["every"]*n;i++)swap_link();if(a["tally"]){auto s=deg;sort(s.begin(),s.end());h[s]++;continue;}printf("%ld",n);for(auto&c:C)printf(" %d %d %d",c.v[0],c.v[1],c.v[2]);printf("\n");}
    for(auto&x:h){for(int v:x.first)printf("%d ",v);printf("%ld\n",x.second);}}
