// One dimension less: cells of four sites. Space is a closed surface of triangles (its walls), and each link can carry 0 or 1. A triangle may not have exactly one 1.
// A writing puts one cell on k triangles that share a piece: k=1 writes a new site, k=2 turns a link, k=3 seals a site. The same bans as in the repaired rule: nothing is written that is already open.
// "What a writing gives back" is the sum over what the new links carry, of the weight of the cell times the state of the new space.
// Arguments: largest number of sites, 1 if links carry something, the weight d of a link with 1, the weight of a site, and the weights of a cell with 0, 3, 4, 5, 6 ones, all modulo 2^61 - 1
// Output: "n number sites ones" for each space, then for each space below the largest size "e space k walls... : (space weight) ..." for each writing. Walls are numbered within the space, sites also: "s space wall a b c"
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <algorithm>
using namespace std;typedef unsigned long long u;typedef unsigned __int128 uu;const u P=(1ull<<61)-1;u mul(u a,u b){uu x=(uu)a*b;u r=(u)(x&P)+(u)(x>>61);return r>=P?r-P:r;}
typedef array<int,3> T;struct Sp{int n;vector<T> t;int c[12][12];};// sites, triangles, what each link carries (-1: no link)
bool good(int a,int b,int c){return a+b+c!=1;}
string canon(const Sp&s){string best;map<pair<int,int>,pair<int,int>> m;int S=s.t.size();auto side=[&](int a,int b){return make_pair(min(a,b),max(a,b));};map<pair<int,int>,vector<int>> at;for(int i=0;i<S;i++)for(int j=0;j<3;j++)at[side(s.t[i][j],s.t[i][(j+1)%3])].push_back(i);
    int pm[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};for(int i=0;i<S;i++)for(auto&p:pm){int name[12];fill(name,name+12,-1);int k=0;for(int j=0;j<3;j++)name[s.t[i][p[j]]]=k++;vector<int> q{i};vector<char> seen(S,0);seen[i]=1;
        for(size_t h=0;h<q.size();h++){T c=s.t[q[h]];sort(c.begin(),c.end(),[&](int a,int b){return name[a]<name[b];});for(int j=0;j<3;j++){auto&w=at[side(c[j],c[(j+1)%3])];int d=w[0]==q[h]?w[1]:w[0];if(seen[d])continue;seen[d]=1;for(int v:s.t[d])if(name[v]<0)name[v]=k++;q.push_back(d);}}
        int inv[12];for(int v=0;v<s.n;v++)inv[name[v]]=v;string z(1,char(s.n));vector<array<char,3>> t;for(auto&c:s.t){array<char,3> a={char(name[c[0]]),char(name[c[1]]),char(name[c[2]])};sort(a.begin(),a.end());t.push_back(a);}sort(t.begin(),t.end());for(auto&a:t)z.append(a.data(),3);
        if(best.size()&&z>best)continue;for(int a=0;a<s.n;a++)for(int b=a+1;b<s.n;b++)if(s.c[inv[a]][inv[b]]>=0)z.push_back(char(s.c[inv[a]][inv[b]]));if(best.empty()||z<best)best=z;}
    return best;}
Sp back(const string&z){Sp s;s.n=z[0];int S=2*s.n-4;for(auto&r:s.c)fill(r,r+12,-1);for(int i=0;i<S;i++){T t={z[1+3*i],z[2+3*i],z[3+3*i]};s.t.push_back(t);for(int a:t)for(int b:t)if(a!=b)s.c[a][b]=0;}size_t q=1+3*S;for(int a=0;a<s.n;a++)for(int b=a+1;b<s.n;b++)if(s.c[a][b]>=0)s.c[a][b]=s.c[b][a]=z[q++];return s;}
int N;bool carry;u d,site,W[7];unordered_map<string,int> id;vector<string> all;int put(const Sp&s){string z=canon(s);auto r=id.emplace(z,(int)all.size());if(r.second)all.push_back(z);return r.first->second;}
u cell(int a,int b,int c,int x,int y,int z){// links abc of one triangle, xyz of the three at the site across from it, x across from a and so on. Zero if a triangle is not allowed
    if(!good(a,b,c)||!good(a,y,z)||!good(b,x,z)||!good(c,x,y))return 0;return W[a+b+c+x+y+z];}
int main(int c,char**v){N=atoi(v[1]);carry=atoi(v[2]);d=strtoull(v[3],0,10);site=strtoull(v[4],0,10);int k[]={0,3,4,5,6};for(int i=0;i<5;i++)W[k[i]]=strtoull(v[5+i],0,10);
    // all shapes below the largest size, through writings that carry nothing
    vector<string> shapes;{set<string> seen;Sp f;f.n=4;f.t={{0,1,2},{0,1,3},{0,2,3},{1,2,3}};for(auto&r:f.c)fill(r,r+12,-1);for(int a=0;a<4;a++)for(int b=0;b<4;b++)if(a!=b)f.c[a][b]=0;string z=canon(f);seen.insert(z);shapes.push_back(z);
        for(size_t i=0;i<shapes.size();i++){Sp s=back(shapes[i]);auto add=[&](Sp q){string z=canon(q);if(seen.insert(z).second)shapes.push_back(z);};if(s.n<N-1)for(size_t w=0;w<s.t.size();w++){Sp q=s;T t=s.t[w];q.t.erase(q.t.begin()+w);int x=q.n++;for(int j=0;j<3;j++){q.t.push_back({t[j],t[(j+1)%3],x});q.c[t[j]][x]=q.c[x][t[j]]=0;}add(q);}
            for(size_t a=0;a<s.t.size();a++)for(size_t b=0;b<a;b++){vector<int> both,A,B;for(int x:s.t[a])(find(s.t[b].begin(),s.t[b].end(),x)!=s.t[b].end()?both:A).push_back(x);for(int x:s.t[b])if(find(s.t[a].begin(),s.t[a].end(),x)==s.t[a].end())B.push_back(x);if(both.size()!=2||s.c[A[0]][B[0]]>=0)continue;Sp q=s;q.t[a]={A[0],B[0],both[0]};q.t[b]={A[0],B[0],both[1]};q.c[both[0]][both[1]]=q.c[both[1]][both[0]]=-1;q.c[A[0]][B[0]]=q.c[B[0]][A[0]]=0;add(q);}}}
    vector<int> todo;for(auto&z:shapes){Sp s=back(z);vector<pair<int,int>> l;for(int a=0;a<s.n;a++)for(int b=a+1;b<s.n;b++)if(s.c[a][b]>=0)l.push_back({a,b});for(long m=0;m<(carry?1l<<l.size():1);m++){for(size_t i=0;i<l.size();i++)s.c[l[i].first][l[i].second]=s.c[l[i].second][l[i].first]=m>>i&1;bool ok=true;for(auto&t:s.t)ok=ok&&good(s.c[t[0]][t[1]],s.c[t[1]][t[2]],s.c[t[0]][t[2]]);if(!ok)continue;size_t b=all.size();int i=put(s);if(all.size()>b)todo.push_back(i);}}
    for(int i:todo){Sp s=back(all[i]);int S=s.t.size();for(int w=0;w<S;w++)printf("s %d %d %d %d %d\n",i,w,s.t[w][0],s.t[w][1],s.t[w][2]);int top=carry?2:1;
        for(int w=0;w<S;w++){T t=s.t[w];int a=s.c[t[1]][t[2]],b=s.c[t[0]][t[2]],e=s.c[t[0]][t[1]];printf("e %d 1 %d :",i,w);for(int x=0;x<top;x++)for(int y=0;y<top;y++)for(int z=0;z<top;z++){u g=cell(a,b,e,x,y,z);if(!g)continue;g=mul(g,site);for(int q=0;q<x+y+z;q++)g=mul(g,d);Sp q=s;q.t.erase(q.t.begin()+w);int o=q.n++;for(int j=0;j<3;j++)q.t.push_back({t[j],t[(j+1)%3],o});int h[3]={x,y,z};for(int j=0;j<3;j++)q.c[t[j]][o]=q.c[o][t[j]]=h[j];printf(" %d %llu",put(q),g);}printf("\n");}
        for(int a=0;a<S;a++)for(int b=0;b<a;b++){vector<int> m,A,B;for(int x:s.t[a])(find(s.t[b].begin(),s.t[b].end(),x)!=s.t[b].end()?m:A).push_back(x);for(int x:s.t[b])if(find(s.t[a].begin(),s.t[a].end(),x)==s.t[a].end())B.push_back(x);if(m.size()!=2||s.c[A[0]][B[0]]>=0)continue;int f=A[0],g=B[0],h=m[0],l=m[1];printf("e %d 2 %d %d :",i,a,b);
            for(int x=0;x<top;x++){u y=cell(s.c[h][l],s.c[l][f],s.c[h][f],x,s.c[h][g],s.c[l][g]);if(!y)continue;if(x)y=mul(y,d);Sp q=s;q.t[a]={f,g,h};q.t[b]={f,g,l};q.c[h][l]=q.c[l][h]=-1;q.c[f][g]=q.c[g][f]=x;printf(" %d %llu",put(q),y);}printf("\n");}
        for(int o=0;o<s.n;o++){vector<int> at;for(int w=0;w<S;w++)if(find(s.t[w].begin(),s.t[w].end(),o)!=s.t[w].end())at.push_back(w);if(at.size()!=3||S==4)continue;set<int> r;for(int w:at)for(int x:s.t[w])if(x!=o)r.insert(x);vector<int> t(r.begin(),r.end());bool in=false;for(auto&q:s.t){T z=q;sort(z.begin(),z.end());if(z==T{t[0],t[1],t[2]})in=true;}if(in)continue;printf("e %d 3 %d %d %d :",i,at[0],at[1],at[2]);
            int a=s.c[t[1]][t[2]],b=s.c[t[0]][t[2]],e=s.c[t[0]][t[1]];u y=cell(a,b,e,s.c[t[0]][o],s.c[t[1]][o],s.c[t[2]][o]);if(y){Sp q=s;vector<T> k2;for(int w=0;w<S;w++)if(w!=at[0]&&w!=at[1]&&w!=at[2])k2.push_back(s.t[w]);k2.push_back({t[0],t[1],t[2]});q.t=k2;for(int x:t)q.c[x][o]=q.c[o][x]=-1;int last=q.n-1;if(o!=last){for(auto&z:q.t)for(int&x:z)if(x==last)x=o;for(int x=0;x<q.n;x++){q.c[o][x]=q.c[last][x];q.c[x][o]=q.c[x][last];}q.c[o][o]=-1;for(int x=0;x<q.n;x++)q.c[last][x]=q.c[x][last]=-1;}q.n--;printf(" %d %llu",put(q),y);}printf("\n");}}
    for(size_t i=0;i<all.size();i++){int o=0;for(size_t j=1+3*(2*all[i][0]-4);j<all[i].size();j++)o+=all[i][j];printf("n %zu %d %d\n",i,(int)all[i][0],o);}}
