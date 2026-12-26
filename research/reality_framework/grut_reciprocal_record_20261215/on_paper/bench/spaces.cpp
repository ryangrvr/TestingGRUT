// Every closed three-dimensional space (sphere) with fewer than N sites, those of N sites that one allowed writing reaches from them, and for every space and wall the writings that read that wall
// The second argument is a number m: at the largest size but one, only spaces with at least m sites of crowd 4 get their writings listed. With 0 all do
// Output: "s id sites cells symmetries [cells]" for each space, then "w id wall number (walls read, space reached) ..." for each of its walls
#include <cstdio>
#include <vector>
#include <array>
#include <map>
#include <unordered_map>
#include <set>
#include <string>
#include <algorithm>
#include <cstdlib>
using namespace std;typedef array<signed char,4> W;typedef vector<W> Sp;
static void neigh(const Sp&s,vector<array<int,4>>&nb){int n=s.size();nb.assign(n,{-1,-1,-1,-1});map<array<int,3>,pair<int,int>> m;for(int i=0;i<n;i++)for(int j=0;j<4;j++){array<int,3> t;int k=0;for(int q=0;q<4;q++)if(q!=j)t[k++]=s[i][q];sort(t.begin(),t.end());auto r=m.emplace(t,make_pair(i,j));if(!r.second){auto p=r.first->second;nb[i][j]=p.first;nb[p.first][p.second]=i;}}}
static string canon(const Sp&s,int*aut=nullptr){int n=s.size();vector<array<int,4>> nb;neigh(s,nb);string best;int same=0;int pm[4]={0,1,2,3};vector<array<int,4>> perms;do perms.push_back({pm[0],pm[1],pm[2],pm[3]});while(next_permutation(pm,pm+4));
    // only start from cells whose sites have the smallest crowds, to save time
    int deg[64]={0};for(auto&c:s)for(int v:c)deg[v]++;vector<array<int,4>> key(n);array<int,4> lo;for(int i=0;i<n;i++){for(int j=0;j<4;j++)key[i][j]=deg[s[i][j]];sort(key[i].begin(),key[i].end());if(!i||key[i]<lo)lo=key[i];}
    for(int i=0;i<n;i++)if(key[i]==lo)for(auto&p:perms){bool ok=true;for(int j=0;j<3;j++)if(deg[s[i][p[j]]]>deg[s[i][p[j+1]]])ok=false;if(!ok)continue;int name[64];fill(name,name+64,-1);int k=0;for(int j=0;j<4;j++)name[s[i][p[j]]]=k++;vector<char> seen(n,0);vector<int> q{i};seen[i]=1;
        for(size_t h=0;h<q.size();h++){int c=q[h];array<int,4> o={0,1,2,3};sort(o.begin(),o.end(),[&](int a,int b){return name[s[c][a]]<name[s[c][b]];});for(int j:o){int d=nb[c][j];if(seen[d])continue;seen[d]=1;for(int v:s[d])if(name[v]<0)name[v]=k++;q.push_back(d);}}
        vector<array<char,4>> t(n);for(int c=0;c<n;c++){for(int j=0;j<4;j++)t[c][j]=name[s[c][j]];sort(t[c].begin(),t[c].end());}sort(t.begin(),t.end());string z;for(auto&c:t)z.append(c.data(),4);if(best.empty()||z<best){best=z;same=1;}else if(z==best)same++;}
    if(aut)*aut=same;return best;}
static Sp back(const string&z){Sp s(z.size()/4);for(size_t i=0;i<s.size();i++)for(int j=0;j<4;j++)s[i][j]=z[4*i+j];return s;}
struct Wr{int k;vector<int> read;Sp out;};
static vector<Wr> writings(const Sp&s,int V){vector<Wr> r;int n=s.size();map<set<int>,vector<int>> at;for(int i=0;i<n;i++)for(int m=1;m<15;m++){set<int> t;for(int j=0;j<4;j++)if(m>>j&1)t.insert(s[i][j]);at[t].push_back(i);}
    auto add=[&](int k,vector<int> rd,vector<set<int>> wr){Sp o;for(int i=0;i<n;i++)if(find(rd.begin(),rd.end(),i)==rd.end())o.push_back(s[i]);for(auto&t:wr){W w;int j=0;for(int v:t)w[j++]=v;o.push_back(w);}map<int,int> nm;for(auto&c:o)for(auto&v:c)nm.emplace(v,0);int q=0;for(auto&x:nm)x.second=q++;for(auto&c:o)for(auto&v:c)v=nm[v];r.push_back({k,rd,o});};
    for(int i=0;i<n;i++){vector<set<int>> w;for(int j=0;j<4;j++){set<int> t{V};for(int q=0;q<4;q++)if(q!=j)t.insert(s[i][q]);w.push_back(t);}add(1,{i},w);}
    for(auto&x:at){const set<int>&t=x.first;auto&q=x.second;set<int> u;for(int c:q)for(int v:s[c])if(!t.count(v))u.insert(v);
        if(t.size()==3&&!at.count(u)){vector<set<int>> w;for(int a:t){set<int> z=t;z.erase(a);z.insert(u.begin(),u.end());w.push_back(z);}add(2,q,w);}
        if(t.size()==2&&q.size()==3&&!at.count(u)){vector<set<int>> w;for(int a:t){set<int> z=u;z.insert(a);w.push_back(z);}add(3,q,w);}
        if(t.size()==1&&q.size()==4){bool in=false;for(auto&c:s)if(set<int>(c.begin(),c.end())==u)in=true;if(!in)add(4,q,{u});}}
    return r;}
int main(int c,char**v){int N=atoi(v[1]);bool skip=c>2;unordered_map<string,int> id;vector<string> all;vector<int> V;Sp f;for(int i=0;i<5;i++){W w;int k=0;for(int j=0;j<5;j++)if(j!=i)w[k++]=j;f.push_back(w);}auto put=[&](const string&z,int n){auto r=id.emplace(z,int(all.size()));if(r.second){all.push_back(z);V.push_back(n);}return r.first->second;};put(canon(f),5);
    vector<string> lines;
    for(size_t i=0;i<all.size();i++){Sp s=back(all[i]);int n=V[i];int four=0;{int dg[64]={0};for(auto&c:s)for(int v:c)dg[v]++;for(int v=0;v<n;v++)four+=dg[v]==4;}if((n==N&&skip)||(n==N-1&&four<atoi(v[2]))){printf("s %zu %d %zu 0\n",i,n,s.size());continue;}vector<vector<pair<int,int>>> per(s.size());for(auto&w:writings(s,n)){int m=n+(w.k==1)-(w.k==4);if(m>N){continue;}int j=put(canon(w.out),m);for(int a:w.read)per[a].push_back({w.k,j});}
        int a;canon(s,&a);printf("s %zu %d %zu %d",i,n,s.size(),a);for(auto&c:s)for(int v:c)printf(" %d",v);printf("\n");for(size_t w=0;w<s.size();w++){printf("w %zu %zu %zu",i,w,per[w].size());for(auto&x:per[w])printf(" %d %d",x.first,x.second);printf("\n");}}
    return 0;}
