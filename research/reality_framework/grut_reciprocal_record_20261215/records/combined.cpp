// The combined rule, listed on small spaces. A state is a space and what its sites hold. Every step can be undone.
//   sharing: two neighbours come to hold the same (from 00, 01 or 10), or cease to
//   space: as before (not twice while open). A new site is blank and a new link unused, so only a blank site and an unused link can go
// Arguments: largest number of sites, and 1 if every site that holds also keeps from which neighbour it had it. Two that started together point at each other. A site can only be cleared by the one it points to, and only if nobody points to it.
// Output: "n id sites cells holding symmetries", and for each state below the largest size "e id kind target sites-touched...", kinds 1 to 4 for writings of space, 5 for copying and clearing, 6 for two that start or end together
// A third argument, 1, is for RECONNECT.md (2 also lists the sealings of sites in the largest spaces, and 3 reads the numbers of some states there and lists all their steps, which go one size further; 4 also prints for each site of each state below the largest size "s id site links cells holds, neighbours that hold, places those had it from, and how many had it from here", and adds 100 to the kind of a reconnection if its link closes an odd number of triangles): it adds 10 to the kind of a reconnection if both sites whose link is made or unmade hold, 20 if they also had it from different places, and ends each state's line with the number of its space
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <map>
#include <string>
#include <unordered_map>
#include <algorithm>
using namespace std;typedef array<int,4> W;struct Sp{int n;vector<W> c;vector<int> o;};// o: -1 blank, else the place it had it from (or 0 if that is not kept)
bool keep;int mark,N;
static string canon(const Sp&s,int*aut=nullptr){int n=s.c.size();vector<array<int,4>> nb(n);{map<array<int,3>,pair<int,int>> m;for(int i=0;i<n;i++)for(int j=0;j<4;j++){array<int,3> t;int k=0;for(int q=0;q<4;q++)if(q!=j)t[k++]=s.c[i][q];sort(t.begin(),t.end());auto r=m.emplace(t,make_pair(i,j));if(!r.second){auto p=r.first->second;nb[i][j]=p.first;nb[p.first][p.second]=i;}}}
    int deg[16]={0},told[16]={0};for(auto&c:s.c)for(int v:c)deg[v]++;if(keep)for(int x:s.o)if(x>=0)told[x]++;for(int v=0;v<s.n;v++)deg[v]=deg[v]*32+told[v]*2+(s.o[v]>=0);array<int,4> lo{};vector<array<int,4>> key(n);for(int i=0;i<n;i++){for(int j=0;j<4;j++)key[i][j]=deg[s.c[i][j]];sort(key[i].begin(),key[i].end());if(!i||key[i]<lo)lo=key[i];}
    string best;int same=0;int p[4]={0,1,2,3};do for(int i=0;i<n;i++)if(key[i]==lo){bool ok=true;for(int j=0;j<3;j++)if(deg[s.c[i][p[j]]]>deg[s.c[i][p[j+1]]])ok=false;if(!ok)continue;int name[16];fill(name,name+16,-1);int k=0;for(int j=0;j<4;j++)name[s.c[i][p[j]]]=k++;vector<char> seen(n,0);vector<int> q{i};seen[i]=1;
        for(size_t h=0;h<q.size();h++){int c=q[h];array<int,4> o={0,1,2,3};sort(o.begin(),o.end(),[&](int a,int b){return name[s.c[c][a]]<name[s.c[c][b]];});for(int j:o){int d=nb[c][j];if(seen[d])continue;seen[d]=1;for(int v:s.c[d])if(name[v]<0)name[v]=k++;q.push_back(d);}}
        vector<array<char,4>> t(n);for(int c=0;c<n;c++){for(int j=0;j<4;j++)t[c][j]=name[s.c[c][j]];sort(t[c].begin(),t[c].end());}sort(t.begin(),t.end());string z(1,char(s.n));for(auto&c:t)z.append(c.data(),4);string y(s.n,0);for(int v=0;v<s.n;v++)y[name[v]]=s.o[v]<0?0:keep?1+name[s.o[v]]:1;z+=y;if(best.empty()||z<best){best=z;same=1;}else if(z==best)same++;}while(next_permutation(p,p+4));if(aut)*aut=same;return best;}
static Sp back(const string&z){Sp s;s.n=z[0];int S=(z.size()-1-s.n)/4;for(int i=0;i<S;i++)s.c.push_back({z[1+4*i],z[2+4*i],z[3+4*i],z[4+4*i]});for(int v=0;v<s.n;v++)s.o.push_back(int(z[1+4*S+v])-1);return s;}
unordered_map<string,int> id;vector<string> all;static int put(const Sp&s){string z=canon(s);auto r=id.emplace(z,(int)all.size());if(r.second)all.push_back(z);return r.first->second;}
int main(int c,char**v){N=atoi(v[1]);keep=atoi(v[2]);mark=c>3?atoi(v[3]):0;Sp f;f.n=5;f.o.assign(5,-1);for(int i=0;i<5;i++){W w;int k=0;for(int j=0;j<5;j++)if(j!=i)w[k++]=j;f.c.push_back(w);}put(f);
    auto work=[&](size_t i,bool beyond){Sp s=back(all[i]);bool top=s.n==N&&!beyond;if(top&&mark!=2)return;int n=s.c.size();map<vector<int>,vector<int>> at;for(int a=0;a<n;a++)for(int m=1;m<16;m++){vector<int> t;for(int j=0;j<4;j++)if(m>>j&1)t.push_back(s.c[a][j]);sort(t.begin(),t.end());at[t].push_back(a);}
        auto say=[&](int k,const Sp&o,const vector<int>&at){printf("e %zu %d %d",i,k,put(o));for(int x:at)printf(" %d",x);printf("\n");};auto used=[&](int a,int b){return keep&&(s.o[a]==b||s.o[b]==a);};vector<int> told(s.n,0);if(keep)for(int x:s.o)if(x>=0)told[x]++;
        for(auto&x:at){auto t=x.first;auto&q=x.second;vector<int> u;for(int a:q)for(int y:s.c[a])if(find(t.begin(),t.end(),y)==t.end()&&find(u.begin(),u.end(),y)==u.end())u.push_back(y);sort(u.begin(),u.end());
            auto space=[&](int k,vector<vector<int>> wr){Sp o;o.n=s.n;o.o=s.o;if(k==1){o.n++;o.o.push_back(-1);}for(int a=0;a<n;a++)if(find(q.begin(),q.end(),a)==q.end())o.c.push_back(s.c[a]);for(auto&w:wr)o.c.push_back({w[0],w[1],w[2],w[3]});vector<int> tt=t;tt.insert(tt.end(),u.begin(),u.end());if(mark&&(k==2||k==3)){int a=k==2?u[0]:t[0],b=k==2?u[1]:t[1];if(s.o[a]>=0&&s.o[b]>=0)k+=keep&&s.o[a]!=s.o[b]?20:10;if(mark==4){int na=0,nb=0;for(auto&w:s.c)for(int y:w){if(find(w.begin(),w.end(),a)!=w.end())na|=1<<y;if(find(w.begin(),w.end(),b)!=w.end())nb|=1<<y;}int both=__builtin_popcount(na&nb&~(1<<a|1<<b));if(both<3)abort();if(both&1)k+=100;}}if(k==4){int g=t[0];for(auto&w:o.c)for(int&y:w)if(y>g)y--;o.o.erase(o.o.begin()+g);if(keep)for(int&y:o.o)if(y>g)y--;o.n--;}say(k,o,tt);};
            if(top&&t.size()!=1)continue;if(t.size()==4){vector<vector<int>> w;for(int j=0;j<4;j++){vector<int> z{s.n};for(int m=0;m<4;m++)if(m!=j)z.push_back(t[m]);w.push_back(z);}space(1,w);}
            if(t.size()==3&&!at.count(u)){vector<vector<int>> w;for(int a:t){vector<int> z=u;for(int b:t)if(b!=a)z.push_back(b);w.push_back(z);}space(2,w);}
            if(t.size()==2&&q.size()==3&&!at.count(u)&&!used(t[0],t[1])){vector<vector<int>> w;for(int a:t){vector<int> z=u;z.push_back(a);w.push_back(z);}space(3,w);}
            if(t.size()==1&&q.size()==4&&!at.count(u)&&s.o[t[0]]<0)space(4,{u});
            if(t.size()==2){int a=t[0],b=t[1];if(s.o[a]<0&&s.o[b]<0){Sp o=s;o.o[a]=keep?b:0;o.o[b]=keep?a:0;say(6,o,t);}
                for(int h=0;h<2;h++){int r=h?a:b,g=h?b:a;if(s.o[r]<0&&s.o[g]>=0){Sp o=s;o.o[r]=keep?g:0;say(5,o,t);}if(s.o[r]>=0&&s.o[g]>=0&&(!keep||(s.o[r]==g&&told[r]==0))){Sp o=s;o.o[r]=-1;say(5,o,t);}}
                if(s.o[a]>=0&&s.o[b]>=0&&(!keep||(s.o[a]==b&&s.o[b]==a&&told[a]==1&&told[b]==1))){Sp o=s;o.o[a]=o.o[b]=-1;say(6,o,t);}}}};
    for(size_t i=0;i<all.size();i++)work(i,false);if(mark==3){vector<size_t> q;size_t i;while(scanf("%zu",&i)==1)q.push_back(i);for(size_t i:q)work(i,true);}
    if(mark==4)for(size_t i=0;i<all.size();i++){Sp s=back(all[i]);if(s.n==N)continue;for(int v=0;v<s.n;v++){int nb=0,from=0,cells=0,told=0;for(auto&w:s.c)if(find(w.begin(),w.end(),v)!=w.end()){cells++;for(int y:w)if(y!=v)nb|=1<<y;}int hold=0;for(int y=0;y<s.n;y++)if(nb>>y&1&&s.o[y]>=0){hold++;from|=1<<s.o[y];}if(keep)for(int y=0;y<s.n;y++)told+=s.o[y]==v;
        printf("s %zu %d %d %d %d %d %d %d\n",i,v,__builtin_popcount(nb),cells,s.o[v]>=0,hold,keep?__builtin_popcount(from):0,told);}}
    for(size_t i=0;i<all.size();i++){Sp s=back(all[i]);int a,h=0;canon(s,&a);for(int x:s.o)h+=x>=0;printf("n %zu %d %zu %d %d",i,s.n,s.c.size(),h,a);if(mark){fill(s.o.begin(),s.o.end(),-1);static unordered_map<string,int> of;printf(" %d",of.emplace(canon(s),(int)of.size()).first->second);}printf("\n");}}
