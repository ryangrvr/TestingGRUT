// The combined rule with ties: spaces, and which of their links are tied. A tie between two neighbours can be made or undone if one of the two has no other tie. A place holds if it has a tie.
// A new site is blank and a new link untied, so only a blank site can be sealed and only an untied link can go. Made from combined.cpp, and lists the same way. Argument: the largest number of sites, at most 8
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <map>
#include <string>
#include <unordered_map>
#include <algorithm>
using namespace std;typedef array<int,4> W;struct Sp{int n;vector<W> c;vector<int> o;};// o: with which sites it is tied, one bit for each
#define ties __builtin_popcount
bool keep;int mark,N;
static string canon(const Sp&s,int*aut=nullptr){int n=s.c.size();vector<array<int,4>> nb(n);{map<array<int,3>,pair<int,int>> m;for(int i=0;i<n;i++)for(int j=0;j<4;j++){array<int,3> t;int k=0;for(int q=0;q<4;q++)if(q!=j)t[k++]=s.c[i][q];sort(t.begin(),t.end());auto r=m.emplace(t,make_pair(i,j));if(!r.second){auto p=r.first->second;nb[i][j]=p.first;nb[p.first][p.second]=i;}}}
    int deg[16]={0},told[16]={0};for(auto&c:s.c)for(int v:c)deg[v]++;for(int v=0;v<s.n;v++)deg[v]=deg[v]*32+ties(s.o[v]);array<int,4> lo{};vector<array<int,4>> key(n);for(int i=0;i<n;i++){for(int j=0;j<4;j++)key[i][j]=deg[s.c[i][j]];sort(key[i].begin(),key[i].end());if(!i||key[i]<lo)lo=key[i];}
    string best;int same=0;int p[4]={0,1,2,3};do for(int i=0;i<n;i++)if(key[i]==lo){bool ok=true;for(int j=0;j<3;j++)if(deg[s.c[i][p[j]]]>deg[s.c[i][p[j+1]]])ok=false;if(!ok)continue;int name[16];fill(name,name+16,-1);int k=0;for(int j=0;j<4;j++)name[s.c[i][p[j]]]=k++;vector<char> seen(n,0);vector<int> q{i};seen[i]=1;
        for(size_t h=0;h<q.size();h++){int c=q[h];array<int,4> o={0,1,2,3};sort(o.begin(),o.end(),[&](int a,int b){return name[s.c[c][a]]<name[s.c[c][b]];});for(int j:o){int d=nb[c][j];if(seen[d])continue;seen[d]=1;for(int v:s.c[d])if(name[v]<0)name[v]=k++;q.push_back(d);}}
        vector<array<char,4>> t(n);for(int c=0;c<n;c++){for(int j=0;j<4;j++)t[c][j]=name[s.c[c][j]];sort(t[c].begin(),t[c].end());}sort(t.begin(),t.end());string z(1,char(s.n));for(auto&c:t)z.append(c.data(),4);string y(s.n,0);for(int v=0;v<s.n;v++){int b=0;for(int x=0;x<s.n;x++)if(s.o[v]>>x&1)b|=1<<name[x];y[name[v]]=char(b);}z+=y;if(best.empty()||z<best){best=z;same=1;}else if(z==best)same++;}while(next_permutation(p,p+4));if(aut)*aut=same;return best;}
static Sp back(const string&z){Sp s;s.n=z[0];int S=(z.size()-1-s.n)/4;for(int i=0;i<S;i++)s.c.push_back({z[1+4*i],z[2+4*i],z[3+4*i],z[4+4*i]});for(int v=0;v<s.n;v++)s.o.push_back((unsigned char)z[1+4*S+v]);return s;}
unordered_map<string,int> id;vector<string> all;static int put(const Sp&s){string z=canon(s);auto r=id.emplace(z,(int)all.size());if(r.second)all.push_back(z);return r.first->second;}
int main(int c,char**v){N=atoi(v[1]);keep=1;mark=0;Sp f;f.n=5;f.o.assign(5,0);for(int i=0;i<5;i++){W w;int k=0;for(int j=0;j<5;j++)if(j!=i)w[k++]=j;f.c.push_back(w);}put(f);
    auto work=[&](size_t i,bool beyond){Sp s=back(all[i]);bool top=s.n==N&&!beyond;if(top&&mark!=2)return;int n=s.c.size();map<vector<int>,vector<int>> at;for(int a=0;a<n;a++)for(int m=1;m<16;m++){vector<int> t;for(int j=0;j<4;j++)if(m>>j&1)t.push_back(s.c[a][j]);sort(t.begin(),t.end());at[t].push_back(a);}
        auto say=[&](int k,const Sp&o,const vector<int>&at){printf("e %zu %d %d",i,k,put(o));for(int x:at)printf(" %d",x);printf("\n");};auto used=[&](int a,int b){return s.o[a]>>b&1;};
        for(auto&x:at){auto t=x.first;auto&q=x.second;vector<int> u;for(int a:q)for(int y:s.c[a])if(find(t.begin(),t.end(),y)==t.end()&&find(u.begin(),u.end(),y)==u.end())u.push_back(y);sort(u.begin(),u.end());
            auto space=[&](int k,vector<vector<int>> wr){Sp o;o.n=s.n;o.o=s.o;if(k==1){o.n++;o.o.push_back(0);}for(int a=0;a<n;a++)if(find(q.begin(),q.end(),a)==q.end())o.c.push_back(s.c[a]);for(auto&w:wr)o.c.push_back({w[0],w[1],w[2],w[3]});vector<int> tt=t;tt.insert(tt.end(),u.begin(),u.end());if(k==4){int g=t[0];for(auto&w:o.c)for(int&y:w)if(y>g)y--;o.o.erase(o.o.begin()+g);for(int&y:o.o)y=(y&((1<<g)-1))|(y>>(g+1)<<g);o.n--;}say(k,o,tt);};
            if(top&&t.size()!=1)continue;if(t.size()==4){vector<vector<int>> w;for(int j=0;j<4;j++){vector<int> z{s.n};for(int m=0;m<4;m++)if(m!=j)z.push_back(t[m]);w.push_back(z);}space(1,w);}
            if(t.size()==3&&!at.count(u)){vector<vector<int>> w;for(int a:t){vector<int> z=u;for(int b:t)if(b!=a)z.push_back(b);w.push_back(z);}space(2,w);}
            if(t.size()==2&&q.size()==3&&!at.count(u)&&!used(t[0],t[1])){vector<vector<int>> w;for(int a:t){vector<int> z=u;z.push_back(a);w.push_back(z);}space(3,w);}
            if(t.size()==1&&q.size()==4&&!at.count(u)&&!s.o[t[0]])space(4,{u});
            if(t.size()==2){int a=t[0],b=t[1];bool on=used(a,b);int p=ties(s.o[a]),q=ties(s.o[b]);if(on?p==1||q==1:!p||!q){Sp o=s;o.o[a]^=1<<b;o.o[b]^=1<<a;say(p==on&&q==on?6:5,o,t);}}}};
    for(size_t i=0;i<all.size();i++)work(i,false);
    for(size_t i=0;i<all.size();i++){Sp s=back(all[i]);int a,h=0;canon(s,&a);for(int x:s.o)h+=x>0;printf("n %zu %d %zu %d %d",i,s.n,s.c.size(),h,a);printf("\n");}}
