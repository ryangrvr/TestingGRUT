// Five-site cells in which each link carries 0 or 1, and every triangle has an even number of ones. That is the same as giving every site one of two colours, up to swapping them all: a link carries 1 if its ends differ.
// Argument: largest number of sites. Output: "n number sites" for each space with its links, "s space wall sites" for each wall, and for each writing "e space k walls : (space, sites written, unlike sites in the cell: 0, 1 or 2) ..."
#include <cstdio>
#include <vector>
#include <array>
#include <map>
#include <unordered_map>
#include <set>
#include <string>
#include <algorithm>
#include <cstdlib>
using namespace std;typedef array<signed char,4> W;struct Sp{int n;vector<W> c;vector<char> o;};// sites, walls, colours
string canon(const Sp&s){int n=s.c.size();vector<array<int,4>> nb(n);{map<array<int,3>,pair<int,int>> m;for(int i=0;i<n;i++)for(int j=0;j<4;j++){array<int,3> t;int k=0;for(int q=0;q<4;q++)if(q!=j)t[k++]=s.c[i][q];sort(t.begin(),t.end());auto r=m.emplace(t,make_pair(i,j));if(!r.second){auto p=r.first->second;nb[i][j]=p.first;nb[p.first][p.second]=i;}}}
    int deg[64]={0};for(auto&c:s.c)for(int v:c)deg[v]++;array<int,4> lo{};vector<array<int,4>> key(n);for(int i=0;i<n;i++){for(int j=0;j<4;j++)key[i][j]=deg[s.c[i][j]];sort(key[i].begin(),key[i].end());if(!i||key[i]<lo)lo=key[i];}
    string best;int p[4]={0,1,2,3};do for(int i=0;i<n;i++)if(key[i]==lo){bool ok=true;for(int j=0;j<3;j++)if(deg[s.c[i][p[j]]]>deg[s.c[i][p[j+1]]])ok=false;if(!ok)continue;int name[64];fill(name,name+64,-1);int k=0;for(int j=0;j<4;j++)name[s.c[i][p[j]]]=k++;vector<char> seen(n,0);vector<int> q{i};seen[i]=1;
        for(size_t h=0;h<q.size();h++){int c=q[h];array<int,4> o={0,1,2,3};sort(o.begin(),o.end(),[&](int a,int b){return name[s.c[c][a]]<name[s.c[c][b]];});for(int j:o){int d=nb[c][j];if(seen[d])continue;seen[d]=1;for(int v:s.c[d])if(name[v]<0)name[v]=k++;q.push_back(d);}}
        vector<array<char,4>> t(n);for(int c=0;c<n;c++){for(int j=0;j<4;j++)t[c][j]=name[s.c[c][j]];sort(t[c].begin(),t[c].end());}sort(t.begin(),t.end());string z(1,char(s.n));for(auto&c:t)z.append(c.data(),4);if(best.size()&&z.compare(0,z.size(),best,0,z.size())>0)continue;string y(s.n,0);for(int v=0;v<s.n;v++)y[name[v]]=s.o[v];if(y[0])for(auto&x:y)x=!x;z+=y;if(best.empty()||z<best)best=z;}while(next_permutation(p,p+4));return best;}
Sp back(const string&z){Sp s;s.n=z[0];int S=(z.size()-1-s.n)/4;for(int i=0;i<S;i++){W w;for(int j=0;j<4;j++)w[j]=z[1+4*i+j];s.c.push_back(w);}for(int v=0;v<s.n;v++)s.o.push_back(z[1+4*S+v]);return s;}
struct Wr{int k;vector<int> read;vector<Sp> out;vector<int> kind;};
vector<Wr> writings(const Sp&s,bool colours){vector<Wr> r;int n=s.c.size();map<set<int>,vector<int>> at;for(int i=0;i<n;i++)for(int m=1;m<16;m++){set<int> t;for(int j=0;j<4;j++)if(m>>j&1)t.insert(s.c[i][j]);at[t].push_back(i);}
    auto add=[&](int k,vector<int> rd,vector<set<int>> wr,set<int> cell){Wr w;w.k=k;w.read=rd;for(int c=0;c<(k==1&&colours?2:1);c++){Sp o;o.n=s.n+(k==1);o.o=s.o;if(k==1)o.o.push_back(c);for(int i=0;i<n;i++)if(find(rd.begin(),rd.end(),i)==rd.end())o.c.push_back(s.c[i]);for(auto&t:wr){W x;int j=0;for(int v:t)x[j++]=v;o.c.push_back(x);}int ones=0;for(int v:cell)ones+=o.o[v];w.kind.push_back(min(ones,5-ones));
            if(k==4){int gone=-1;vector<char> is(s.n,0);for(auto&t:o.c)for(int v:t)is[v]=1;for(int v=0;v<s.n;v++)if(!is[v])gone=v;for(auto&t:o.c)for(auto&v:t)if(v>gone)v--;o.o.erase(o.o.begin()+gone);o.n--;}w.out.push_back(o);}r.push_back(w);};
    for(int i=0;i<n;i++){vector<set<int>> w;set<int> cell{s.n};for(int v:s.c[i])cell.insert(v);for(int j=0;j<4;j++){set<int> t{s.n};for(int q=0;q<4;q++)if(q!=j)t.insert(s.c[i][q]);w.push_back(t);}add(1,{i},w,cell);}
    for(auto&x:at){const set<int>&t=x.first;auto&q=x.second;set<int> u,cell=t;for(int c:q)for(int v:s.c[c])if(!t.count(v))u.insert(v);cell.insert(u.begin(),u.end());vector<set<int>> w;for(int a:t){set<int> z=u;if(t.size()==3){z=t;z.erase(a);z.insert(u.begin(),u.end());}else if(t.size()==2)z.insert(a);w.push_back(z);}
        if((t.size()==3||(t.size()==2&&q.size()==3)||(t.size()==1&&q.size()==4))&&!at.count(u))add(t.size()==3?2:t.size()==2?3:4,q,w,cell);}return r;}
int N;unordered_map<string,int> id;vector<string> all;int put(const Sp&s){string z=canon(s);auto r=id.emplace(z,(int)all.size());if(r.second)all.push_back(z);return r.first->second;}
int main(int c,char**v){N=atoi(v[1]);Sp f;f.n=5;f.o.assign(5,0);for(int i=0;i<5;i++){W w;int k=0;for(int j=0;j<5;j++)if(j!=i)w[k++]=j;f.c.push_back(w);}vector<string> shapes{canon(f)};set<string> seen(shapes.begin(),shapes.end());
    for(size_t i=0;i<shapes.size();i++){Sp s=back(shapes[i]);for(auto&w:writings(s,false))if(w.out[0].n<N){string z=canon(w.out[0]);if(seen.insert(z).second)shapes.push_back(z);}}
    stable_sort(shapes.begin(),shapes.end(),[](const string&a,const string&b){return a[0]<b[0];});vector<int> todo;for(auto&z:shapes){Sp s=back(z);for(int m=0;m<1<<(s.n-1);m++){for(int q=0;q<s.n;q++)s.o[q]=q?m>>(q-1)&1:0;size_t b=all.size();int i=put(s);if(all.size()>b)todo.push_back(i);}}
    for(int i:todo){Sp s=back(all[i]);for(size_t w=0;w<s.c.size();w++)printf("s %d %zu %d %d %d %d\n",i,w,s.c[w][0],s.c[w][1],s.c[w][2],s.c[w][3]);for(auto&w:writings(s,true)){string l="e "+to_string(i)+" "+to_string(w.k);for(int x:w.read)l+=" "+to_string(x);l+=" :";for(size_t q=0;q<w.out.size();q++)l+=" "+to_string(put(w.out[q]))+" "+to_string(w.k==1)+" "+to_string(w.kind[q]);puts(l.c_str());}}
    for(size_t i=0;i<all.size();i++)printf("n %zu %d\n",i,(int)all[i][0]);}
