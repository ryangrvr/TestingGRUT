// Spaces whose sites can hold something: every closed three-dimensional space of at most N sites, each site blank (0) or holding (1). The law:
//   writings of space as before (not twice while open), but a new site is written blank, and so, read the other way, only a blank site can be sealed
//   copying along links: a site that holds can write into a blank neighbour, and can clear a neighbour that holds
// Arguments: N, and 1 if a writing of space needs a site that holds among the sites that are there before and after it. Output: "s id sites cells holding symmetries crowds..." and "m id kind: number-of-ways target ..." kinds: w for writings, c for copying
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <algorithm>
using namespace std;typedef array<signed char,4> W;struct Sp{int n;vector<W> c;vector<char> o;};
static string canon(const Sp&s,int*aut=nullptr){int n=s.c.size();static int nb[64][4];{static int key[4096];static int slot[4096];fill(key,key+4096,-1);auto h=[&](int a,int b,int c){return a*256+b*16+c;};for(int i=0;i<n;i++)for(int j=0;j<4;j++){int t[3],k=0;for(int q=0;q<4;q++)if(q!=j)t[k++]=s.c[i][q];sort(t,t+3);int z=h(t[0],t[1],t[2]);if(key[z]<0){key[z]=i;slot[z]=j;}else{nb[i][j]=key[z];nb[key[z]][slot[z]]=i;}}}
    int deg[16]={0};for(auto&c:s.c)for(int v:c)deg[v]+=2;for(int v=0;v<s.n;v++)deg[v]=deg[v]*2+s.o[v];array<int,4> lo{};static array<int,4> key[64];for(int i=0;i<n;i++){for(int j=0;j<4;j++)key[i][j]=deg[s.c[i][j]];sort(key[i].begin(),key[i].end());if(!i||key[i]<lo)lo=key[i];}
    string best;int same=0;int p[4]={0,1,2,3};do for(int i=0;i<n;i++)if(key[i]==lo){bool ok=true;for(int j=0;j<3;j++)if(deg[s.c[i][p[j]]]>deg[s.c[i][p[j+1]]])ok=false;if(!ok)continue;int name[16];fill(name,name+16,-1);int k=0;for(int j=0;j<4;j++)name[s.c[i][p[j]]]=k++;bool seen[64]={0};int q[64],t=0;q[t++]=i;seen[i]=1;
        for(int h=0;h<t;h++){int c=q[h];int o[4]={0,1,2,3};sort(o,o+4,[&](int a,int b){return name[s.c[c][a]]<name[s.c[c][b]];});for(int j:o){int d=nb[c][j];if(seen[d])continue;seen[d]=1;for(int v:s.c[d])if(name[v]<0)name[v]=k++;q[t++]=d;}}
        unsigned short w[64];for(int c=0;c<n;c++){int a[4];for(int j=0;j<4;j++)a[j]=name[s.c[c][j]];sort(a,a+4);w[c]=a[0]<<12|a[1]<<8|a[2]<<4|a[3];}sort(w,w+n);string z(1,char(s.n));for(int c=0;c<n;c++){z.push_back(char(w[c]>>8));z.push_back(char(w[c]&255));}string y(s.n,0);for(int v=0;v<s.n;v++)y[name[v]]=s.o[v];z+=y;if(best.empty()||z<best){best=z;same=1;}else if(z==best)same++;}while(next_permutation(p,p+4));
    if(aut)*aut=same;return best;}
static Sp back(const string&z){Sp s;s.n=z[0];int S=(z.size()-1-s.n)/2;for(int i=0;i<S;i++){int w=(unsigned char)z[1+2*i]<<8|(unsigned char)z[2+2*i];s.c.push_back({(signed char)(w>>12),(signed char)(w>>8&15),(signed char)(w>>4&15),(signed char)(w&15)});}for(int v=0;v<s.n;v++)s.o.push_back(z[1+2*S+v]);return s;}
int N;bool need;unordered_map<string,int> id;vector<string> all;int put(const Sp&s){string z=canon(s);auto r=id.emplace(z,(int)all.size());if(r.second)all.push_back(z);return r.first->second;}
int main(int c,char**v){N=atoi(v[1]);need=c>2&&atoi(v[2]);Sp f;f.n=5;f.o.assign(5,0);for(int i=0;i<5;i++){W w;int k=0;for(int j=0;j<5;j++)if(j!=i)w[k++]=j;f.c.push_back(w);}put(f);f.o[0]=1;put(f);
    for(size_t i=0;i<all.size();i++){Sp s=back(all[i]);int n=s.c.size();map<int,int> w,cp;int at4[16][16]={{0}};map<int,vector<int>> at;auto code=[&](vector<int> t){int z=0;for(int v:t)z=z*16+v+1;return z;};
        for(int a=0;a<n;a++)for(int m=1;m<16;m++){vector<int> t;for(int j=0;j<4;j++)if(m>>j&1)t.push_back(s.c[a][j]);sort(t.begin(),t.end());at[code(t)].push_back(a);}
        auto go=[&](int k,const vector<int>&rd,vector<vector<int>> wr,const vector<int>&stay){if(need){bool h=false;for(int v:stay)h|=s.o[v];if(!h)return;}Sp o;o.n=s.n+(k==1);if(o.n>N)return;o.o=s.o;if(k==1)o.o.push_back(0);for(int a=0;a<n;a++)if(find(rd.begin(),rd.end(),a)==rd.end())o.c.push_back(s.c[a]);for(auto&t:wr){W x;for(int j=0;j<4;j++)x[j]=t[j];o.c.push_back(x);}
            if(k==4){bool is[16]={0};for(auto&t:o.c)for(int v:t)is[v]=1;int g=-1;for(int v=0;v<s.n;v++)if(!is[v])g=v;if(s.o[g])return;for(auto&t:o.c)for(auto&v:t)if(v>g)v--;o.o.erase(o.o.begin()+g);o.n--;}w[put(o)]++;};
        for(int a=0;a<n;a++){vector<vector<int>> wr;vector<int> st;for(int v:s.c[a])st.push_back(v);for(int j=0;j<4;j++){vector<int> t{s.n};for(int q=0;q<4;q++)if(q!=j)t.push_back(s.c[a][q]);wr.push_back(t);}go(1,{a},wr,st);}
        for(auto&x:at){vector<int> t;for(int z=x.first;z;z/=16)t.push_back(z%16-1);auto&q=x.second;if(t.size()==4)continue;if((t.size()==2&&q.size()!=3)||(t.size()==1&&q.size()!=4))continue;vector<int> u;for(int a:q)for(int v:s.c[a])if(find(t.begin(),t.end(),v)==t.end()&&find(u.begin(),u.end(),v)==u.end())u.push_back(v);sort(u.begin(),u.end());if(at.count(code(u)))continue;vector<vector<int>> wr;vector<int> st=u;if(t.size()>1)st.insert(st.end(),t.begin(),t.end());
            if(t.size()==3){for(int a:t){vector<int> z=u;for(int b:t)if(b!=a)z.push_back(b);wr.push_back(z);}go(2,q,wr,st);}if(t.size()==2){for(int a:t){vector<int> z=u;z.push_back(a);wr.push_back(z);}go(3,q,wr,st);}if(t.size()==1)go(4,q,{u},st);
            }
        for(auto&x:at){int z=x.first;if(z<17||z>=4096)continue;if(z>=256+16)continue;int b=z%16-1,a=z/16-1;for(int k=0;k<2;k++){int r=k?a:b,h=k?b:a;if(!s.o[h])continue;Sp o=s;o.o[r]=!s.o[r];cp[put(o)]++;}}
        int aut;canon(s,&aut);int h=0,deg[16]={0};for(char x:s.o)h+=x;for(auto&t:s.c)for(int v:t)deg[v]++;printf("s %zu %d %d %d %d",i,s.n,n,h,aut);for(int v=0;v<s.n;v++)printf(" %d",deg[v]);printf("\n");printf("m %zu w",i);for(auto&x:w)printf(" %d %d",x.second,x.first);printf("\nm %zu c",i);for(auto&x:cp)printf(" %d %d",x.second,x.first);printf("\n");}
}
