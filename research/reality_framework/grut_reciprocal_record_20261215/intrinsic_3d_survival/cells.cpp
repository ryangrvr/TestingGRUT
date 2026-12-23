// A closed network made of cells. A cell is D+1 sites that are all linked to each other. No coordinates, distances or frames exist anywhere.
// Local moves replace k cells around a shared face by D+2-k others (Pachner moves). Weight exp(a N0 - b M - c N): N0 sites, N cells,
// M cells with D of their sites in one layer. c is tuned to hold N near its target.
//   layered=0  any such move.
//   layered=1  every site keeps the layer in which it was made. Every cell joins two successive layers, and each layer stays a closed (D-1)-dimensional
//              shape. Some moves need one cell inside a single layer on the way. They are proposed as a pair of steps.
//   layered=2  as 1, but a site may have no successors, so layers can carry loose ends.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <vector>
#include <string>
#include <map>
#include <set>
#include <algorithm>
#include <unordered_set>
#include <random>
using namespace std;
#ifndef D
#define D 3
#endif
struct Cell{int v[D+1],n[D+1];};typedef vector<double> Vec;
vector<Cell> C;vector<int> layer,freeV;int N0=0,N1=0,T=0,layered=0;long M=0;int one=0;struct Rng{uint64_t s[4];static uint64_t rot(uint64_t x,int k){return (x<<k)|(x>>(64-k));}// xoshiro256++, seeded through splitmix64
    void seed(uint64_t x){for(auto&v:s){x+=0x9E3779B97F4A7C15ull;uint64_t z=x;z=(z^(z>>30))*0xBF58476D1CE4E5B9ull;z=(z^(z>>27))*0x94D049BB133111EBull;v=z^(z>>31);}}
    uint64_t operator()(){uint64_t r=rot(s[0]+s[3],23)+s[0],t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rot(s[3],45);return r;}} rng;
struct Links{// the set of links, in one flat table
    vector<uint64_t> t=vector<uint64_t>(1<<12,0);size_t n=0;size_t h(uint64_t k)const{return (k*0x9E3779B97F4A7C15ull)>>(64-__builtin_ctzll(t.size()));}
    bool count(uint64_t k)const{for(size_t i=h(k);t[i];i=(i+1)&(t.size()-1))if(t[i]==k)return true;return false;}
    void insert(uint64_t k){if(count(k))return;if(2*++n>t.size()){vector<uint64_t> o(2*t.size(),0);o.swap(t);n=1;for(uint64_t x:o)if(x)insert(x);}size_t i=h(k);while(t[i])i=(i+1)&(t.size()-1);t[i]=k;}
    void erase(uint64_t k){size_t m=t.size()-1,i=h(k);while(t[i]&&t[i]!=k)i=(i+1)&m;if(!t[i])return;n--;for(size_t j=i;;){t[i]=0;for(;;){j=(j+1)&m;if(!t[j])return;size_t g=h(t[j]);if(i<=j?(i<g&&g<=j):(i<g||g<=j))continue;break;}t[i]=t[j];i=j;}}
    size_t size()const{return n;}vector<uint64_t> all()const{vector<uint64_t> v;for(uint64_t x:t)if(x)v.push_back(x);return v;}};
Links E;
double U(){return (rng()>>11)*0x1p-53;}int R(int n){return int((unsigned __int128)rng()*unsigned(n)>>64);}
uint64_t key(int a,int b){if(a>b)swap(a,b);return (uint64_t(a)<<32)|unsigned(b);}
int at(const Cell&c,int v){for(int i=0;i<=D;i++)if(c.v[i]==v)return i;return -1;}
int kind(const int*t){// layers of a cell: 0 all the same, 1 D of them the same, 2 otherwise fine, -1 not two successive layers
    int a=t[0],b=-1,m=1;for(int i=1;i<=D;i++){if(t[i]==a)m++;else if(b<0)b=t[i];else if(t[i]!=b)return -1;}
    if(b<0)return 0;if((a+1)%T!=b&&(b+1)%T!=a)return -1;return m==1||m==D?1:2;}
int kindc(const Cell&c){int t[D+1];for(int i=0;i<=D;i++)t[i]=layer[c.v[i]];return kind(t);}
struct Move{int k,nf,F[D+2],L[D+2],s[D+2],lab;};// core F (nf=D+2-k sites), opposite sites L (k), cells s[i]=F+L-L[i]
bool build(Move&m,int s,int k,const int*o){// core = sites o[0..nf-1] of cell s
    const Cell&c=C[s];m.k=k;m.nf=D+2-k;m.lab=0;for(int i=0;i<m.nf;i++)m.F[i]=c.v[o[i]];
    if(k==1){m.s[0]=s;m.L[0]=-1;return true;}
    int w=-1;for(int i=0;i<k-1;i++){int j=o[m.nf+i],n=c.n[j];m.L[i]=c.v[j];m.s[i]=n;const Cell&d=C[n];int x=-1;for(int q=0;q<=D;q++)if(at(c,d.v[q])<0){x=d.v[q];break;}
        if(x<0||(w>=0&&x!=w))return false;w=x;}
    m.L[k-1]=w;m.s[k-1]=s;for(int i=0;i<k;i++)for(int j=0;j<i;j++)if(m.s[i]==m.s[j])return false;
    if(k==2)return !E.count(key(m.L[0],m.L[1]));
    static vector<int> q,seen;static int stamp=0;if(seen.size()<C.size())seen.resize(2*C.size()+1000,0);stamp++;q.assign(1,s);seen[s]=stamp;// L must not be a face already
    for(size_t h=0;h<q.size();h++){const Cell&d=C[q[h]];int g=0;for(int i=0;i<k;i++)g+=at(d,m.L[i])>=0;if(g==k)return false;
        for(int j=0;j<=D;j++)if(d.v[j]!=m.L[0]&&d.v[j]!=m.L[1]&&seen[d.n[j]]!=stamp){seen[d.n[j]]=stamp;q.push_back(d.n[j]);}}
    return true;}
void shuffle5(int*o){for(int i=0;i<=D;i++)o[i]=i;for(int i=0;i<=D;i++)swap(o[i],o[i+R(D+1-i)]);}
struct Change{int d0,d,dM,bad;bool ok;};
Change weigh(const Move&m){Change r{(m.k==1)-(m.k==D+1),m.nf-m.k,0,0,true};if(!layered)return r;int t[D+1],lf[D+2],ll[D+2];
    for(int i=0;i<m.nf;i++)lf[i]=layer[m.F[i]];for(int i=0;i<m.k;i++)ll[i]=m.k==1?m.lab:layer[m.L[i]];
    for(int f=0;f<m.nf;f++){int c=0;for(int i=0;i<m.k;i++)t[c++]=ll[i];for(int i=0;i<m.nf;i++)if(i!=f)t[c++]=lf[i];int g=kind(t);if(g<0){r.ok=false;return r;}r.dM+=g==1;r.bad+=g==0;}
    for(int l=0;l<m.k;l++){int c=0;for(int i=0;i<m.nf;i++)t[c++]=lf[i];for(int i=0;i<m.k;i++)if(i!=l)t[c++]=ll[i];int g=kind(t);r.dM-=g==1;r.bad-=g==0;}
    return r;}
void drop(int s){int l=C.size()-1;if(s!=l){for(int j=0;j<=D;j++){Cell&d=C[C[l].n[j]];for(int q=0;q<=D;q++)if(d.n[q]==l&&at(C[l],d.v[q])<0)d.n[q]=s;}C[s]=C[l];}C.pop_back();}
int bad=-1;// index of the one-layer cell, if any
void apply(Move&m){int k=m.k,nf=m.nf;
    if(k==1){int v;if(freeV.size()){v=freeV.back();freeV.pop_back();}else{v=layer.size();layer.push_back(0);}m.L[0]=v;layer[v]=m.lab;}
    int ext[D+2][D+2],back[D+2][D+2],id[D+2];
    for(int i=0;i<k;i++)for(int f=0;f<nf;f++){const Cell&c=C[m.s[i]];int e=c.n[at(c,m.F[f])];ext[i][f]=e;const Cell&d=C[e];int p=-1;for(int q=0;q<=D;q++)if(d.n[q]==m.s[i]&&at(c,d.v[q])<0)p=q;back[i][f]=p;}
    if(layered)for(int i=0;i<k;i++){int g=kindc(C[m.s[i]]);M-=g==1;one-=g==0;}
    for(int f=0;f<nf;f++){if(f<k)id[f]=m.s[f];else{id[f]=C.size();C.push_back(Cell());}}
    bad=-1;for(int f=0;f<nf;f++){Cell&c=C[id[f]];int p=0;for(int i=0;i<k;i++){c.v[p]=m.L[i];c.n[p++]=ext[i][f];C[ext[i][f]].n[back[i][f]]=id[f];}for(int i=0;i<nf;i++)if(i!=f){c.v[p]=m.F[i];c.n[p++]=id[i];}
        if(layered){int g=kindc(c);M+=g==1;one+=g==0;if(g==0)bad=id[f];}}
    if(k==1){N0++;N1+=D+1;for(int i=0;i<nf;i++)E.insert(key(m.L[0],m.F[i]));}
    if(k==2){N1++;E.insert(key(m.L[0],m.L[1]));}
    if(k==D){N1--;E.erase(key(m.F[0],m.F[1]));}
    if(k==D+1){N0--;N1-=D+1;for(int i=0;i<k;i++)E.erase(key(m.L[i],m.F[0]));freeV.push_back(m.F[0]);}
    if(k>nf){int z[D+2],c=0;for(int i=nf;i<k;i++)z[c++]=m.s[i];sort(z,z+c,greater<int>());for(int i=0;i<c;i++){if(bad==int(C.size())-1)bad=z[i];drop(z[i]);}}}
double ka,kb,kc,eps;int target;
double fix(double n){double x=n-target,c=.5/eps;return fabs(x)<c?eps*x*x:fabs(x)-.25/eps;}
double gain(const Change&c){double n=C.size();return ka*c.d0-kb*c.dM-kc*c.d-fix(n+c.d)+fix(n);}
int many(const int*v,int n){for(int i=1;i<n;i++)if(layer[v[i]]!=layer[v[0]])return 2;return 3;}
int pick(const int*v,int n){int a=layer[v[0]],b=a;for(int i=1;i<n;i++)if(layer[v[i]]!=a)b=layer[v[i]];if(a!=b)return U()<.5?a:b;return (a+R(3)-1+T)%T;}
bool level(const int*v,int n){for(int i=1;i<n;i++)if(layer[v[i]]!=layer[v[0]])return false;return true;}// all in one layer
int pack=0;bool outside(const Move&m){int x=abs(layer[m.F[0]]-T/2);return x>pack;}// packed start: growth only near one layer
long tried=0,done=0,pairs=0;
bool take(double g,int n,int d,double w){double x=g+w;if(d<=0&&x>=0)return true;x+=d?log1p(-double(d)/(n+d)):0;return x>=0||U()<exp(x);}
void inlayer(){// a move of the walls of one layer. A wall is D sites in one layer. k walls around shared sites become D+1-k, seen from the cells on both sides
    int n=C.size(),s=R(n),k=1+R(D);Change c{(k==1)-(k==D),2*D+2-4*k,2*(D+1-2*k),0,true};if(!take(gain(c),n,c.d,0))return;
    const Cell&x=C[s];int t[D+1];for(int i=0;i<=D;i++)t[i]=layer[x.v[i]];if(kind(t)!=1)return;int z=-1;for(int i=0;i<=D;i++){int m=0;for(int j=0;j<=D;j++)m+=t[j]==t[i];if(m==1)z=i;}
    int o[D+1],p=0;for(int i=0;i<=D;i++)if(i!=z)o[p++]=i;for(int i=0;i<D;i++)swap(o[i],o[i+R(D-i)]);// o[0..D-k] the shared sites
    int core[D],nc=D+1-k;for(int i=0;i<nc;i++)core[i]=x.v[o[i]];int home=layer[core[0]];if(pack&&c.d>=0&&abs(home-T/2)>pack)return;
    int q[D+1];for(int i=0;i<nc;i++)q[i]=o[i];q[nc]=z;for(int i=nc;i<D;i++)q[i+1]=o[i];Move a,b;if(!build(a,s,k,q))return;
    int s2=x.n[z];const Cell&y=C[s2];p=0;int r[D+1],e=nc+1;for(int i=0;i<nc;i++)r[p++]=at(y,core[i]);for(int i=0;i<=D;i++){int j=at(x,y.v[i]);if(j<0)r[nc]=i;else{bool in=false;for(int h=0;h<nc;h++)in|=y.v[i]==core[h];if(!in)r[e++]=i;}}
    if(!build(b,s2,k,r))return;for(int i=0;i<a.k&&k>1;i++){bool in=false;for(int j=0;j<b.k;j++)in|=a.L[i]==b.L[j];if(!in)return;}
    a.lab=home;Change w=weigh(a);if(!w.ok||w.bad!=1)return;apply(a);const Cell&u=C[bad];p=0;e=nc;for(int i=0;i<=D;i++){bool in=false;for(int h=0;h<nc;h++)in|=u.v[i]==core[h];if(in)r[p++]=i;else r[e++]=i;}
    Move f;if(!build(f,bad,k+1,r)){fprintf(stderr,"half move\n");exit(3);}apply(f);done++;pairs++;}
void step(){tried++;if(layered&&U()<.5)return inlayer();Move m;double w=0;int n=C.size(),s=R(n),k=layered==1?2+R(D-1):1+R(D+1),o[D+1];
    if(!layered||layered==1){Change c{(k==1)-(k==D+1),D+2-2*k,0,0,true};if(!take(gain(c),n,c.d,0))return;}// odds known from k alone
    shuffle5(o);if(!build(m,s,k,o))return;if(layered){if(k==1){m.lab=pick(m.F,m.nf);w=log(many(m.F,m.nf));}if(k==D+1)w=-log(many(m.L,k));}
    Change c=weigh(m);if(!c.ok||c.bad||(pack&&c.d>=0&&outside(m)))return;
    if(layered==1){if(c.dM||level(m.F,m.nf)||level(m.L,m.k))return;}else if(layered&&!take(gain(c),n,c.d,w))return;
    apply(m);done++;}
void ball(){// smallest closed shape: the surface of one cell of the next dimension
    layer.assign(D+2,0);for(int x=0;x<D+2;x++){Cell c;int p=0;for(int i=0;i<D+2;i++)if(i!=x){c.v[p]=i;c.n[p++]=i;}C.push_back(c);}
    N0=D+2;for(int i=0;i<D+2;i++)for(int j=0;j<i;j++)E.insert(key(i,j));N1=E.size();}
void start(){// layers are boundaries of a D-simplex, joined by prisms
    int V=D+1;layer.resize(T*V);for(int t=0;t<T;t++)for(int i=0;i<V;i++)layer[t*V+i]=t;
    for(int t=0;t<T;t++)for(int x=0;x<V;x++){int u[D],c=0;for(int i=0;i<V;i++)if(i!=x)u[c++]=i;
        for(int i=0;i<D;i++){Cell z;int p=0;for(int j=0;j<=i;j++)z.v[p++]=t*V+u[j];for(int j=i;j<D;j++)z.v[p++]=((t+1)%T)*V+u[j];C.push_back(z);}}
    map<vector<int>,pair<int,int>> f;for(size_t i=0;i<C.size();i++)for(int j=0;j<=D;j++){vector<int> k;for(int q=0;q<=D;q++)if(q!=j)k.push_back(C[i].v[q]);sort(k.begin(),k.end());
        auto it=f.find(k);if(it==f.end())f[k]={i,j};else{C[i].n[j]=it->second.first;C[it->second.first].n[it->second.second]=i;f.erase(it);}}
    if(f.size()){fprintf(stderr,"open start\n");exit(1);}
    N0=T*V;for(auto&c:C){for(int i=0;i<=D;i++)for(int j=0;j<i;j++)E.insert(key(c.v[i],c.v[j]));int g=kindc(c);M+=g==1;one+=g==0;}N1=E.size();}
void audit(){// every count and rule from scratch
    set<int> V;set<uint64_t> e;map<vector<int>,int> f;long mm=0;
    auto die=[](const char*s){fprintf(stderr,"audit: %s\n",s);exit(2);};
    for(size_t i=0;i<C.size();i++){for(int j=0;j<=D;j++){V.insert(C[i].v[j]);for(int q=0;q<j;q++){if(C[i].v[j]==C[i].v[q])die("repeat");e.insert(key(C[i].v[j],C[i].v[q]));}
            const Cell&d=C[C[i].n[j]];int p=0,b=0;for(int q=0;q<=D;q++){p+=at(d,C[i].v[q])>=0;b+=d.n[q]==int(i);}if(p!=D||b!=1||at(d,C[i].v[j])>=0)die("neighbor");}
        vector<int> k(C[i].v,C[i].v+D+1);sort(k.begin(),k.end());if(f[k]++)die("same cell twice");if(layered){int g=kindc(C[i]);if(g<=0)die("layer");mm+=g==1;}}
    if(int(V.size())!=N0||int(e.size())!=N1||e.size()!=E.size()||(layered&&mm!=M))die("counts");for(uint64_t x:e)if(!E.count(x))die("links");
    if(D==3&&N1!=N0+int(C.size()))die("Euler");if(D==3&&layered==1&&M!=4*(N0-2*T))die("spheres");
    if(layered==1){// each layer: its D-site faces have one cell on each side, and every site and link inside a layer lies on such a face
        set<int> v2;set<uint64_t> e2;set<vector<int>> t2,t3;for(auto&c:C)for(int i=0;i<=D;i++)for(int j=0;j<i;j++)for(int q=0;q<j;q++){int w[3]={c.v[i],c.v[j],c.v[q]};if(level(w,3)){vector<int> z(w,w+3);sort(z.begin(),z.end());t3.insert(z);}}for(auto&c:C)if(kindc(c)==1)for(int j=0;j<=D;j++){int t[D],p=0,s[D];for(int q=0;q<=D;q++)if(q!=j){s[p]=c.v[q];t[p++]=layer[c.v[q]];}bool same=true;for(int q=1;q<D;q++)same&=t[q]==t[0];if(!same)continue;
            int o=layer[c.v[j]],o2=-1;const Cell&d=C[c.n[j]];for(int q=0;q<=D;q++)if(at(c,d.v[q])<0)o2=layer[d.v[q]];if(!((o==(t[0]+1)%T&&(o2+1)%T==t[0])||(o2==(t[0]+1)%T&&(o+1)%T==t[0])))die("fold");
            for(int q=0;q<D;q++){v2.insert(s[q]);for(int x=0;x<q;x++){e2.insert(key(s[q],s[x]));for(int y=0;y<x;y++){vector<int> z{s[q],s[x],s[y]};sort(z.begin(),z.end());t2.insert(z);}}}}
        if(v2.size()!=V.size())die("loose site");size_t in=0;for(uint64_t x:e)in+=layer[x>>32]==layer[x&0xffffffff];if(in!=e2.size())die("loose link");if(t2!=t3)die("loose triangle");}}
struct Graph{vector<vector<int>> a;vector<int> lay;};
Graph sites(int only=-1){Graph g;vector<int> id(layer.size(),-1);auto get=[&](int v){if(id[v]<0){id[v]=g.a.size();g.a.push_back({});g.lay.push_back(layer[v]);}return id[v];};
    for(uint64_t x:E.all()){int a=x>>32,b=x&0xffffffff;if(only>=0&&(layer[a]!=only||layer[b]!=only))continue;a=get(a);b=get(b);g.a[a].push_back(b);g.a[b].push_back(a);}return g;}
Graph cells(){Graph g;g.a.resize(C.size());g.lay.assign(C.size(),0);for(size_t i=0;i<C.size();i++)g.a[i].assign(C[i].n,C[i].n+D+1);return g;}
Graph moment(int t){// one layer by itself: its walls, joined where they share a side. Read by turning around each side through the cells above
    Graph g;vector<int> id(C.size(),-1),w;auto odd=[&](const Cell&c){for(int i=0;i<=D;i++){int m=0;for(int j=0;j<=D;j++)m+=layer[c.v[j]]==layer[c.v[i]];if(m==1)return i;}return -1;};
    for(size_t i=0;i<C.size();i++){int z=odd(C[i]);if(z<0)continue;int l=layer[C[i].v[z?0:1]];if(l==t&&layer[C[i].v[z]]==(t+1)%T){id[i]=w.size();w.push_back(i);}}
    g.a.resize(w.size());g.lay.assign(w.size(),0);
    for(size_t i=0;i<w.size();i++){const Cell&c=C[w[i]];int z=odd(c);for(int j=0;j<=D;j++)if(j!=z){// leave out site j: cross the face opposite j, then keep turning around the shared side
            int side[D-1],p=0;for(int q=0;q<=D;q++)if(q!=z&&q!=j)side[p++]=c.v[q];int from=w[i],at0=c.n[j];while(id[at0]<0){const Cell&d=C[at0];int nx=-1;for(int q=0;q<=D;q++){bool in=false;for(int h=0;h<D-1;h++)in|=d.v[q]==side[h];if(!in&&d.n[q]!=from)nx=d.n[q];}from=at0;at0=nx;}
            g.a[i].push_back(id[at0]);}}
    return g;}
void look(const Graph&g,int src,int steps,Vec&ball,Vec&ret,double&mean,double&far,const vector<int>*from=nullptr){int n=g.a.size();if(from&&from->empty())from=nullptr;mean=far=0;ball.assign(200,0);ret.assign(steps+1,0);
    for(int s=0;s<src;s++){int o=from?(*from)[R(from->size())]:R(n);vector<int> d(n,-1),q{o};d[o]=0;double tot=0;for(size_t i=0;i<q.size();i++){int v=q[i];if(d[v]<200)ball[d[v]]+=1./src;tot+=d[v];for(int w:g.a[v])if(d[w]<0){d[w]=d[v]+1;q.push_back(w);}}
        mean+=tot/n/src;far+=double(d[q.back()])/src;
        Vec p(n,0),z(n);p[o]=1;for(int t=0;t<=steps;t++){ret[t]+=p[o]/src;for(int v=0;v<n;v++)z[v]=p[v]*.5;for(int v=0;v<n;v++)if(p[v]>0){double x=.5*p[v]/g.a[v].size();for(int w:g.a[v])z[w]+=x;}p.swap(z);}}}
int main(int argc,char**argv){map<string,double> a={{"layered",0},{"T",24},{"target",4000},{"ka",1},{"kb",0},{"kc",1},{"eps",.0005},{"warm",200},{"sweeps",200},{"every",20},{"seed",1},{"src",8},{"steps",200},{"pack",0},{"packed",0},{"exact",0},{"growka",99}};
    for(int i=1;i<argc;i++){string s=argv[i];size_t e=s.find('=');if(!a.count(s.substr(0,e)))return fprintf(stderr,"unknown %s\n",argv[i]),1;a[s.substr(0,e)]=atof(s.c_str()+e+1);}
    layered=a["layered"];T=a["T"];target=a["target"];ka=a["ka"];kb=a["kb"];kc=a["kc"];eps=a["eps"];rng.seed(uint64_t(a["seed"])*7919+13);if(a["exact"]){ball();map<pair<int,int>,long> h;double far=a["exact"];for(long i=0;i<200000000;i++){step();if(C.size()>far)return fprintf(stderr,"cap\n"),1;if(i%8==0)h[{N0,int(C.size())}]++;}audit();for(auto&x:h)printf("%d %d %ld\n",x.first.first,x.first.second,x.second);return 0;}start();audit();
    pack=a["pack"];int packed=a["packed"];bool full=false;int warm=a["warm"],sweeps=a["sweeps"],every=a["every"];
    for(int s=1;s<=warm+sweeps;s++){double sum=0;for(int i=0;i<target;i++){step();sum+=C.size();}double mean=sum/target;
        if(s>packed)pack=0;ka=s<=packed&&a["growka"]<99?a["growka"]:a["ka"];// while packed, sites may be made cheap or dear, for a loose or a compact start
        full|=mean>.9*target;if(s<=warm&&full)kc+=max(-.02,min(.02,.3*eps*(mean-target)));
        if(s%every==0){if(s%(25*every)==0||s==warm+sweeps)audit();Vec b,r;double m,f;Graph g=sites();look(g,a["src"],a["steps"],b,r,m,f);double cm,cf;Vec cb,cr;vector<int> mid;
            if(layered){vector<int> c(T,0);auto home=[&](const Cell&x){int t0=layer[x.v[0]],k=0;for(int q=0;q<=D;q++)k+=layer[x.v[q]]==t0;return k==1?layer[x.v[1]]:t0;};// distances and walks start next to the fullest moment
                for(auto&x:C)if(kindc(x)==1)c[home(x)]++;int big=max_element(c.begin(),c.end())-c.begin();for(size_t i=0;i<C.size();i++)if(kindc(C[i])==1&&home(C[i])==big)mid.push_back(i);}
            look(cells(),a["src"],a["steps"],cb,cr,cm,cf,&mid);size_t top=0;for(auto&x:g.a)top=max(top,x.size());
            printf("{\"sweep\":%d,\"warm\":%d,\"N\":%zu,\"N0\":%d,\"N1\":%d,\"M\":%ld,\"kc\":%.4f,\"mean\":%.4f,\"far\":%.2f,\"top\":%zu,\"accept\":%.4f,\"pairs\":%ld",s,s<=warm,C.size(),N0,N1,M,kc,m,f,top,double(done)/tried,pairs);
            {vector<int> t(layer.size(),0);for(auto&x:C)for(int i=0;i<=D;i++)t[x.v[i]]++;printf(",\"hub\":%.5f",*max_element(t.begin(),t.end())/double(C.size()));}// the largest share of all cells that meet at one site
            printf(",\"cmean\":%.4f,\"cfar\":%.2f,\"cret\":[",cm,cf);for(size_t i=0;i<cr.size();i++)printf("%s%.5g",i?",":"",cr[i]);printf("],\"cball\":[");for(int i=0;i<200&&cb[i]>0;i++)printf("%s%.4g",i?",":"",cb[i]);printf("]");printf(",\"ball\":[");for(int i=0;i<200&&b[i]>0;i++)printf("%s%.4g",i?",":"",b[i]);printf("],\"ret\":[");for(size_t i=0;i<r.size();i++)printf("%s%.5g",i?",":"",r[i]);printf("]");
            if(layered){vector<int> c(T,0),w(T,0);for(int l:g.lay)c[l]++;for(auto&x:C)if(kindc(x)==1){int t0=layer[x.v[0]],m=0;for(int q=0;q<=D;q++)m+=layer[x.v[q]]==t0;w[m==1?layer[x.v[1]]:t0]++;}
                printf(",\"layers\":[");for(int i=0;i<T;i++)printf("%s%d",i?",":"",c[i]);printf("],\"walls\":[");for(int i=0;i<T;i++)printf("%s%d",i?",":"",w[i]/2);printf("],\"moments\":[");
                if(layered==1){int big=max_element(w.begin(),w.end())-w.begin();for(int h=-2;h<=2;h++){Graph u=moment((big+h+T)%T);Vec zr;look(u,2,max(80.,a["steps"]),b,zr,m,f);printf("%s[%zu,%.3f,%.4g,%.4g,%.4g]",h>-2?",":"",u.a.size(),m,zr[20],zr[40],zr[80]);}}printf("]");}
            printf("}\n");fflush(stdout);}}
}
