// Spaces, each as often as there are ways to build it one cell at a time, held to the counts asked for. The past is rewritten in place, deep inside as well as at its surface.
// A space is a closed three-dimensional space of n cells and m sites. A cell of the world, five sites linked to each other, changes it in one small place: it reads 1 to 4 of its cells and writes the other 4 to 1.
// A past of a space is everything written before it: one first cell, and then cells that each read what an earlier one wrote. Only who reads what counts, and not the order of writing. Every link, triangle and wall is written once.
// Every past with C cells counts once, so a space turns up as often as it has pasts of that length. With a price of sites, ka, a past also weighs exp(ka * sites sealed in it).
// To make the past a closed thing, one more site, number 0, is linked to all of space. Each cell of space then becomes a cap: a cell of five sites, one of them 0. Caps are not cells of the world. They carry no weight and nothing is read or written between them.
// Three kinds of move:
//   surface   a cell is written on top of the past, or one that nobody has read is taken back. This is the move of ../size/ways.cpp, with the same odds.
//   replace   k cells of the past around a common piece are replaced by the 6-k others that fill the same place, with any directions of writing that keep every piece written once. Space does not change.
//   flip      two neighbouring cells of the past trade places: who wrote the wall between them. Space does not change.
// The last two are the moves of ../holding/write.cpp, where they rewrote whole histories. The list of allowed directions, the lists of removable sites, links and triangles, and the search for loops are taken from there.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <vector>
#include <string>
#include <map>
#include <set>
#include <algorithm>
#include <array>
using namespace std;
const int D=4;
struct Rng{uint64_t s[4];static uint64_t rot(uint64_t x,int k){return (x<<k)|(x>>(64-k));}// xoshiro256++, seeded through splitmix64
    void seed(uint64_t x){for(auto&v:s){x+=0x9E3779B97F4A7C15ull;uint64_t z=x;z=(z^(z>>30))*0xBF58476D1CE4E5B9ull;z=(z^(z>>27))*0x94D049BB133111EBull;v=z^(z>>31);}}
    uint64_t operator()(){uint64_t r=rot(s[0]+s[3],23)+s[0],t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rot(s[3],45);return r;}} rng;
double U(){return (rng()>>11)*0x1p-53;}int R(int n){return int((unsigned __int128)rng()*unsigned(n)>>64);}
struct Link{uint64_t key;int cells,home,where;};
struct Links{int full=D;// every link, with its number of cells and one of them. Ripe links are in exactly D cells: only they can be removed
    vector<int> t=vector<int>(1<<12,-1);vector<Link> p;vector<int> spare,ripe;size_t n=0;size_t h(uint64_t k)const{return (k*0x9E3779B97F4A7C15ull)>>(64-__builtin_ctzll(t.size()));}
    int find(uint64_t k)const{for(size_t i=h(k);t[i]>=0;i=(i+1)&(t.size()-1))if(p[t[i]].key==k)return t[i];return -1;}
    int add(uint64_t k){if(2*(n+1)>t.size()){vector<int> o(2*t.size(),-1);o.swap(t);for(int x:o)if(x>=0){size_t i=h(p[x].key);while(t[i]>=0)i=(i+1)&(t.size()-1);t[i]=x;}}n++;int x;if(spare.size()){x=spare.back();spare.pop_back();}else{x=p.size();p.push_back(Link());}p[x]={k,0,-1,-1};size_t i=h(k);while(t[i]>=0)i=(i+1)&(t.size()-1);t[i]=x;return x;}
    void drop(int x){size_t m=t.size()-1,i=h(p[x].key);while(t[i]!=x)i=(i+1)&m;n--;spare.push_back(x);p[x].key=0;for(size_t j=i;;){t[i]=-1;for(;;){j=(j+1)&m;if(t[j]<0)return;size_t g=h(p[t[j]].key);if(i<=j?(i<g&&g<=j):(i<g||g<=j))continue;break;}t[i]=t[j];i=j;}}
    void change(int x,int d){Link&l=p[x];bool a=l.cells==full;l.cells+=d;bool b=l.cells==full;if(a&&!b){int y=ripe.back();ripe[l.where]=y;p[y].where=l.where;ripe.pop_back();l.where=-1;}if(!a&&b){l.where=ripe.size();ripe.push_back(x);}if(!l.cells)drop(x);}
    vector<uint64_t> all()const{vector<uint64_t> v;for(int x:t)if(x>=0)v.push_back(p[x].key);return v;}} E,F;// F: the same for triangles. One in exactly 3 cells can be swapped
uint64_t key3(int a,int b,int c){if(a>b)swap(a,b);if(b>c)swap(b,c);if(a>b)swap(a,b);return (uint64_t(a+1)<<42)|(uint64_t(b+1)<<21)|uint64_t(c+1);}// fewer than two million sites
uint64_t key(int a,int b){a++;b++;if(a>b)swap(a,b);return (uint64_t(a)<<32)|unsigned(b);}
struct Cell{int v[D+1],n[D+1];unsigned w;double t;};// w: bit i set if this cell writes the wall opposite site i. t: a place in some allowed order of writing, used only to find loops fast. Caps come after everything
const double END=1e300;
vector<Cell> C;vector<int> freeV;int names=0;
int at(const Cell&c,int v){for(int i=0;i<=D;i++)if(c.v[i]==v)return i;return -1;}
void die(const char*s){fprintf(stderr,"broken: %s\n",s);exit(3);}
struct List{vector<int> l,at;void put(int x){if(x>=int(at.size()))at.resize(x+1000,-1);at[x]=l.size();l.push_back(x);}bool has(int x)const{return x<int(at.size())&&at[x]>=0;}void cut(int x){if(!has(x))return;int y=l.back();l[at[x]]=y;at[y]=at[x];l.pop_back();at[x]=-1;}void move(int a,int b){if(has(a)){cut(a);put(b);}}int size()const{return l.size();}};
List all,caps,open_,tops;vector<int> holes;// all cells that are there, the cells of space, the sites of space, and the cells of the past that can be taken back: those with nothing they wrote read yet
// ---- the local rule. Old cells i=0..k-1 leave out Q_i, new cells f=0..m-1 leave out P_f. A piece is a subset of the D+2 sites: bits 0..k-1 are Q, bits k.. are P
int pairs(int n){return n*(n-1)/2;}int pid(int i,int j){if(i>j)swap(i,j);return j*(j-1)/2+i;}
bool once=true;
struct Table{int k,m,no,wi,wn;vector<vector<int>> ok;};// ok[outer | old inside << no] = allowed insides after the move
Table tab[D+2];
void sources(int k,int m,bool isnew,int outer,int inside,vector<array<signed char,2>>&cnt){cnt.assign(1<<(D+2),{0,0});int n=isnew?m:k,all=(1<<(D+2))-1;
    for(int c=0;c<n;c++){int miss=isnew?1<<(k+c):1<<c,read=0,wrote=0;
        for(int o=0;o<(isnew?k:m);o++){int bit=isnew?o*m+c:c*m+o,site=isnew?1<<o:1<<(k+o);(outer>>bit&1?wrote:read)|=site;}
        for(int o=0;o<n;o++)if(o!=c){bool w=(inside>>pid(c,o)&1)?c<o:c>o;(w?wrote:read)|=isnew?1<<(k+o):1<<o;}// inside bit set: the lower-numbered cell writes the shared wall
        for(int s=0;s<=all;s++)if(!(s&miss)&&__builtin_popcount(s)<=D-1){cnt[s][0]+=(read&~s)==0;cnt[s][1]+=(wrote&~s)==0;}}}
void tables(){for(int k=1;k<=D+1;k++){Table&t=tab[k];t.k=k;t.m=D+2-k;t.no=k*t.m;t.wi=pairs(k);t.wn=pairs(t.m);t.ok.resize(size_t(1)<<(t.no+t.wi));int Q=(1<<k)-1,P=((1<<(D+2))-1)&~Q;vector<array<signed char,2>> a,b;
        for(int o=0;o<1<<t.no;o++){vector<vector<array<signed char,2>>> nb(1<<t.wn);for(int w=0;w<1<<t.wn;w++)sources(k,t.m,true,o,w,nb[w]);
            for(int i=0;i<1<<t.wi;i++){sources(k,t.m,false,o,i,a);for(int w=0;w<1<<t.wn;w++){bool ok=true;{int b=0;for(int f=0;f<t.m;f++){int c=0;for(int h=0;h<t.m;h++)if(h!=f)c+=((w>>pid(f,h)&1)?f>h:f<h);b|=1<<c;}ok=b==(1<<t.m)-1;}// one cell first, one second, and so on
                for(int s=0;once&&s<1<<(D+2)&&ok;s++)if(__builtin_popcount(s)<=D-1){bool q=(s&Q)==Q,p=(s&P)==P;
                                if(q)ok=nb[w][s][0]==1&&nb[w][s][1]==1;else if(!p)ok=nb[w][s]==a[s];else ok=a[s][0]==1&&a[s][1]==1;}
                    if(ok)t.ok[o|size_t(i)<<t.no].push_back(w);}}}}}
vector<int> deg,home,ripe,where;// for each site: its number of cells, one of its cells, and its place in the list of ripe sites, which are in exactly D+1 cells and so can be removed
void room(int v){if(v>=int(deg.size())){deg.resize(v+1,0);home.resize(v+1,-1);where.resize(v+1,-1);}}
void count(int v,int d){room(v);bool a=deg[v]==D+1;deg[v]+=d;bool b=deg[v]==D+1;if(a&&!b){int l=ripe.back();ripe[where[v]]=l;where[l]=where[v];ripe.pop_back();where[v]=-1;}if(!a&&b){where[v]=ripe.size();ripe.push_back(v);}}
struct Move{int k,m,P[D+2],Q[D+2],s[D+2];};
bool build(Move&m,int s,int k,const int*o){const Cell&c=C[s];m.k=k;m.m=D+2-k;for(int i=0;i<m.m;i++)m.P[i]=c.v[o[i]];
    if(k==1){m.s[0]=s;m.Q[0]=-1;return true;}
    int w=-1;for(int i=0;i<k-1;i++){int j=o[m.m+i],n=c.n[j];m.Q[i]=c.v[j];m.s[i]=n;const Cell&d=C[n];int x=-1;for(int q=0;q<=D;q++)if(at(c,d.v[q])<0){x=d.v[q];break;}if(x<0||(w>=0&&x!=w))return false;w=x;}
    m.Q[k-1]=w;m.s[k-1]=s;for(int i=0;i<k;i++)for(int j=0;j<i;j++)if(m.s[i]==m.s[j])return false;
    if(k==2)return E.find(key(m.Q[0],m.Q[1]))<0;
    if(D==4&&k==3)return F.find(key3(m.Q[0],m.Q[1],m.Q[2]))<0;// the triangle that would be made must not exist yet
    static vector<int> q,seen;static int stamp=0;if(seen.size()<C.size())seen.resize(2*C.size()+1000,0);stamp++;q.assign(1,s);seen[s]=stamp;
    for(size_t h=0;h<q.size();h++){const Cell&d=C[q[h]];int g=0;for(int i=0;i<k;i++)g+=at(d,m.Q[i])>=0;if(g==k)return false;for(int j=0;j<=D;j++)if(d.v[j]!=m.Q[0]&&d.v[j]!=m.Q[1]&&(k<4||d.v[j]!=m.Q[2])&&seen[d.n[j]]!=stamp){seen[d.n[j]]=stamp;q.push_back(d.n[j]);}}
    return true;}
// ---- order. reach collects the cells that follow (or precede) a cell within a stretch of t
vector<int> mark;int stamp=0;long visited=0;
void reach(int a,bool forward,double bound,vector<int>&out,const int*skip,int ns){if(mark.size()<C.size())mark.resize(2*C.size()+1000,0);size_t h=out.size();if(mark[a]!=stamp&&!std::isnan(C[a].t)&&(forward?C[a].t<=bound:C[a].t>=bound)){mark[a]=stamp;out.push_back(a);}
    for(;h<out.size();h++){const Cell&c=C[out[h]];visited++;for(int j=0;j<=D;j++)if(bool(c.w>>j&1)==forward){int n=c.n[j];if(mark[n]==stamp||std::isnan(C[n].t)||(forward?C[n].t>bound:C[n].t<bound))continue;bool sk=false;for(int i=0;i<ns;i++)sk|=skip[i]==n;if(sk)continue;mark[n]=stamp;out.push_back(n);}}}
void reorder(vector<int>&back,vector<int>&fore){auto by=[](int a,int b){return C[a].t<C[b].t;};sort(back.begin(),back.end(),by);sort(fore.begin(),fore.end(),by);vector<double> t;for(int c:back)t.push_back(C[c].t);for(int c:fore)t.push_back(C[c].t);sort(t.begin(),t.end());size_t i=0;for(int c:back)C[c].t=t[i++];for(int c:fore)C[c].t=t[i++];}
// ---- weights
double ka=0,kc=1.646,mu=.7,nu=.2,eps=.03,del=.3,epc=0,crowd=0;int Tn=0,Tm=0,Tc=0,most=1<<30;
int past(){return all.size()-caps.size();}
double space(int n,int m){return mu*n+nu*m+(Tn?eps*(n-Tn)*(double)(n-Tn)+del*(m-Tm)*(double)(m-Tm):0);}
double length(int c){return kc*c+(Tc?epc*(c-Tc)*(double)(c-Tc):0);}
bool topmost(int c){const Cell&x=C[c];if(caps.has(c)||__builtin_popcount(x.w)==D+1)return false;for(int j=0;j<=D;j++)if((x.w>>j&1)&&!caps.has(x.n[j]))return false;return true;}
void refresh(int c){bool a=topmost(c);if(a&&!tops.has(c))tops.put(c);if(!a)tops.cut(c);}
long tried[3]={0},done[3][D+2]={{0}},flips=0,loops=0,squeezed=0;
void spread_out(){vector<int> o;for(size_t i=0;i<C.size();i++)if(C[i].t<END&&!std::isnan(C[i].t))o.push_back(i);sort(o.begin(),o.end(),[](int a,int b){return C[a].t<C[b].t;});for(size_t i=0;i<o.size();i++)C[o[i]].t=i+1;}
// ---- carry a move out. surface: the new cell that leaves out site 0 is a cell of the world and writes the walls it shares with the other new ones, which are caps
void carry(Move&m,int ext[D+2][D+2],int outer,int pick,bool surface,bool to[D+2][D+2]){int k=m.k;for(int i=0;i<k;i++){caps.cut(m.s[i]);tops.cut(m.s[i]);}
    int back_[D+2][D+2];for(int i=0;i<k;i++)for(int f=0;f<m.m;f++){const Cell&d=C[ext[i][f]],&c=C[m.s[i]];int p=-1;for(int q=0;q<=D;q++)if(d.n[q]==m.s[i]&&at(c,d.v[q])<0)p=q;back_[i][f]=p;}
    if(k==1){int v;if(freeV.size()){v=freeV.back();freeV.pop_back();}else v=names++;m.Q[0]=v;}
    int id[D+2];for(int f=0;f<m.m;f++){if(f<k)id[f]=m.s[f];else{if(holes.size()){id[f]=holes.back();holes.pop_back();}else{id[f]=C.size();C.push_back(Cell());}all.put(id[f]);}}
    for(int f=0;f<m.m;f++){Cell&c=C[id[f]];c.w=0;int p=0;for(int i=0;i<k;i++){c.v[p]=m.Q[i];c.n[p]=ext[i][f];if(outer>>(i*m.m+f)&1)c.w|=1u<<p;C[ext[i][f]].n[back_[i][f]]=id[f];p++;}
        for(int h=0;h<m.m;h++)if(h!=f){c.v[p]=m.P[h];c.n[p]=id[h];if(surface?m.P[f]==0:(pick>>pid(f,h)&1)?f<h:f>h)c.w|=1u<<p;p++;}
        if(surface&&m.P[f]!=0){c.w=0;c.t=END;caps.put(id[f]);}}
    for(int i=0;i<k;i++)count(m.Q[i],m.m-(k-1));for(int f=0;f<m.m;f++)count(m.P[f],(m.m-1)-k);for(int f=0;f<m.m;f++)for(int j=0;j<=D;j++)home[C[id[f]].v[j]]=id[f];
    {int a[D+2],q=0;for(int i=0;i<k;i++)a[q++]=m.Q[i];for(int i=0;i<m.m;i++)a[q++]=m.P[i];// how many cells share each link and triangle of this place, and one cell that does
        auto holds=[&](int i,int j,int l){for(int f=0;f<m.m;f++)if(k+f!=i&&k+f!=j&&k+f!=l)return id[f];return -1;};// a new cell that has them all
        for(int i=0;i<D+2;i++)for(int j=0;j<i;j++){int c=(i<k)+(j<k),was=max(0,k-c),now=max(0,m.m-2+c);if(c==2&&k==1)continue;if(!was&&!now)continue;uint64_t h=key(a[i],a[j]);int x=was?E.find(h):E.add(h);if(now)E.p[x].home=holds(i,j,-1);if(now!=was)E.change(x,now-was);}
        for(int x=0;x<D+2;x++)for(int y=0;y<x;y++)for(int w=0;w<y;w++){int c=(x<k)+(y<k)+(w<k),was=max(0,k-c),now=max(0,m.m-(3-c));if(!was&&!now)continue;uint64_t h=key3(a[x],a[y],a[w]);int t=was?F.find(h):F.add(h);if(now)F.p[t].home=holds(x,y,w);if(now!=was)F.change(t,now-was);}}
    if(k==D+1)freeV.push_back(m.P[0]);
    if(surface){for(int f=0;f<m.m;f++)if(m.P[f]==0){Cell&c=C[id[f]];double lo=-1e300;for(int j=0;j<=D;j++)if(!(c.w>>j&1))lo=max(lo,C[c.n[j]].t);c.t=lo+U()+1e-3;}}
    // give the new cells places in the order, first to last
    else{int seq[D+2];for(int f=0;f<m.m;f++)seq[f]=f;sort(seq,seq+m.m,[&](int x,int y){int a=0,b=0;for(int z=0;z<m.m;z++){a+=to[z][x];b+=to[z][y];}return a<b;});
    for(int x=0;x<m.m;x++)C[id[seq[x]]].t=NAN;// not placed yet: searches pass them by
    for(int x=0;x<m.m;x++){Cell&c=C[id[seq[x]]];for(int go=0;go<2;go++){double lo=-1e300,hi=1e300;for(int j=0;j<=D;j++){double u=C[c.n[j]].t;if(std::isnan(u))continue;if(c.w>>j&1)hi=min(hi,u);else lo=max(lo,u);}
            if(lo<hi){double y=lo<-1e299&&hi>1e299?-U():lo<-1e299?hi-U()-1e-3:hi>1e299?lo+U()+1e-3:lo+(hi-lo)*(.25+.5*U());if(y<=lo||y>=hi){squeezed++;C[id[seq[x]]].t=NAN;spread_out();go--;continue;}c.t=y;break;}
            vector<int> fore,bk;stamp++;for(int j=0;j<=D;j++)if(c.w>>j&1)reach(c.n[j],true,lo,fore,nullptr,0);stamp++;for(int j=0;j<=D;j++)if(!(c.w>>j&1))reach(c.n[j],false,hi,bk,nullptr,0);reorder(bk,fore);}
        if(std::isnan(c.t)){fprintf(stderr,"no place\n");exit(3);}}}
    for(int f=0;f<m.m;f++)refresh(id[f]);
    if(surface){for(int f=0;f<m.m;f++)for(int j=0;j<=D;j++){int e=C[id[f]].n[j];if(!caps.has(e))refresh(e);}}// those just read cannot be taken back any more, and those read by a cell that has gone perhaps can
    for(int i=m.m;i<k;i++){all.cut(m.s[i]);holes.push_back(m.s[i]);C[m.s[i]].t=NAN;}}
// ---- surface moves, with the odds of ../size/ways.cpp. A cell is written with a chance of 1/4 for its kind, and then of 1 in n for a cell of space, 1 in m for a site, or 2 in 4n and 3 in 6n for a wall and a link. It is taken back with a chance of 1 in the number of cells that can be
bool press(const Move&m,bool write){// the far start. The change in the sum over sites of the square of how many caps touch it
    double e=0;for(int i=0;i<D+2;i++){int v=i<m.k?m.Q[i]:m.P[i-m.k];if(v==0)continue;int x=v<0?-1:E.find(key(0,v)),d=x<0?0:E.p[x].cells,was=0,now=0;for(int a=0;a<m.k;a++)was+=caps.has(m.s[a])&&a!=i;for(int f=0;f<m.m;f++)now+=!(write&&m.P[f]==0)&&f!=i-m.k;double g=now-was;e+=g*(2.*d+g);}
    return e<=0||U()<exp(-crowd*e);}
void surface_(){tried[0]++;int n=caps.size(),m=open_.size();Move x;int ext[D+2][D+2];bool none[D+2][D+2];
    if(U()<.5){int c=past(),k=1+R(4),dn=5-2*k,dm=(k==1)-(k==4);if(c>=most)return;double r=exp(space(n,m)-space(n+dn,m+dm)+length(c)-length(c+1)+(k==4?ka:0))*4*(k==1?n:k==4?m:2*n),u=U();if(!(u*max(1,tops.size()-3)<r))return;// a first look. A write covers at most four of the cells that could be taken back
        int s,o[D+1],q=0;auto rest=[&](){for(int i=0;i<=D;i++)if(find(o,o+q,i)==o+q)o[q++]=i;};
        if(k==4){int v=open_.l[R(m)];const Link&l=E.p[E.find(key(0,v))];if(l.cells!=4)return;s=l.home;o[q++]=at(C[s],0);o[q++]=at(C[s],v);rest();}
        else{s=caps.l[R(n)];int z=at(C[s],0);o[q++]=z;if(k==1)rest();else{int a=(z+1+R(4))%(D+1);if(k==2){for(int i=0;i<=D;i++)if(i!=z&&i!=a)o[q++]=i;o[q++]=a;}else{int b=(z+1+R(4))%(D+1);while(b==a)b=(z+1+R(4))%(D+1);if(F.p[F.find(key3(0,C[s].v[a],C[s].v[b]))].cells!=3)return;o[q++]=a;o[q++]=b;rest();}}}
        if(!build(x,s,k,o))return;int below[4],t=tops.size()+1;for(int i=0;i<k;i++){const Cell&e=C[x.s[i]];below[i]=e.n[at(e,0)];bool seen=false;for(int j=0;j<i;j++)seen|=below[j]==below[i];if(!seen&&tops.has(below[i]))t--;}
        if(!(u*t<r))return;if(crowd>0&&!press(x,true))return;
        for(int i=0;i<k;i++)for(int f=0;f<x.m;f++)ext[i][f]=C[x.s[i]].n[at(C[x.s[i]],x.P[f])];
        carry(x,ext,0,0,true,none);if(k==1)open_.put(x.Q[0]);if(k==4)open_.cut(x.P[0]==0?x.P[1]:x.P[0]);done[0][k]++;return;}
    if(!tops.size())return;int s=tops.l[R(tops.size())];const Cell&c=C[s];x.k=1;x.m=0;x.Q[0]=0;x.s[0]=s;for(int j=0;j<=D;j++)if(c.w>>j&1){x.Q[x.k]=c.v[j];x.s[x.k++]=c.n[j];}else x.P[x.m++]=c.v[j];
    int k=x.m,p=n-(5-2*k),q=m-(k==1)+(k==4),l=past();double r=exp(space(n,m)-space(p,q)+length(l)-length(l-1)-(k==4?ka:0))*tops.size()/4/(k==1?p:k==4?q:2*p);if(!(U()<r))return;if(crowd>0&&!press(x,false))return;
    for(int i=0;i<x.k;i++)for(int f=0;f<x.m;f++)ext[i][f]=C[x.s[i]].n[at(C[x.s[i]],x.P[f])];
    carry(x,ext,0,0,true,none);if(k==1)open_.cut(x.P[0]);if(k==4)open_.put(x.Q[1]);done[0][5-k]++;}
// ---- moves inside the past
void flip(){tried[2]++;int s=all.l[R(all.size())],j=R(D+1),e=C[s].n[j];if(!(C[s].w>>j&1)||caps.has(e))return;// s writes the wall, e reads it. Let them trade places
    Cell&a=C[s],&b=C[e];int i=-1;for(int q=0;q<=D;q++)if(b.n[q]==s&&at(a,b.v[q])<0)i=q;unsigned full=(1u<<(D+1))-1;
    // pieces of the shared wall, and pieces of either cell: compare who writes and seals them before and after
    unsigned wa=a.w,wb=b.w,na=wa&~(1u<<j),nb=wb|(1u<<i);int m[D+1];for(int q=0;q<=D;q++)m[q]=at(b,a.v[q]);
    auto src=[&](unsigned w,unsigned sub){return ((full&~w)&~sub)==0;};auto snk=[&](unsigned w,unsigned sub){return (w&~sub)==0;};
    for(unsigned sub=0;sub<=full;sub++){if(__builtin_popcount(sub)>D-1)continue;if(sub>>j&1){if(src(wa,sub)!=src(na,sub)||snk(wa,sub)!=snk(na,sub))return;continue;}
        unsigned o=0;for(int q=0;q<=D;q++)if(sub>>q&1)o|=1u<<m[q];if(src(wa,sub)+src(wb,o)!=src(na,sub)+src(nb,o)||snk(wa,sub)+snk(wb,o)!=snk(na,sub)+snk(nb,o))return;}
    for(unsigned sub=0;sub<=full;sub++)if(__builtin_popcount(sub)<=D-1&&(sub>>i&1))if(src(wb,sub)!=src(nb,sub)||snk(wb,sub)!=snk(nb,sub))return;
    vector<int> fore,back;stamp++;int skip[1]={e};for(int q=0;q<=D;q++)if(q!=j&&(a.w>>q&1)&&a.n[q]!=e)reach(a.n[q],true,b.t,fore,skip,1);else if(q!=j&&(a.w>>q&1))return;
    for(int c:fore)for(int q=0;q<=D;q++)if((C[c].w>>q&1)&&C[c].n[q]==e){loops++;return;}
    if(mark[s]!=stamp){fore.push_back(s);mark[s]=stamp;}
    a.w=na;b.w=nb;stamp++;reach(e,false,a.t,back,nullptr,0);reorder(back,fore);flips++;refresh(s);refresh(e);}
double choose(int j,int n){double x=1;for(int i=0;i<j;i++)x=x*(n-i)/(i+1);return x;}
void replace(){tried[1]++;double u=U();int n=all.size(),k=u<.1?1:u<.2?D+1:2+R(D-1),o[D+1],n2=n+D+2-2*k,s=all.l[R(n)],c0=past(),c1=c0+D+2-2*k;if(c1>most||c1<1)return;double g=length(c0)-length(c1)+ka*((k==1)-(k==D+1));if(k<3&&caps.has(s))return;
    for(int i=0;i<=D;i++)o[i]=i;for(int i=0;i<=D;i++)swap(o[i],o[i+R(D+1-i)]);// the odds of proposing this move, and below of proposing its undoing
    if(k==D+1){if(ripe.empty())return;int v=ripe[R(ripe.size())];s=home[v];swap(o[0],o[find(o,o+D+1,at(C[s],v))-o]);g+=log(double(ripe.size()));}
    else if(k==D){if(E.ripe.empty())return;const Link&l=E.p[E.ripe[R(E.ripe.size())]];s=l.home;int a=at(C[s],int(l.key>>32)-1),b=at(C[s],int(l.key&0xffffffff)-1);swap(o[0],o[find(o,o+D+1,a)-o]);swap(o[1],o[find(o,o+D+1,b)-o]);g+=log(double(E.ripe.size()));}
    else if(k==3){if(F.ripe.empty())return;const Link&l=F.p[F.ripe[R(F.ripe.size())]];s=l.home;int id[3]={int(l.key>>42)-1,int(l.key>>21&0x1fffff)-1,int(l.key&0x1fffff)-1};for(int i=0;i<3;i++){int a=at(C[s],id[i]);swap(o[i],o[find(o,o+D+1,a)-o]);}g+=log(double(F.ripe.size()));}
    else g+=log(n*choose(D+2-k,D+1)/k);
    Move m;if(!build(m,s,k,o))return;for(int i=0;i<k;i++)if(caps.has(m.s[i]))return;Table&t=tab[k];// only cells of the past
    if(k==1){int z=1;for(int i=0;i<=D;i++)z-=deg[C[s].v[i]]==D+1;g-=log(double(ripe.size()+z));}
    else if(m.m==D){int z=E.ripe.size();if(k==2)z+=m.m==D;for(int i=0;i<m.m;i++){for(int j=0;j<i;j++){int c=E.p[E.find(key(m.P[i],m.P[j]))].cells;z+=(c+m.m-2-k==D)-(c==D);}for(int j=0;j<k;j++){int c=E.p[E.find(key(m.P[i],m.Q[j]))].cells;z+=(c+m.m-k==D)-(c==D);}}
        if(k>2)for(int i=0;i<k;i++)for(int j=0;j<i;j++){int c=E.p[E.find(key(m.Q[i],m.Q[j]))].cells;z+=(c+m.m-k+2==D)-(c==D);}g-=log(double(z));}
    else if(k==3){int a[6]={m.Q[0],m.Q[1],m.Q[2],m.P[0],m.P[1],m.P[2]},z=F.ripe.size();for(int x=0;x<6;x++)for(int y=0;y<x;y++)for(int w=0;w<y;w++){int q=(x<3)+(y<3)+(w<3);if(q==0){z--;continue;}if(q==3){z++;continue;}int c=F.p[F.find(key3(a[x],a[y],a[w]))].cells;z+=(c+2*q-3==3)-(c==3);}g-=log(double(z));}
    else g-=log(n2*choose(k,D+1)/m.m);
    int ext[D+2][D+2],outer=0,in=0;for(int i=0;i<k;i++){const Cell&c=C[m.s[i]];for(int f=0;f<m.m;f++){int j=at(c,m.P[f]);ext[i][f]=c.n[j];if(c.w>>j&1)outer|=1<<(i*m.m+f);}for(int j=i+1;j<k;j++)if(c.w>>at(c,m.Q[j])&1)in|=1<<pid(i,j);}
    auto&ok=t.ok[outer|size_t(in)<<t.no];if(ok.empty())return;int pick,back=0;{pick=ok[R(ok.size())];// the same choice seen from the other side
    {Table&r=tab[m.m];int ro=0;for(int i=0;i<k;i++)for(int f=0;f<m.m;f++)if(outer>>(i*m.m+f)&1)ro|=1<<(f*k+i);back=r.ok[ro|size_t(pick)<<r.no].size();}
    if(!(U()<exp(min(0.,g+log(double(ok.size())/back)))))return;}
    // a loop would leave the new cells through a wall they write and come back through one they read
    bool to[D+2][D+2]={};for(int f=0;f<m.m;f++)for(int h=f+1;h<m.m;h++)((pick>>pid(f,h)&1)?to[f][h]:to[h][f])=true;for(int f=0;f<m.m;f++)to[f][f]=true;for(int z=0;z<m.m;z++)for(int f=0;f<m.m;f++)for(int h=0;h<m.m;h++)to[f][h]|=to[f][z]&&to[z][h];
    {double last=-1e300;for(int i=0;i<k;i++)for(int f=0;f<m.m;f++)if(!(outer>>(i*m.m+f)&1))last=max(last,C[ext[i][f]].t);
    bool out[D+2][D+2]={};bool any=false;
    for(int f=0;f<m.m;f++){vector<int> fore;stamp++;for(int i=0;i<k;i++)if(outer>>(i*m.m+f)&1)reach(ext[i][f],true,last,fore,m.s,k);if(fore.empty())continue;
        for(int i=0;i<k;i++)for(int h=0;h<m.m;h++)if(!(outer>>(i*m.m+h)&1)&&mark[ext[i][h]]==stamp){out[f][h]=any=true;if(to[h][f]){loops++;return;}}}
    if(any){// a loop may leave and come back more than once
        bool all[D+2][D+2];for(int f=0;f<m.m;f++)for(int h=0;h<m.m;h++)all[f][h]=f!=h&&(to[f][h]||out[f][h]);for(int z=0;z<m.m;z++)for(int f=0;f<m.m;f++)for(int h=0;h<m.m;h++)all[f][h]|=all[f][z]&&all[z][h];for(int f=0;f<m.m;f++)if(all[f][f]){loops++;return;}
        for(int f=0;f<m.m;f++)for(int h=0;h<m.m;h++)to[f][h]=f==h||all[f][h];}}
    // carry it out
    carry(m,ext,outer,pick,false,to);done[1][k]++;}
double inside=.4,flipping=.15;// shares of the tries
void step(){if(mark.size()<C.size()+D+2)mark.resize(2*C.size()+1000,0);double u=U();if(u<inside)replace();else if(u<inside+flipping)flip();else surface_();}
void start(){F.full=3;names=D+2;for(int x=0;x<D+2;x++){Cell c;int p=0;c.w=0;c.t=x?END:0;for(int i=0;i<D+2;i++)if(i!=x){if(!x)c.w|=1u<<p;c.v[p]=i;c.n[p++]=i;}all.put(x);C.push_back(c);if(x){caps.put(x);open_.put(x);}}// cell 0, which leaves out site 0, is the first cell of the world
    for(size_t i=0;i<C.size();i++)for(int j=0;j<=D;j++){count(C[i].v[j],1);home[C[i].v[j]]=i;for(int q=0;q<j;q++){uint64_t z=key(C[i].v[j],C[i].v[q]);int x=E.find(z);if(x<0)x=E.add(z);E.change(x,1);E.p[x].home=i;for(int w=0;w<q;w++){uint64_t h=key3(C[i].v[j],C[i].v[q],C[i].v[w]);int y=F.find(h);if(y<0)y=F.add(h);F.change(y,1);F.p[y].home=i;}}}}
void audit(){map<vector<int>,array<int,3>> cnt;set<vector<int>> cells;set<int> S;map<uint64_t,int> e,f;map<int,int> d;int first=0;
    for(size_t i=0;i<C.size();i++){if(!all.has(i)){if(caps.has(i)||tops.has(i))die("a hole in a list");continue;}const Cell&c=C[i];bool cap=caps.has(i);if(cap!=(at(c,0)>=0))die("cap");if(cap&&(c.w||c.t<END))die("a cap writes");first+=__builtin_popcount(c.w)==D+1;vector<int> k(c.v,c.v+D+1);sort(k.begin(),k.end());if(!cells.insert(k).second)die("same cell twice");if(tops.has(i)!=topmost(i))die("tops");
        for(int j=0;j<=D;j++){d[c.v[j]]++;if(cap&&c.v[j])S.insert(c.v[j]);const Cell&o=C[c.n[j]];int b=0,p=0;for(int q=0;q<=D;q++){p+=at(o,c.v[q])>=0;if(o.n[q]==int(i)&&at(c,o.v[q])<0){b++;if(!(cap&&caps.has(c.n[j]))&&(o.w>>q&1)==(c.w>>j&1))die("wall without one writer and one reader");}}if(b!=1||p!=D)die("neighbor");
            if(c.w>>j&1){if(!(c.t<o.t))die("read before written");}else if(!cap&&!(c.t>o.t))die("read before written");for(int q=0;q<j;q++){e[key(c.v[j],c.v[q])]++;for(int w=0;w<q;w++)f[key3(c.v[j],c.v[q],c.v[w])]++;}}
        for(int s=1;s<1<<(D+1);s++){if(__builtin_popcount(s)>D-1)continue;vector<int> g;for(int q=0;q<=D;q++)if(s>>q&1)g.push_back(c.v[q]);sort(g.begin(),g.end());if(g[0]==0)continue;auto&z=cnt[g];if(cap){z[2]++;continue;}z[0]+=((~c.w&((1<<(D+1))-1))&~s)==0;z[1]+=(c.w&~s)==0;}}
    if(first!=1)die("one first cell");for(auto&x:cnt)if(x.second[0]!=1||x.second[1]!=(x.second[2]?0:1))die("piece not written once, or sealed while it is open");if(S.size()!=size_t(open_.size()))die("sites of space");for(int s:S)if(!open_.has(s))die("site of space");
    size_t z=0;for(auto&x:d){if(deg[x.first]!=x.second||at(C[home[x.first]],x.first)<0)die("site count");z+=x.second==D+1;}if(z!=ripe.size())die("ripe sites");z=0;for(auto&x:e){int y=E.find(x.first);if(y<0||E.p[y].cells!=x.second)die("link count");const Cell&c=C[E.p[y].home];if(at(c,int(x.first>>32)-1)<0||at(c,int(x.first&0xffffffff)-1)<0)die("link home");z+=x.second==D;}if(z!=E.ripe.size()||e.size()!=E.n)die("ripe links");
    z=0;for(auto&x:f){int y=F.find(x.first);if(y<0||F.p[y].cells!=x.second)die("triangle count");const Cell&c=C[F.p[y].home];if(at(c,int(x.first>>42)-1)<0||at(c,int(x.first>>21&0x1fffff)-1)<0||at(c,int(x.first&0x1fffff)-1)<0)die("triangle home");z+=x.second==3;}if(z!=F.ripe.size()||f.size()!=F.n)die("ripe triangles");
    long l=0;for(auto&x:e)l+=int(x.first>>32)-1==0;long t=0;for(auto&x:f)t+=int(x.first>>42)-1==0;if(l!=open_.size()||l-t+2*caps.size()-caps.size()!=0)die("Euler");}
uint64_t mix(uint64_t z){z=(z^(z>>30))*0xBF58476D1CE4E5B9ull;z=(z^(z>>27))*0x94D049BB133111EBull;return z^(z>>31);}
uint64_t look(){map<int,int> d;map<pair<int,int>,int> l;for(int c:caps.l)for(int i=0;i<=D;i++)if(C[c].v[i]){d[C[c].v[i]]++;for(int j=0;j<=D;j++)if(j!=i&&C[c].v[j])l[{C[c].v[i],C[c].v[j]}]++;}map<int,uint64_t> y;for(auto&x:l)y[x.first.first]+=mix(1000003ull*x.second+d[x.first.second]);uint64_t z=0;for(auto&x:d)z+=mix(y[x.first]*31+x.second);return z>>12;}// what a space looks like, whatever its sites are called. The same label as in ../ways
void show(){printf("%d",caps.size());for(int c:caps.l)for(int j=0;j<=D;j++)if(C[c].v[j])printf(" %d",C[c].v[j]);printf("\n");}
int main(int argc,char**argv){map<string,double> a={{"cells",0},{"sites",0},{"past",0},{"grow",1000},{"hold",200},{"crowd",0},{"sweeps",1000},{"every",10},{"old",1e18},{"seed",1},{"inside",.4},{"flipping",.15},{"ka",0},{"kc",1.646},{"exact",0},{"cap",0},{"once",1},{"eps",.03},{"del",.3}};
    for(int i=1;i<argc;i++){string s=argv[i];size_t e=s.find('=');if(!a.count(s.substr(0,e)))return fprintf(stderr,"unknown %s\n",argv[i]),1;a[s.substr(0,e)]=atof(s.c_str()+e+1);}
    rng.seed(uint64_t(a["seed"])*7919+13);ka=a["ka"];kc=a["kc"];inside=a["inside"];flipping=a["flipping"];tables();for(auto&t:tab)for(auto&o:t.ok)sort(o.begin(),o.end());start();audit();
    if(a["exact"]>0){mu=nu=0;most=a["cap"];map<array<long,4>,long> h;for(long i=0;i<long(a["exact"]);i++){step();if(i%4==0)h[{long(open_.size()),long(caps.size()),long(look()),long(past())}]++;if(i%100003==0)audit();}audit();for(auto&x:h)printf("%ld %ld %ld %ld %ld\n",x.first[0],x.first[1],x.first[2],x.first[3],x.second);return 0;}
    // Grow quickly from the first cell to the counts asked for and to the length of past asked for. This is the near start. With "crowd" above 0 busy sites of space are made less likely while it grows, and for "hold" sweeps more, by exp(-crowd * sum over sites of the square of how many cells of space touch it).
    // That makes space, and the whole past below it, much too far across. This is the far start. At sweep 0 it is switched off for good.
    // A sweep is one try for each cell of space and of the past. The past stays near its length and space near its counts by soft springs, whose prices follow quickly for the first 1,000 sweeps and then very slowly. They steer the counts, and not which space goes with them. Only spaces with exactly the counts asked for are read.
    // From sweep "old" on, only the surface moves are made. That is the old way of moving, and is used as a check.
    int n=a["cells"],m=a["sites"],c=a["past"];long unit=n+c,grow=a["grow"],hold=a["hold"],sweeps=a["sweeps"],every=a["every"];eps=a["eps"];del=a["del"];crowd=a["crowd"];double K=kc;kc-=.15;bool full=false;long more=0;
    for(long w=-grow-hold;w<sweeps;w++){double g=w<-hold?min(1.,(w+grow+hold+1.)/(.6*grow)):1,x=0,y=0,z=0;Tn=max(5,int(n*g));Tm=max(5,int(m*g));if(w==0){crowd=0;mu=.7;nu=.2;if(full)kc=K;}if(w==long(a["old"]))inside=flipping=0;
        if(!full&&past()>=c){full=true;Tc=c;epc=.5/pow(.02*c,2);kc=K;}// the length of the past strays by 2%
        for(long i=0;i<unit;i++){step();x+=caps.size()-Tn;y+=open_.size()-Tm;z+=past()-c;}
        bool quick=w<1000;double t=quick?.05:.01;mu=max(-12.,min(12.,mu+t*eps*x/unit));nu=max(-12.,min(12.,nu+t*del*y/unit));if(full)kc+=max(-.01,min(.01,(quick?.2:.02)*epc*z/unit));if(w%50==0)spread_out();if(w%5000==0)audit();if(w==-hold-1&&!full&&more++<100*grow)w--;
        if(w>=-hold&&w%(w<0?max(1l,hold/10):every)==0){if(!full)return fprintf(stderr,"the past never got long\n"),5;for(long i=0;(caps.size()!=n||open_.size()!=m)&&i<(w<0?20:1000)*unit;i++)step();if(caps.size()!=n||open_.size()!=m){if(w<0)continue;return fprintf(stderr,"the counts were not reached\n"),4;}show();fprintf(stderr,"%d %ld\n",past(),w);fflush(stdout);}}
    audit();fprintf(stderr,"finished. prices %.4f %.4f %.4f surface %ld %ld %ld %ld of %ld inside %ld %ld %ld %ld %ld of %ld flips %ld of %ld loops %ld squeezed %ld\n",kc,mu,nu,done[0][1],done[0][2],done[0][3],done[0][4],tried[0],done[1][1],done[1][2],done[1][3],done[1][4],done[1][5],tried[1],flips,tried[2],loops,squeezed);}
