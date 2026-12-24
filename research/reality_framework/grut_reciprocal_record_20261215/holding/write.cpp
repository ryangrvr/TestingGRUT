// A closed world made of cells, in which every piece is written once. A cell is D+1 sites, all linked to each other. Each wall is shared by two cells: one
// writes it, the other reads it. There are no moments, no clock, no coordinates and no starting space.
//   Rule 1. Nothing is read before it is written: following writer to reader never leads back.
//   Rule 2. Every site and link, like every wall, is written by exactly one cell and sealed by exactly one. The world has one first cell and one last.
// A cell that reads the walls opposite its sites Q writes exactly the pieces that contain Q. So rule 2 can be checked inside the few cells that a move replaces.
// Weight exp(a sites - c cells). c is tuned to hold the number of cells near a target.
//   clock=0  Every history counts once. A history is who writes and who reads each wall, nothing more.
//   clock=1  The fair lot. Every order in which the world can be written counts, and at each stage every open wall is equally likely to be next. This is sampled by giving each cell a time of
//            its own and comparing only cells that share a wall: a wall costs 1 per unit of time from being written to being read. The two are equal (DERIVATION.md).
//   pace>0   The link clock, with clock=0. No cell carries a number. Each hinge compares how often its two sides have been written.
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
#ifndef D
#define D 3
#endif
typedef vector<double> Vec;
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
    vector<uint64_t> all()const{vector<uint64_t> v;for(int x:t)if(x>=0)v.push_back(p[x].key);return v;}} E,F;// F: the same for triangles, used when D=4, where a triangle in exactly 3 cells can be swapped
uint64_t key3(int a,int b,int c){if(a>b)swap(a,b);if(b>c)swap(b,c);if(a>b)swap(a,b);return (uint64_t(a+1)<<42)|(uint64_t(b+1)<<21)|uint64_t(c+1);}// fewer than two million sites
uint64_t key(int a,int b){a++;b++;if(a>b)swap(a,b);return (uint64_t(a)<<32)|unsigned(b);}
struct Cell{int v[D+1],n[D+1];unsigned w;double t;};// w: bit i set if this cell writes the wall opposite site i. t: a place in some allowed order of writing, used only to find loops fast
vector<Cell> C;vector<int> freeV;int N0=0,names=0;double ka,kc,eps;int target;
int at(const Cell&c,int v){for(int i=0;i<=D;i++)if(c.v[i]==v)return i;return -1;}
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
void drop(int s){int l=C.size()-1;if(s!=l){for(int j=0;j<=D;j++){Cell&d=C[C[l].n[j]];for(int q=0;q<=D;q++)if(d.n[q]==l&&at(C[l],d.v[q])<0)d.n[q]=s;}C[s]=C[l];for(int j=0;j<=D;j++){if(home[C[s].v[j]]==l)home[C[s].v[j]]=s;for(int q=0;q<j;q++){Link&x=E.p[E.find(key(C[s].v[j],C[s].v[q]))];if(x.home==l)x.home=s;if(D==4)for(int z=0;z<q;z++){Link&y=F.p[F.find(key3(C[s].v[j],C[s].v[q],C[s].v[z]))];if(y.home==l)y.home=s;}}}}C.pop_back();}
bool clocked=false;// once=false drops rule 2, as a control: sites and links may be written and sealed many times
double fix(double n){double x=n-target,c=.5/eps;return fabs(x)<c?eps*x*x:fabs(x)-.25/eps;}
long tried=0,done[D+2]={0},flips=0,loops=0,squeezed=0;
void spread_out(){vector<int> o(C.size());for(size_t i=0;i<o.size();i++)o[i]=i;sort(o.begin(),o.end(),[](int a,int b){return C[a].t<C[b].t;});for(size_t i=0;i<o.size();i++)C[o[i]].t=i+1;}
// ---- with a clock, times give the order, so no loop can arise
struct Win{double lo,hi;};const double rate=D+1;
double draw(const Win&w){if(w.lo<-1e299)return w.hi+log(1-U())/rate;if(w.hi>1e299)return w.lo-log(1-U())/rate;return w.lo+(w.hi-w.lo)*U();}
double lnq(const Win&w,double t){if(w.lo<-1e299)return log(rate)-rate*(w.hi-t);if(w.hi>1e299)return log(rate)-rate*(t-w.lo);return -log(w.hi-w.lo);}// density of draw
double wait(unsigned w,double t){return t*((D+1)-2*__builtin_popcount(w));}// share of the total waiting cost that depends on t: reads less writes
// times for m cells in a given order: each in turn, between the walls it must respect. Returns the log density, or NAN if the order does not fit
double ordered(int m,const Win*w,int pick,double*t,bool make){int q[D+2],b[D+2];for(int f=0;f<m;f++){q[f]=f;b[f]=0;for(int h=0;h<m;h++)if(h!=f)b[f]+=((pick>>pid(f,h)&1)?f>h:f<h);}sort(q,q+m,[&](int x,int y){return b[x]<b[y];});double hi[D+2],h=1e300;for(int i=m-1;i>=0;i--)hi[i]=h=min(h,w[q[i]].hi);
    double lo=-1e300,l=0;for(int i=0;i<m;i++){lo=max(lo,w[q[i]].lo);Win z{lo,hi[i]};if(!(z.lo<z.hi))return NAN;if(make)t[q[i]]=draw(z);double x=t[q[i]];if(!(x>z.lo&&x<z.hi))return NAN;l+=lnq(z,x);lo=x;}return l;}
bool legal(int s,int j,int e,int i,unsigned na,unsigned nb){if(!once)return true;const Cell&a=C[s],&b=C[e];unsigned full=(1u<<(D+1))-1,wa=a.w,wb=b.w;int m[D+1];for(int q=0;q<=D;q++)m[q]=at(b,a.v[q]);// same pieces written and sealed before and after
    auto src=[&](unsigned w,unsigned sub){return ((full&~w)&~sub)==0;};auto snk=[&](unsigned w,unsigned sub){return (w&~sub)==0;};
    for(unsigned sub=0;sub<=full;sub++){if(__builtin_popcount(sub)>D-1)continue;if(sub>>j&1){if(src(wa,sub)!=src(na,sub)||snk(wa,sub)!=snk(na,sub))return false;}else{unsigned o=0;for(int q=0;q<=D;q++)if(sub>>q&1)o|=1u<<m[q];if(src(wa,sub)+src(wb,o)!=src(na,sub)+src(nb,o)||snk(wa,sub)+snk(wb,o)!=snk(na,sub)+snk(nb,o))return false;}
        if((sub>>i&1)&&(src(wb,sub)!=src(nb,sub)||snk(wb,sub)!=snk(nb,sub)))return false;}
    return true;}
void retime(){int s=R(C.size());if(U()<.5){// one cell, order unchanged, exact draw
        Cell&c=C[s];double lo=-1e300,hi=1e300;for(int j=0;j<=D;j++)if(c.w>>j&1)hi=min(hi,C[c.n[j]].t);else lo=max(lo,C[c.n[j]].t);int g=(D+1)-2*__builtin_popcount(c.w);// weight exp(-g t)
        if(lo<-1e299)c.t=hi+log(1-U())/double(-g);else if(hi>1e299)c.t=lo-log(1-U())/double(g);else{double w=hi-lo,u=U();c.t=g==0?lo+w*u:g>0?lo-log1p(-u*-expm1(-g*w))/g:hi+log1p(-u*-expm1(g*w))/-g;}
        if(!(c.t>lo&&c.t<hi))c.t=lo<-1e299?hi-1e-9:hi>1e299?lo+1e-9:.5*(lo+hi);return;}
    int j=R(D+1),e=C[s].n[j];Cell&a=C[s],&b=C[e];int i=-1;for(int q=0;q<=D;q++)if(b.n[q]==s&&at(a,b.v[q])<0)i=q;Win x{-1e300,1e300},y=x;// two neighbours together: they may trade places
    for(int q=0;q<=D;q++){if(q!=j){double u=C[a.n[q]].t;if(a.w>>q&1)x.hi=min(x.hi,u);else x.lo=max(x.lo,u);}if(q!=i){double u=C[b.n[q]].t;if(b.w>>q&1)y.hi=min(y.hi,u);else y.lo=max(y.lo,u);}}
    double ta=draw(x),tb=draw(y);if(!(ta>x.lo&&ta<x.hi&&tb>y.lo&&tb<y.hi)||ta==tb)return;unsigned na=ta<tb?a.w|(1u<<j):a.w&~(1u<<j),nb=ta<tb?b.w&~(1u<<i):b.w|(1u<<i);bool turn=na!=a.w;if(turn&&!legal(s,j,e,i,na,nb))return;
    double g=wait(a.w,a.t)+wait(b.w,b.t)-wait(na,ta)-wait(nb,tb)+lnq(x,a.t)+lnq(y,b.t)-lnq(x,ta)-lnq(y,tb);if(U()<exp(min(0.,g))){a.t=ta;b.t=tb;a.w=na;b.w=nb;flips+=turn;}}
double flip_change(int s,int j);extern double pace;extern double total;
void flip(){int s=R(C.size()),j=R(D+1),e=C[s].n[j];if(!(C[s].w>>j&1))return;// s writes the wall, e reads it. Let them trade places
    Cell&a=C[s],&b=C[e];int i=-1;for(int q=0;q<=D;q++)if(b.n[q]==s&&at(a,b.v[q])<0)i=q;unsigned full=(1u<<(D+1))-1;
    // pieces of the shared wall, and pieces of either cell: compare who writes and seals them before and after
    unsigned wa=a.w,wb=b.w,na=wa&~(1u<<j),nb=wb|(1u<<i);int m[D+1];for(int q=0;q<=D;q++)m[q]=at(b,a.v[q]);
    auto src=[&](unsigned w,unsigned sub){return ((full&~w)&~sub)==0;};auto snk=[&](unsigned w,unsigned sub){return (w&~sub)==0;};
    for(unsigned sub=0;sub<=full;sub++){if(__builtin_popcount(sub)>D-1)continue;if(sub>>j&1){if(src(wa,sub)!=src(na,sub)||snk(wa,sub)!=snk(na,sub))return;continue;}
        unsigned o=0;for(int q=0;q<=D;q++)if(sub>>q&1)o|=1u<<m[q];if(src(wa,sub)+src(wb,o)!=src(na,sub)+src(nb,o)||snk(wa,sub)+snk(wb,o)!=snk(na,sub)+snk(nb,o))return;}
    for(unsigned sub=0;sub<=full;sub++)if(__builtin_popcount(sub)<=D-1&&(sub>>i&1))if(src(wb,sub)!=src(nb,sub)||snk(wb,sub)!=snk(nb,sub))return;
    vector<int> fore,back;stamp++;int skip[1]={e};for(int q=0;q<=D;q++)if(q!=j&&(a.w>>q&1)&&a.n[q]!=e)reach(a.n[q],true,b.t,fore,skip,1);else if(q!=j&&(a.w>>q&1))return;
    for(int c:fore)for(int q=0;q<=D;q++)if((C[c].w>>q&1)&&C[c].n[q]==e){loops++;return;}
    if(pace){double d=flip_change(s,j);if(!(U()<exp(-pace*d)))return;total+=d;}if(mark[s]!=stamp){fore.push_back(s);mark[s]=stamp;}
    a.w=na;b.w=nb;stamp++;reach(e,false,a.t,back,nullptr,0);reorder(back,fore);flips++;}
// ---- the inside clock. Around a hinge (a piece of D-1 sites: a link when D=3) the cells close into a ring. The ring has one first cell and one last, so it has two sides, each a chain of
// writings from the first to the last. The hinge ticks once on a side for each wall written there. lag = difference between the two counts.
// No cell carries a number, and nothing beyond the cells at the hinge is looked at.
double pace=0;int form=1,most=1;// weight exp(-pace*cost). form 1: size of the lag. form 2: its square. form 3: no cost up to `most`, forbidden above
double cost(int lag){lag=abs(lag);return form==1?lag:form==2?double(lag)*lag:lag>most?1e6:0;}
int around(int c,int out,int in,const int*stop,int ns){// from cell c across the wall opposite site `out`, keeping the hinge = all sites of c except `out` and `in`. Adds +1 for each wall crossed from writer to reader, -1 the other way, up to a cell in stop
    int sum=0,keep=in;for(;;){const Cell&x=C[c];int j=at(x,out);sum+=(x.w>>j&1)?1:-1;int n=x.n[j];for(int i=0;i<ns;i++)if(stop[i]==n)return sum;const Cell&y=C[n];int z=-1;for(int q=0;q<=D;q++)if(at(x,y.v[q])<0)z=y.v[q];/* the new site; next leave through the wall opposite the one kept */ out=keep;keep=z;c=n;}}
double hinge_cost(){double e=0;map<vector<int>,int> seen;for(size_t i=0;i<C.size();i++)for(int a=0;a<=D;a++)for(int b=0;b<a;b++){vector<int> h;for(int q=0;q<=D;q++)if(q!=a&&q!=b)h.push_back(C[i].v[q]);sort(h.begin(),h.end());if(seen.count(h))continue;int st[1]={int(i)};int l=around(i,C[i].v[a],C[i].v[b],st,1);seen[h]=l;e+=cost(l);}return e;}
double total=0;// kept up to date move by move, and compared with hinge_cost() at every audit
struct Rings{int n1,n2;int f1[20],g1[20],l1[20],i2[20],j2[20],l2[20];};// hinges with one old cell and two new, and with two old and one new: the lag of the part of the ring outside the region
void rings(const Move&m,Rings&h){int k=m.k;h.n1=h.n2=0;for(int x=0;x<D+2;x++)for(int y=0;y<x;y++)for(int z=0;z<y;z++){int q=(x<k)+(y<k)+(z<k);// the three sites of the region that are not in the hinge: below k they are Q, above P
            if(q==1){h.f1[h.n1]=y-k;h.g1[h.n1]=x-k;h.l1[h.n1++]=around(m.s[z],m.P[y-k],m.P[x-k],m.s,k);}// leaves through the wall of new cell f and returns through the wall of g
            if(q==2){h.i2[h.n2]=z;h.j2[h.n2]=y;h.l2[h.n2++]=around(m.s[y],m.P[x-k],m.Q[z],m.s,k);}}}// leaves from old cell j and returns to i
double before(const Move&m,const Rings&h,int in){int k=m.k;double e=0;auto old=[&](int i,int j){return (in>>pid(i,j)&1)?(i<j?1:-1):(i<j?-1:1);};for(int x=0;x<k;x++)for(int y=0;y<x;y++)for(int z=0;z<y;z++)e+=cost(old(x,y)+old(y,z)+old(z,x));for(int i=0;i<h.n1;i++)e+=cost(h.l1[i]);for(int i=0;i<h.n2;i++)e+=cost(h.l2[i]+old(h.i2[i],h.j2[i]));return e;}
double after(const Move&m,const Rings&h,int pick){int n=m.m;double e=0;auto now=[&](int f,int g){return (pick>>pid(f,g)&1)?(f<g?1:-1):(f<g?-1:1);};for(int x=0;x<n;x++)for(int y=0;y<x;y++)for(int z=0;z<y;z++)e+=cost(now(x,y)+now(y,z)+now(z,x));for(int i=0;i<h.n1;i++)e+=cost(h.l1[i]+now(h.g1[i],h.f1[i]));for(int i=0;i<h.n2;i++)e+=cost(h.l2[i]);return e;}
double flip_change(int s,int j){double d=0;const Cell&a=C[s];int st[1]={s};for(int y=0;y<=D;y++)if(y!=j){int l=around(s,a.v[j],a.v[y],st,1);d+=cost(l-2)-cost(l);}return d;}
double ways(int j,int n){double x=1;for(int i=0;i<j;i++)x=x*(n-i)/(i+1);return x;}
void replace(){double u=U();int n=C.size(),k=u<.1?1:u<.2?D+1:2+R(D-1),o[D+1],n2=n+D+2-2*k,s=R(n);double g=ka*((k==1)-(k==D+1))-kc*(D+2-2*k)-fix(n2)+fix(n);
    for(int i=0;i<=D;i++)o[i]=i;for(int i=0;i<=D;i++)swap(o[i],o[i+R(D+1-i)]);// the odds of proposing this move, and below of proposing its undoing
    if(k==D+1){if(ripe.empty())return;int v=ripe[R(ripe.size())];s=home[v];swap(o[0],o[find(o,o+D+1,at(C[s],v))-o]);g+=log(double(ripe.size()));}
    else if(k==D){if(E.ripe.empty())return;const Link&l=E.p[E.ripe[R(E.ripe.size())]];s=l.home;int a=at(C[s],int(l.key>>32)-1),b=at(C[s],int(l.key&0xffffffff)-1);swap(o[0],o[find(o,o+D+1,a)-o]);swap(o[1],o[find(o,o+D+1,b)-o]);g+=log(double(E.ripe.size()));}
    else if(D==4&&k==3){if(F.ripe.empty())return;const Link&l=F.p[F.ripe[R(F.ripe.size())]];s=l.home;int id[3]={int(l.key>>42)-1,int(l.key>>21&0x1fffff)-1,int(l.key&0x1fffff)-1};for(int i=0;i<3;i++){int a=at(C[s],id[i]);swap(o[i],o[find(o,o+D+1,a)-o]);}g+=log(double(F.ripe.size()));}
    else g+=log(n*ways(D+2-k,D+1)/k);
    Move m;if(!build(m,s,k,o))return;Table&t=tab[k];
    if(k==1){int z=1;for(int i=0;i<=D;i++)z-=deg[C[s].v[i]]==D+1;g-=log(double(ripe.size()+z));}
    else if(m.m==D){int z=E.ripe.size();if(k==2)z+=m.m==D;for(int i=0;i<m.m;i++){for(int j=0;j<i;j++){int c=E.p[E.find(key(m.P[i],m.P[j]))].cells;z+=(c+m.m-2-k==D)-(c==D);}for(int j=0;j<k;j++){int c=E.p[E.find(key(m.P[i],m.Q[j]))].cells;z+=(c+m.m-k==D)-(c==D);}}
        if(k>2)for(int i=0;i<k;i++)for(int j=0;j<i;j++){int c=E.p[E.find(key(m.Q[i],m.Q[j]))].cells;z+=(c+m.m-k+2==D)-(c==D);}g-=log(double(z));}
    else if(D==4&&k==3){int a[6]={m.Q[0],m.Q[1],m.Q[2],m.P[0],m.P[1],m.P[2]},z=F.ripe.size();for(int x=0;x<6;x++)for(int y=0;y<x;y++)for(int w=0;w<y;w++){int q=(x<3)+(y<3)+(w<3);if(q==0){z--;continue;}if(q==3){z++;continue;}int c=F.p[F.find(key3(a[x],a[y],a[w]))].cells;z+=(c+2*q-3==3)-(c==3);}g-=log(double(z));}
    else g-=log(n2*ways(k,D+1)/m.m);
    int ext[D+2][D+2],outer=0,in=0;for(int i=0;i<k;i++){const Cell&c=C[m.s[i]];for(int f=0;f<m.m;f++){int j=at(c,m.P[f]);ext[i][f]=c.n[j];if(c.w>>j&1)outer|=1<<(i*m.m+f);}for(int j=i+1;j<k;j++)if(c.w>>at(c,m.Q[j])&1)in|=1<<pid(i,j);}
    auto&ok=t.ok[outer|size_t(in)<<t.no];if(ok.empty())return;int pick,back=0;double when[D+2],shift=0;if(clocked){
        Win w[D+2],u[D+2];double old[D+2];for(int f=0;f<m.m;f++)w[f]={-1e300,1e300};for(int i=0;i<k;i++)u[i]={-1e300,1e300};
        for(int i=0;i<k;i++)for(int f=0;f<m.m;f++){double x=C[ext[i][f]].t;if(outer>>(i*m.m+f)&1){w[f].hi=min(w[f].hi,x);u[i].hi=min(u[i].hi,x);}else{w[f].lo=max(w[f].lo,x);u[i].lo=max(u[i].lo,x);}}
        pick=ok[R(ok.size())];double q=ordered(m.m,w,pick,when,true);if(std::isnan(q))return;g-=q;for(int i=0;i<k;i++)old[i]=C[m.s[i]].t;q=ordered(k,u,in,old,false);if(std::isnan(q))return;g+=q;for(int i=0;i<k;i++)g+=wait(C[m.s[i]].w,old[i]);
        {Table&r=tab[m.m];int ro=0;for(int i=0;i<k;i++)for(int f=0;f<m.m;f++)if(outer>>(i*m.m+f)&1)ro|=1<<(f*k+i);g+=log(double(ok.size())/r.ok[ro|size_t(pick)<<r.no].size());}
        for(int f=0;f<m.m;f++){int wr=0;for(int i=0;i<k;i++)wr+=outer>>(i*m.m+f)&1;for(int h=0;h<m.m;h++)wr+=h!=f&&when[f]<when[h];g-=when[f]*((D+1)-2*wr);}
        if(!(U()<exp(min(0.,g))))return;}else{pick=ok[R(ok.size())];// the same choice seen from the other side
    {Table&r=tab[m.m];int ro=0;for(int i=0;i<k;i++)for(int f=0;f<m.m;f++)if(outer>>(i*m.m+f)&1)ro|=1<<(f*k+i);back=r.ok[ro|size_t(pick)<<r.no].size();}
    if(pace){// the new directions are drawn with their own odds, so the move is judged by the two sums over directions, after and before
            Rings h;rings(m,h);static vector<double> w;w.clear();double zn=0,zo=0;for(int p:ok)w.push_back(zn+=exp(-pace*after(m,h,p)));if(!(zn>0))return;double u=U()*zn;size_t i=0;while(i+1<w.size()&&w[i]<=u)i++;pick=ok[i];
            Table&r=tab[m.m];int ro=0;for(int i=0;i<k;i++)for(int f=0;f<m.m;f++)if(outer>>(i*m.m+f)&1)ro|=1<<(f*k+i);for(int o:r.ok[ro|size_t(pick)<<r.no])zo+=exp(-pace*before(m,h,o));g+=log(zn/zo);shift=after(m,h,pick)-before(m,h,in);if(!(U()<exp(min(0.,g))))return;}
        else if(!(U()<exp(min(0.,g+log(double(ok.size())/back)))))return;}
    // a loop would leave the new cells through a wall they write and come back through one they read
    bool to[D+2][D+2]={};for(int f=0;f<m.m;f++)for(int h=f+1;h<m.m;h++)((pick>>pid(f,h)&1)?to[f][h]:to[h][f])=true;for(int f=0;f<m.m;f++)to[f][f]=true;for(int z=0;z<m.m;z++)for(int f=0;f<m.m;f++)for(int h=0;h<m.m;h++)to[f][h]|=to[f][z]&&to[z][h];
    if(!clocked){double last=-1e300;for(int i=0;i<k;i++)for(int f=0;f<m.m;f++)if(!(outer>>(i*m.m+f)&1))last=max(last,C[ext[i][f]].t);
    bool out[D+2][D+2]={};bool any=false;
    for(int f=0;f<m.m;f++){vector<int> fore;stamp++;for(int i=0;i<k;i++)if(outer>>(i*m.m+f)&1)reach(ext[i][f],true,last,fore,m.s,k);if(fore.empty())continue;
        for(int i=0;i<k;i++)for(int h=0;h<m.m;h++)if(!(outer>>(i*m.m+h)&1)&&mark[ext[i][h]]==stamp){out[f][h]=any=true;if(to[h][f]){loops++;return;}}}
    if(any){// a loop may leave and come back more than once
        bool all[D+2][D+2];for(int f=0;f<m.m;f++)for(int h=0;h<m.m;h++)all[f][h]=f!=h&&(to[f][h]||out[f][h]);for(int z=0;z<m.m;z++)for(int f=0;f<m.m;f++)for(int h=0;h<m.m;h++)all[f][h]|=all[f][z]&&all[z][h];for(int f=0;f<m.m;f++)if(all[f][f]){loops++;return;}
        for(int f=0;f<m.m;f++)for(int h=0;h<m.m;h++)to[f][h]=f==h||all[f][h];}}
    // carry it out
    int back_[D+2][D+2];for(int i=0;i<k;i++)for(int f=0;f<m.m;f++){const Cell&d=C[ext[i][f]],&c=C[m.s[i]];int p=-1;for(int q=0;q<=D;q++)if(d.n[q]==m.s[i]&&at(c,d.v[q])<0)p=q;back_[i][f]=p;}
    if(k==1){int v;if(freeV.size()){v=freeV.back();freeV.pop_back();}else v=names++;m.Q[0]=v;}
    int id[D+2];for(int f=0;f<m.m;f++){if(f<k)id[f]=m.s[f];else{id[f]=C.size();C.push_back(Cell());}}
    for(int f=0;f<m.m;f++){Cell&c=C[id[f]];c.w=0;int p=0;for(int i=0;i<k;i++){c.v[p]=m.Q[i];c.n[p]=ext[i][f];if(outer>>(i*m.m+f)&1)c.w|=1u<<p;C[ext[i][f]].n[back_[i][f]]=id[f];p++;}
        for(int h=0;h<m.m;h++)if(h!=f){c.v[p]=m.P[h];c.n[p]=id[h];if((pick>>pid(f,h)&1)?f<h:f>h)c.w|=1u<<p;p++;}}
    for(int i=0;i<k;i++)count(m.Q[i],m.m-(k-1));for(int f=0;f<m.m;f++)count(m.P[f],(m.m-1)-k);for(int f=0;f<m.m;f++)for(int j=0;j<=D;j++)home[C[id[f]].v[j]]=id[f];
    {int a[D+2],q=0;for(int i=0;i<k;i++)a[q++]=m.Q[i];for(int i=0;i<m.m;i++)a[q++]=m.P[i];for(int i=0;i<D+2;i++)for(int j=0;j<i;j++){int was=k-(i<k)-(j<k),now=m.m-(i>=k)-(j>=k);if(i<k&&j<k&&k<2)continue;if(now==was)continue;int x=was?E.find(key(a[i],a[j])):E.add(key(a[i],a[j]));E.change(x,now-was);}
        if(D==4)for(int x=0;x<D+2;x++)for(int y=0;y<x;y++)for(int w=0;w<y;w++){int q=(x<k)+(y<k)+(w<k),was=max(0,k-q),now=max(0,m.m-(3-q));if(q>k)continue;if(now==was)continue;uint64_t h=key3(a[x],a[y],a[w]);int t=was?F.find(h):F.add(h);F.change(t,now-was);}}
    for(int f=0;f<m.m;f++){const Cell&c=C[id[f]];for(int j=0;j<=D;j++)for(int q=0;q<j;q++){E.p[E.find(key(c.v[j],c.v[q]))].home=id[f];if(D==4)for(int z=0;z<q;z++)F.p[F.find(key3(c.v[j],c.v[q],c.v[z]))].home=id[f];}}
    if(k==1)N0++;if(k==D+1){N0--;freeV.push_back(m.P[0]);}
    if(clocked)for(int f=0;f<m.m;f++)C[id[f]].t=when[f];else{// give the new cells places in the order, first to last
    int seq[D+2];for(int f=0;f<m.m;f++)seq[f]=f;sort(seq,seq+m.m,[&](int x,int y){int a=0,b=0;for(int z=0;z<m.m;z++){a+=to[z][x];b+=to[z][y];}return a<b;});
    for(int x=0;x<m.m;x++)C[id[seq[x]]].t=NAN;// not placed yet: searches pass them by
    for(int x=0;x<m.m;x++){Cell&c=C[id[seq[x]]];for(int go=0;go<2;go++){double lo=-1e300,hi=1e300;for(int j=0;j<=D;j++){double u=C[c.n[j]].t;if(std::isnan(u))continue;if(c.w>>j&1)hi=min(hi,u);else lo=max(lo,u);}
            if(lo<hi){double y=lo<-1e299?hi-U()-1e-3:hi>1e299?lo+U()+1e-3:lo+(hi-lo)*(.25+.5*U());if(y<=lo||y>=hi){squeezed++;C[id[seq[x]]].t=NAN;vector<int> o;for(size_t i=0;i<C.size();i++)if(!std::isnan(C[i].t))o.push_back(i);sort(o.begin(),o.end(),[](int a,int b){return C[a].t<C[b].t;});for(size_t i=0;i<o.size();i++)C[o[i]].t=i+1;go--;continue;}c.t=y;break;}
            vector<int> fore,bk;stamp++;for(int j=0;j<=D;j++)if(c.w>>j&1)reach(c.n[j],true,lo,fore,nullptr,0);stamp++;for(int j=0;j<=D;j++)if(!(c.w>>j&1))reach(c.n[j],false,hi,bk,nullptr,0);reorder(bk,fore);}
        if(std::isnan(c.t)){fprintf(stderr,"no place\n");exit(3);}}}
    if(k>m.m){int z[D+2],c=0;for(int i=m.m;i<k;i++)z[c++]=m.s[i];sort(z,z+c,greater<int>());for(int i=0;i<c;i++)drop(z[i]);}
    done[k]++;total+=shift;}
void step(){tried++;if(mark.size()<C.size()+D+2)mark.resize(2*C.size()+1000,0);if(U()<.3)clocked?retime():flip();else replace();}
void start(){F.full=3;names=D+2;for(int x=0;x<D+2;x++){Cell c;int p=0;c.w=0;c.t=x;for(int i=0;i<D+2;i++)if(i!=x){if(x<i)c.w|=1u<<p;c.v[p]=i;c.n[p++]=i;}C.push_back(c);}N0=D+2;for(size_t i=0;i<C.size();i++)for(int j=0;j<=D;j++){count(C[i].v[j],1);home[C[i].v[j]]=i;for(int q=0;q<j;q++){uint64_t z=key(C[i].v[j],C[i].v[q]);int x=E.find(z);if(x<0)x=E.add(z);E.change(x,1);E.p[x].home=i;if(D==4)for(int w=0;w<q;w++){uint64_t h=key3(C[i].v[j],C[i].v[q],C[i].v[w]);int y=F.find(h);if(y<0)y=F.add(h);F.change(y,1);F.p[y].home=i;}}}}
double hinge_cost();
void audit(){if(pace&&fabs(total-hinge_cost())>1e-6*(1+fabs(total))){fprintf(stderr,"audit: hinge cost %g %g\n",total,hinge_cost());exit(2);}auto die=[](const char*s){fprintf(stderr,"audit: %s\n",s);exit(2);};map<vector<int>,pair<int,int>> cnt;set<vector<int>> cells;set<int> V;
    for(size_t i=0;i<C.size();i++){const Cell&c=C[i];vector<int> k(c.v,c.v+D+1);sort(k.begin(),k.end());if(!cells.insert(k).second)die("same cell twice");
        for(int j=0;j<=D;j++){V.insert(c.v[j]);const Cell&d=C[c.n[j]];int b=0,p=0;for(int q=0;q<=D;q++){p+=at(d,c.v[q])>=0;if(d.n[q]==int(i)&&at(c,d.v[q])<0){b++;if((d.w>>q&1)==(c.w>>j&1))die("wall without one writer and one reader");}}if(b!=1||p!=D)die("neighbor");if(c.w>>j&1){if(!(c.t<d.t))die("read before written");}else if(!(c.t>d.t))die("read before written");}
        for(int s=0;s<1<<(D+1);s++){if(__builtin_popcount(s)>D-1)continue;vector<int> f;for(int q=0;q<=D;q++)if(s>>q&1)f.push_back(c.v[q]);sort(f.begin(),f.end());auto&z=cnt[f];z.first+=((~c.w&((1<<(D+1))-1))&~s)==0;z.second+=(c.w&~s)==0;}}
    {map<int,int> d;for(auto&c:C)for(int j=0;j<=D;j++)d[c.v[j]]++;size_t z=0;for(auto&x:d){if(deg[x.first]!=x.second||at(C[home[x.first]],x.first)<0)die("site count");z+=x.second==D+1;}if(z!=ripe.size())die("ripe sites");map<uint64_t,int> e;for(auto&c:C)for(int j=0;j<=D;j++)for(int q=0;q<j;q++)e[key(c.v[j],c.v[q])]++;z=0;for(auto&x:e){int y=E.find(x.first);if(y<0||E.p[y].cells!=x.second)die("link count");const Cell&c=C[E.p[y].home];if(at(c,int(x.first>>32)-1)<0||at(c,int(x.first&0xffffffff)-1)<0)die("link home");z+=x.second==D;}if(z!=E.ripe.size()||e.size()!=E.n)die("ripe links");if(D==4){map<uint64_t,int> f;for(auto&c:C)for(int j=0;j<=D;j++)for(int q=0;q<j;q++)for(int w=0;w<q;w++)f[key3(c.v[j],c.v[q],c.v[w])]++;z=0;for(auto&x:f){int y=F.find(x.first);if(y<0||F.p[y].cells!=x.second)die("triangle count");const Cell&c=C[F.p[y].home];if(at(c,int(x.first>>42)-1)<0||at(c,int(x.first>>21&0x1fffff)-1)<0||at(c,int(x.first&0x1fffff)-1)<0)die("triangle home");z+=x.second==3;}if(z!=F.ripe.size()||f.size()!=F.n)die("ripe triangles");}}
    int n1=0;for(auto&x:cnt){if(once&&x.second!=make_pair(1,1))die("piece not written once and sealed once");n1+=x.first.size()==2;}if(int(V.size())!=N0)die("sites");if(D==3&&n1!=int(E.n))die("links");if(D==3&&n1!=N0+int(C.size()))die("Euler");}
struct Graph{vector<vector<int>> a;};
void look(const Graph&g,int src,int steps,Vec&ball,Vec&ret,double&mean,double&far){int n=g.a.size();mean=far=0;ball.assign(400,0);ret.assign(steps+1,0);
    for(int s=0;s<src;s++){int o=R(n);vector<int> d(n,-1),q{o};d[o]=0;double tot=0;for(size_t i=0;i<q.size();i++){int v=q[i];if(d[v]<400)ball[d[v]]+=1./src;tot+=d[v];for(int w:g.a[v])if(d[w]<0){d[w]=d[v]+1;q.push_back(w);}}
        mean+=tot/n/src;far+=double(d[q.back()])/src;Vec p(n,0),z(n);p[o]=1;for(int t=0;t<=steps;t++){ret[t]+=p[o]/src;for(int v=0;v<n;v++)z[v]=p[v]*.5;for(int v=0;v<n;v++)if(p[v]>0){double x=.5*p[v]/g.a[v].size();for(int w:g.a[v])z[w]+=x;}p.swap(z);}}}
vector<pair<int,int>> front;Graph instant(double now){// space at one time: the walls written before it and read after it, joined where they share a side
    Graph g;vector<vector<pair<int,int>>> id(C.size());vector<pair<int,int>> w;for(size_t i=0;i<C.size();i++)if(C[i].t<=now)for(int j=0;j<=D;j++)if((C[i].w>>j&1)&&C[C[i].n[j]].t>now){id[i].push_back({j,int(w.size())});w.push_back({int(i),j});}
    front=w;g.a.resize(w.size());for(size_t x=0;x<w.size();x++){const Cell&c=C[w[x].first];int j=w[x].second;for(int q=0;q<=D;q++)if(q!=j){// the side without site q: turn around it through written cells until the next open wall
            int side[D-1],p=0;for(int z=0;z<=D;z++)if(z!=j&&z!=q)side[p++]=c.v[z];int at0=w[x].first,out=q;
            for(;;){int n=C[at0].n[out];if(C[n].t>now){for(auto&y:id[at0])if(y.first==out)g.a[x].push_back(y.second);break;}int from=at0;at0=n;out=-1;for(int z=0;z<=D;z++){bool in=false;for(int h=0;h<D-1;h++)in|=C[at0].v[z]==side[h];if(!in&&C[at0].n[z]!=from)out=z;}}}}
    return g;}
double rounds(){// how long the world lasts, in rounds: (sum of space over time) squared over (sum of its square)
    vector<pair<double,int>> ev;for(auto&c:C)ev.push_back({c.t,2*__builtin_popcount(c.w)-(D+1)});sort(ev.begin(),ev.end());double all=0,sq=0;long S=0;for(size_t i=0;i+1<ev.size();i++){S+=ev[i].second;double d=ev[i+1].first-ev[i].first;all+=S*d;sq+=double(S)*S*d;}return all*all/sq;}
void put(const char*name,const Vec&v,bool all=true){printf(",\"%s\":[",name);for(size_t i=0;i<v.size()&&(all||v[i]>0);i++)printf("%s%.5g",i?",":"",v[i]);printf("]");}
int main(int argc,char**argv){map<string,double> a={{"target",1000},{"ka",0},{"kc",1},{"eps",.0005},{"warm",200},{"sweeps",200},{"every",20},{"seed",1},{"src",3},{"steps",110},{"exact",0},{"clock",0},{"pace",0},{"form",1},{"most",1},{"once",1},{"longka",99},{"long",0},{"goal",0},{"thin",8},{"probe",0},{"shape",0}};
    for(int i=1;i<argc;i++){string s=argv[i];size_t e=s.find('=');if(!a.count(s.substr(0,e)))return fprintf(stderr,"unknown %s\n",argv[i]),1;a[s.substr(0,e)]=atof(s.c_str()+e+1);}
    target=a["target"];ka=a["ka"];kc=a["kc"];eps=a["eps"];rng.seed(uint64_t(a["seed"])*7919+13);clocked=a["clock"];pace=a["pace"];form=a["form"];most=a["most"];once=a["once"];tables();for(auto&t:tab)for(auto&o:t.ok)sort(o.begin(),o.end());start();total=hinge_cost();audit();
    if(a["exact"]>0){map<pair<int,int>,long> h;for(long i=0;i<long(a["exact"]);i++){step();if(C.size()>4000)return fprintf(stderr,"cap\n"),1;if(i%8==0)h[{N0,int(C.size())}]++;if(i%1000003==0)audit();}audit();for(auto&x:h)printf("%d %d %ld\n",x.first.first,x.first.second,x.second);return 0;}
    int warm=a["warm"],sweeps=a["sweeps"],every=a["every"];bool full=false;int settled=0;
    for(int s=1;s<=warm+sweeps||a["goal"]>0;s++){// start with a chosen duration: a world of target/thin cells with cheap sites is stretched until it lasts `goal` rounds. Settling is counted from there
            if(a["goal"]>0){if(s==1)a["long"]=1e9;if(s>60000)return fprintf(stderr,"start not reached\n"),4;if(s%10==0&&rounds()>=a["goal"]){if(a["probe"])return printf("start reached after %d sweeps\n",s),0;settled=s;a["goal"]=a["long"]=0;s=1;full=true;}}
            bool thin=s<=a["long"];ka=thin?a["longka"]:a["ka"];target=thin?a["target"]/a["thin"]:a["target"];// a long thin start: a small world with cheap sites stretches into a thread, and is then fed to full size
        double sum=0;for(int i=0;i<target;i++){step();sum+=C.size();}double mean=sum/target;full|=mean>.9*target||s>warm/10;if((s<=warm||a["goal"]>0)&&full)kc+=max(-.02,min(.02,.3*eps*(mean-target)));if(s%50==0&&!clocked)spread_out();if(s%50==0&&clocked){double z=0;for(auto&c:C)z+=c.t;z/=C.size();for(auto&c:C)c.t-=z;}
        if(s%every==0&&!(a["goal"]>0)){if(s%(25*every)==0||s==warm+sweeps)audit();int n=C.size();vector<int> o(n),up(n,0),dn(n,0);for(int i=0;i<n;i++)o[i]=i;sort(o.begin(),o.end(),[](int x,int y){return C[x].t<C[y].t;});
            for(int c:o)for(int j=0;j<=D;j++)if(C[c].w>>j&1)up[C[c].n[j]]=max(up[C[c].n[j]],up[c]+1);for(int i=n-1;i>=0;i--){int c=o[i];for(int j=0;j<=D;j++)if(C[c].w>>j&1)dn[c]=max(dn[c],dn[C[c].n[j]]+1);}int span=0;for(int x:up)span=max(span,x);
            Vec space(span+1,0),still(span+1,0);for(int c=0;c<n;c++)for(int j=0;j<=D;j++)if(C[c].w>>j&1)for(int h=up[c];h<up[C[c].n[j]];h++)space[h]+=1;// walls written by step h and not yet read: the size of space, taking every cell as early as it can come
            vector<int> kinds(D+2,0),deg(names,0);for(auto&c:C){kinds[D+1-__builtin_popcount(c.w)]++;for(int j=0;j<=D;j++)deg[c.v[j]]++;}Graph g;g.a.resize(n);for(int i=0;i<n;i++)g.a[i].assign(C[i].n,C[i].n+D+1);Vec b,r;double m,f;look(g,a["src"],a["steps"],b,r,m,f);vector<int> lk(names,0);for(uint64_t x:E.all()){lk[(x>>32)-1]++;lk[(x&0xffffffff)-1]++;}
            printf("{\"stretched\":%d,\"sweep\":%d,\"warm\":%d,\"N\":%d,\"N0\":%d,\"kc\":%.4f,\"span\":%d,\"mean\":%.3f,\"far\":%.2f,\"top\":%d,\"hub\":%.5f,\"flips\":%ld,\"done\":[%ld,%ld,%ld,%ld,%ld],\"loops\":%ld,\"visited\":%.2f,\"tried\":%ld",settled,s,s<=warm,n,N0,kc,span,m,f,*max_element(lk.begin(),lk.end()),*max_element(deg.begin(),deg.end())/double(n),flips,done[1],done[2],done[3],D>2?done[4]:0,D>3?done[D+1]:0,loops,double(visited)/tried,tried);
            put("cret",r);put("cball",b,false);put("space",space);{// the same reading for every kind of world: a cell's time is halfway between its earliest and its latest place, counted along chains of writing
                Vec o2(2*span+2,0);double slack=0;for(int c=0;c<n;c++){slack+=span-dn[c]-up[c];for(int j=0;j<=D;j++)if(C[c].w>>j&1){int e=C[c].n[j];o2[up[c]+span-dn[c]]+=1;o2[up[e]+span-dn[e]]-=1;}}
                double all=0,sq=0,mid=0,S=0;for(int h=0;h<2*span;h++){S+=o2[h];o2[h]=S;all+=S*.5;sq+=S*S*.5;mid+=S*.5*(h+.5)*.5;}mid/=all;double w=all*all/sq;Vec prof(101,0);for(int h=0;h<2*span;h++){double x0=(h*.5-mid)/w,x1=((h+1)*.5-mid)/w;int b0=max(0,int(floor((x0+1.25)*40))),b1=min(100,int(floor((x1+1.25)*40)));for(int b=b0;b<=b1;b++){double l=max(x0,b/40.-1.25),g=min(x1,(b+1)/40.-1.25);if(g>l)prof[b]+=o2[h]*(g-l)*40;}}
                double lags=0,rings=0,worst=0;if(D==3)for(auto&l:E.p)if(l.key){const Cell&c=C[l.home];int a=int(l.key>>32)-1,b=int(l.key&0xffffffff)-1,x=-1,y=-1;for(int q=0;q<=D;q++)if(c.v[q]!=a&&c.v[q]!=b)(x<0?x:y)=c.v[q];int st[1]={l.home};int z=abs(around(l.home,x,y,st,1));lags+=z;worst=max(worst,double(z));rings++;}
                printf(",\"inner\":[%.3f,%.3f,%.4f],\"lag\":[%.4f,%.0f]",w,sq/all,slack/n/span,rings?lags/rings:0,worst);put("iprofile",prof);}
            if(clocked){double lo=1e300,hi=-1e300,all=0,sq=0;vector<pair<double,int>> ev;for(auto&c:C){lo=min(lo,c.t);hi=max(hi,c.t);ev.push_back({c.t,2*__builtin_popcount(c.w)-(D+1)});}sort(ev.begin(),ev.end());int S=0;Vec prof(101,0);double mid=0;for(size_t i=0;i+1<ev.size();i++){S+=ev[i].second;double dt=ev[i+1].first-ev[i].first;all+=S*dt;sq+=double(S)*S*dt;mid+=S*dt*.5*(ev[i].first+ev[i+1].first);}mid/=all;double width=all*all/sq;// size of space over time, in units of its own width
                S=0;for(size_t i=0;i+1<ev.size();i++){S+=ev[i].second;double x0=(ev[i].first-mid)/width,x1=(ev[i+1].first-mid)/width;int b0=max(0,int(floor((x0+1.25)*40))),b1=min(100,int(floor((x1+1.25)*40)));for(int b=b0;b<=b1;b++){double l=max(x0,b/40.-1.25),h=min(x1,(b+1)/40.-1.25);if(h>l)prof[b]+=S*(h-l)*40;}}
                printf(",\"time\":[%.4f,%.4f,%.3f]",hi-lo,width,sq/all);put("profile",prof);
                S=0;int best=0;double when=0;for(size_t i=0;i+1<ev.size();i++){S+=ev[i].second;if(S>best){best=S;when=.5*(ev[i].first+ev[i+1].first);}}printf(",\"instants\":[");for(int h=-2;h<=2;h++){Graph u=instant(when+h*.12*width);if(u.a.size()<5)u=instant(when);Vec ub,ur;double um,uf;look(u,2,80,ub,ur,um,uf);printf("%s[%zu,%.3f,%.4g,%.4g,%.4g]",h>-2?",":"",u.a.size(),um,ur[20],ur[40],ur[80]);}printf("]");}printf(",\"kinds\":[");for(int i=0;i<D+2;i++)printf("%s%d",i?",":"",kinds[i]);printf("]");if(a["shape"]&&clocked&&s>warm){// the space itself at its widest moment: the sites of every wall
                vector<pair<double,int>> ev;for(auto&c:C)ev.push_back({c.t,2*__builtin_popcount(c.w)-(D+1)});sort(ev.begin(),ev.end());int S=0,best=0;double when=0;for(size_t i=0;i+1<ev.size();i++){S+=ev[i].second;if(S>best){best=S;when=.5*(ev[i].first+ev[i+1].first);}}instant(when);printf(",\"shape\":[");bool z=false;for(auto&x:front)for(int q=0;q<=D;q++)if(q!=x.second){printf("%s%d",z?",":"",C[x.first].v[q]);z=true;}printf("]");}if(a["shape"]){// space again, by a reading that needs no clock: a cell's place is halfway between its earliest and its latest along chains of writing
                vector<double> keep(n);Vec o3(2*span+3,0);for(int c=0;c<n;c++){keep[c]=C[c].t;for(int j=0;j<=D;j++)if(C[c].w>>j&1){int e=C[c].n[j];o3[up[c]+span-dn[c]]+=1;o3[up[e]+span-dn[e]]-=1;}}
                double S=0,best=0;int h0=0;for(int h=0;h<=2*span;h++){S+=o3[h];if(S>best){best=S;h0=h;}}for(int c=0;c<n;c++)C[c].t=up[c]+span-dn[c];Graph u=instant(h0+.5);for(int c=0;c<n;c++)C[c].t=keep[c];
                if(s>warm){printf(",\"chain\":[");bool z=false;for(auto&x:front)for(int q=0;q<=D;q++)if(q!=x.second){printf("%s%d",z?",":"",C[x.first].v[q]);z=true;}printf("]");}
                // how many pieces it falls into, following its own sides
                int N=u.a.size(),big=0,parts=0;vector<char> seen(N,0);for(int i=0;i<N;i++)if(!seen[i]){parts++;vector<int> q{i};seen[i]=1;for(size_t k=0;k<q.size();k++)for(int w:u.a[q[k]])if(!seen[w]){seen[w]=1;q.push_back(w);}big=max(big,int(q.size()));}printf(",\"parts\":[%d,%d,%d]",N,parts,big);}
            printf("}\n");fflush(stdout);}}
}
