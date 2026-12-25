// A closed world made of cells of five sites, under the repaired rule: a piece may not be written again while it is open. Once it is sealed, a new link between the same two sites is a new link.
// Each wall is shared by two cells: one writes it, the other reads it. Each cell has a time, and nothing is read before it is written.
//   Rule 1. Every piece (link, triangle, wall) is written by one cell and sealed by one, and is open in between.
//   Rule 2. Two pieces with the same sites are never open together.
// So the open walls at any moment are a whole space with no piece twice, and each cell is one exchange in it.
// Weight exp(a sites - c cells - sum over walls of the time from written to read). Summed over times, that is the fair lottery: each stage weighs one over its number of open walls.
// c is tuned to hold the number of cells near a target.
// The old engine (../holding/write.cpp) knew a piece by its sites. Here every piece has a number of its own, and each cell knows the numbers of its pieces.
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
const int D=4,B=6;// sites of a cell less one, and sites of a region
struct Rng{uint64_t s[4];static uint64_t rot(uint64_t x,int k){return (x<<k)|(x>>(64-k));}// xoshiro256++, seeded through splitmix64
    void seed(uint64_t x){for(auto&v:s){x+=0x9E3779B97F4A7C15ull;uint64_t z=x;z=(z^(z>>30))*0xBF58476D1CE4E5B9ull;z=(z^(z>>27))*0x94D049BB133111EBull;v=z^(z>>31);}}
    uint64_t operator()(){uint64_t r=rot(s[0]+s[3],23)+s[0],t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rot(s[3],45);return r;}} rng;
double U(){return (rng()>>11)*0x1p-53;}int R(int n){return int((unsigned __int128)rng()*unsigned(n)>>64);}
inline int bits(unsigned x){return __builtin_popcount(x);}
struct alignas(64) Cell{int v[5],n[5];unsigned w;double t;alignas(64) int id[32];};// v: sites. n: the neighbour across the wall opposite site i. w: bit i set if this cell writes that wall. id[mask]: the piece made of the sites in mask, for 2 to 4 sites
vector<Cell> C;
int at(const Cell&c,int v){for(int i=0;i<5;i++)if(c.v[i]==v)return i;return -1;}
int across(int c,int j){const Cell&a=C[c],&b=C[a.n[j]];int q=at(b,a.v[j]);if(q>=0)return q;for(int i=0;i<5;i++)if(at(a,b.v[i])<0)return i;return -1;}// which wall of the neighbour is this one. Two cells may have the same five sites
// a cell writes the pieces that contain every site opposite a wall it reads, and seals those that contain every site opposite a wall it writes
inline bool writes(unsigned w,unsigned sub){return ((31&~w)&~sub)==0;}inline bool seals(unsigned w,unsigned sub){return (w&~sub)==0;}
// ---- pieces. Those with the same sites are found through a table
struct alignas(64) Piece{int wr,se,twin,before,size,cells,ripe,next,prev;uint32_t h;int s[4];};// twin, before: the ring of all pieces with the same sites. Alone, a piece is its own twin
vector<Piece> P;vector<int> spare,bucket(1<<14,-1);size_t live=0;
vector<int> ripe2,ripe3;// links in exactly 4 cells and triangles in exactly 3: only they can be removed by a move
uint32_t hashed(const int*s,int k){uint64_t z=k;for(int i=0;i<k;i++){z^=uint64_t(s[i])+1;z*=0x9E3779B97F4A7C15ull;z^=z>>29;}return uint32_t(z>>16);}
void hook(int x){Piece&p=P[x];int b=p.h&(bucket.size()-1);p.prev=-1;p.next=bucket[b];if(p.next>=0)P[p.next].prev=x;bucket[b]=x;}
void unhook(int x){Piece&p=P[x];if(p.prev>=0)P[p.prev].next=p.next;else bucket[p.h&(bucket.size()-1)]=p.next;if(p.next>=0)P[p.next].prev=p.prev;}
int make(const int*s,int k){int x;if(spare.size()){x=spare.back();spare.pop_back();}else{x=P.size();P.push_back(Piece());}Piece&p=P[x];p.size=k;for(int i=0;i<k;i++)p.s[i]=s[i];sort(p.s,p.s+k);p.h=hashed(p.s,k);p.cells=0;p.wr=p.se=p.ripe=-1;
    p.twin=p.before=x;{for(int y=bucket[p.h&(bucket.size()-1)];y>=0;y=P[y].next){const Piece&q=P[y];if(q.h==p.h&&q.size==k&&equal(q.s,q.s+k,p.s)){int z=q.twin;P[y].twin=x;p.before=y;p.twin=z;P[z].before=x;break;}}}
    if(++live>bucket.size()){bucket.assign(2*bucket.size(),-1);for(size_t i=0;i<P.size();i++)if(int(i)!=x&&P[i].size)hook(i);}hook(x);return x;}
void cells(int x,int d){Piece&p=P[x];vector<int>*l=p.size==2?&ripe2:p.size==3?&ripe3:nullptr;int full=p.size==2?4:3;if(l){bool a=p.cells==full,b=p.cells+d==full;if(a&&!b){int y=l->back();(*l)[p.ripe]=y;P[y].ripe=p.ripe;l->pop_back();p.ripe=-1;}if(!a&&b){p.ripe=l->size();l->push_back(x);}}
    p.cells+=d;if(!p.cells){P[p.before].twin=p.twin;P[p.twin].before=p.before;unhook(x);p.size=0;live--;spare.push_back(x);}}
bool ever=false;// the old wording: a piece may not be written again in all of history, open or not
bool meets(const Piece&q,double from,double to){return ever||!(C[q.se].t<from||C[q.wr].t>to);}
bool twice(const int*s,int k,uint32_t h,double from,double to){// would a new piece with these sites be open together with another, at some moment in between?
    for(int y=bucket[h&(bucket.size()-1)];y>=0;y=P[y].next){const Piece&q=P[y];if(q.h==h&&q.size==k&&equal(q.s,q.s+k,s)){int z=y;do{if(meets(P[z],from,to))return true;z=P[z].twin;}while(z!=y);return false;}}return false;}
inline bool twice(int x,double from,double to){for(int z=P[x].twin;z!=x;z=P[z].twin)if(meets(P[z],from,to))return true;return false;}
inline bool twice(int x){const Piece&p=P[x];return p.twin!=x&&twice(x,C[p.wr].t,C[p.se].t);}
// ---- sites
vector<int> freeV,deg,home,ripe,where;int N0=0,names=0;double ka,kc,eps,crowd=0;int target;
void room(int v){if(v>=int(deg.size())){deg.resize(v+1,0);home.resize(v+1,-1);where.resize(v+1,-1);}}
void count(int v,int d){room(v);bool a=deg[v]==5;deg[v]+=d;bool b=deg[v]==5;if(a&&!b){int l=ripe.back();ripe[where[v]]=l;where[l]=where[v];ripe.pop_back();where[v]=-1;}if(!a&&b){where[v]=ripe.size();ripe.push_back(v);}}
// ---- the local rule. Old cells i=0..k-1 leave out Q_i, new cells f=0..m-1 leave out P_f. A piece is a subset of the six sites: bits 0..k-1 are Q, bits k.. are P
int pairs(int n){return n*(n-1)/2;}int pid(int i,int j){if(i>j)swap(i,j);return j*(j-1)/2+i;}
struct Table{int k,m,no,wi,wn;vector<vector<int>> ok;};// ok[outer | old inside << no] = allowed insides after the move
Table tab[B];
void sources(int k,int m,bool isnew,int outer,int inside,vector<array<signed char,2>>&cnt){cnt.assign(1<<B,{0,0});int n=isnew?m:k;
    for(int c=0;c<n;c++){int miss=isnew?1<<(k+c):1<<c,read=0,wrote=0;
        for(int o=0;o<(isnew?k:m);o++){int bit=isnew?o*m+c:c*m+o,site=isnew?1<<o:1<<(k+o);(outer>>bit&1?wrote:read)|=site;}
        for(int o=0;o<n;o++)if(o!=c){bool w=(inside>>pid(c,o)&1)?c<o:c>o;(w?wrote:read)|=isnew?1<<(k+o):1<<o;}// inside bit set: the lower-numbered cell writes the shared wall
        for(int s=0;s<1<<B;s++)if(!(s&miss)&&bits(s)<=D-1){cnt[s][0]+=(read&~s)==0;cnt[s][1]+=(wrote&~s)==0;}}}
void tables(){for(int k=1;k<=D+1;k++){Table&t=tab[k];t.k=k;t.m=B-k;t.no=k*t.m;t.wi=pairs(k);t.wn=pairs(t.m);t.ok.resize(size_t(1)<<(t.no+t.wi));int Q=(1<<k)-1,PP=((1<<B)-1)&~Q;vector<array<signed char,2>> a;
        for(int o=0;o<1<<t.no;o++){vector<vector<array<signed char,2>>> nb(1<<t.wn);for(int w=0;w<1<<t.wn;w++)sources(k,t.m,true,o,w,nb[w]);
            for(int i=0;i<1<<t.wi;i++){sources(k,t.m,false,o,i,a);for(int w=0;w<1<<t.wn;w++){bool ok=true;{int b=0;for(int f=0;f<t.m;f++){int c=0;for(int h=0;h<t.m;h++)if(h!=f)c+=((w>>pid(f,h)&1)?f>h:f<h);b|=1<<c;}ok=b==(1<<t.m)-1;}// one cell first, one second, and so on
                for(int s=0;s<(1<<B)&&ok;s++)if(bits(s)<=D-1){bool q=(s&Q)==Q,p=(s&PP)==PP;if(q)ok=nb[w][s][0]==1&&nb[w][s][1]==1;else if(!p)ok=nb[w][s]==a[s];else ok=a[s][0]==1&&a[s][1]==1;}
                    if(ok)t.ok[o|size_t(i)<<t.no].push_back(w);}}}}}
struct Move{int k,m,P[B],Q[B],s[B];};
bool build(Move&m,int s,int k,const int*o){const Cell&c=C[s];m.k=k;m.m=B-k;for(int i=0;i<m.m;i++)m.P[i]=c.v[o[i]];if(k==1){m.s[0]=s;m.Q[0]=-1;return true;}
    int w=-1;for(int i=0;i<k-1;i++){int j=o[m.m+i],n=c.n[j];m.Q[i]=c.v[j];m.s[i]=n;const Cell&d=C[n];int x=-1;for(int q=0;q<5;q++)if(at(c,d.v[q])<0){x=d.v[q];break;}if(x<0||(w>=0&&x!=w))return false;w=x;}
    m.Q[k-1]=w;m.s[k-1]=s;for(int i=0;i<k;i++)for(int j=0;j<i;j++)if(m.s[i]==m.s[j])return false;
    for(int i=0;i<k;i++)for(int j=0;j<k;j++)if(i!=j){const Cell&d=C[m.s[i]];int q=at(d,m.Q[j]);if(q<0||d.n[q]!=m.s[j])return false;}// every two of them share the wall they should
    return true;}
// ---- times
struct Win{double lo,hi;};const double rate=D+1;
double draw(const Win&w){if(w.lo<-1e299)return w.hi+log(1-U())/rate;if(w.hi>1e299)return w.lo-log(1-U())/rate;return w.lo+(w.hi-w.lo)*U();}
double lnq(const Win&w,double t){if(w.lo<-1e299)return log(rate)-rate*(w.hi-t);if(w.hi>1e299)return log(rate)-rate*(t-w.lo);return -log(w.hi-w.lo);}// density of draw
double wait(unsigned w,double t){return t*(5-2*bits(w));}// share of the total waiting cost that depends on t: reads less writes
double ordered(int m,const Win*w,int pick,double*t,bool mk){int q[B],b[B];for(int f=0;f<m;f++){q[f]=f;b[f]=0;for(int h=0;h<m;h++)if(h!=f)b[f]+=((pick>>pid(f,h)&1)?f>h:f<h);}sort(q,q+m,[&](int x,int y){return b[x]<b[y];});double hi[B],h=1e300;for(int i=m-1;i>=0;i--)hi[i]=h=min(h,w[q[i]].hi);
    double lo=-1e300,l=0;for(int i=0;i<m;i++){lo=max(lo,w[q[i]].lo);Win z{lo,hi[i]};if(!(z.lo<z.hi))return NAN;if(mk)t[q[i]]=draw(z);double x=t[q[i]];if(!(x>z.lo&&x<z.hi))return NAN;l+=lnq(z,x);lo=x;}return l;}// times for m cells in a given order: each in turn, between the walls it must respect. Returns the log density, or NAN if the order does not fit
bool legal(int s,int j,int e,int i,unsigned na,unsigned nb){const Cell&a=C[s],&b=C[e];unsigned wa=a.w,wb=b.w;// same pieces written and sealed before and after two neighbours trade places
    for(unsigned sub=0;sub<32;sub++){if(bits(sub)>D-1)continue;if(sub>>j&1){if(writes(wa,sub)!=writes(na,sub)||seals(wa,sub)!=seals(na,sub))return false;}else{unsigned o=0;for(int q=0;q<5;q++)if(sub>>q&1)o|=1u<<at(b,a.v[q]);if(writes(wa,sub)+writes(wb,o)!=writes(na,sub)+writes(nb,o)||seals(wa,sub)+seals(wb,o)!=seals(na,sub)+seals(nb,o))return false;}
        if((sub>>i&1)&&(writes(wb,sub)!=writes(nb,sub)||seals(wb,sub)!=seals(nb,sub)))return false;}
    return true;}
void claim(int c){const Cell&x=C[c];for(int s=3;s<31;s++)if(bits(s)>1){if(writes(x.w,s))P[x.id[s]].wr=c;if(seals(x.w,s))P[x.id[s]].se=c;}}
bool clash(int c){const Cell&x=C[c];for(int s=3;s<31;s++)if(bits(s)>1&&(writes(x.w,s)||seals(x.w,s))&&twice(x.id[s]))return true;return false;}
// ---- space held near chosen counts at time 0, with the numbers of cells before and after it held as well. A cell written before 0 has added to space the walls it writes less those it reads, and one site if it writes four walls, or taken one away if it writes one
struct Hold{bool on=false;double n,m,c,al,be,ga,mu=0,nu=0;long n0=0,m0=0,c0=0;double cost(long a,long b,long d)const{return al*(a-n)*(a-n)+be*(b-m)*(b-m)+ga*(d-c)*(d-c)-mu*a-nu*b;}}held;
struct Sum{long n=0,m=0,c=0;void add(int b,double t,int sign){if(t<0){n+=sign*(2*b-5);m+=sign*(b==5?5:b==4?1:b==1?-1:b==0?-5:0);c+=sign;}}};// b: walls written
double change(const Sum&d){if(held.on&&held.n0+d.n<5)return 1e9;// time 0 stays within the life of the world
    return held.on&&(d.n||d.m||d.c)?held.cost(held.n0+d.n,held.m0+d.m,held.c0+d.c)-held.cost(held.n0,held.m0,held.c0):0;}
void keep(const Sum&d){held.n0+=d.n;held.m0+=d.m;held.c0+=d.c;}
long tried=0,done[B]={0},flips=0,stopped[2]={0};
void retime(){int s=R(C.size());if(U()<.5){// one cell, order of neighbours unchanged, exact draw. Not allowed if a piece would then be open together with its like
        Cell&c=C[s];double lo=-1e300,hi=1e300,was=c.t;for(int j=0;j<5;j++)if(c.w>>j&1)hi=min(hi,C[c.n[j]].t);else lo=max(lo,C[c.n[j]].t);int g=5-2*bits(c.w);// weight exp(-g t)
        if(lo<-1e299)c.t=hi+log(1-U())/double(-g);else if(hi>1e299)c.t=lo-log(1-U())/double(g);else{double w=hi-lo,u=U();c.t=g>0?lo-log1p(-u*-expm1(-g*w))/g:hi+log1p(-u*-expm1(g*w))/-g;}
        Sum d;d.add(bits(c.w),was,-1);d.add(bits(c.w),c.t,1);double g2=change(d);if(!(c.t>lo&&c.t<hi)||(g2>0&&!(U()<exp(-g2)))){c.t=was;return;}if(clash(s)){stopped[0]++;c.t=was;return;}keep(d);return;}
    int j=R(5),e=C[s].n[j],i=across(s,j);Cell&a=C[s],&b=C[e];Win x{-1e300,1e300},y=x;// two neighbours together: they may trade places
    for(int q=0;q<5;q++){if(q!=j){if(a.n[q]==e)return;double u=C[a.n[q]].t;if(a.w>>q&1)x.hi=min(x.hi,u);else x.lo=max(x.lo,u);}if(q!=i){double u=C[b.n[q]].t;if(b.w>>q&1)y.hi=min(y.hi,u);else y.lo=max(y.lo,u);}}
    double ta=draw(x),tb=draw(y);if(!(ta>x.lo&&ta<x.hi&&tb>y.lo&&tb<y.hi)||ta==tb)return;unsigned na=ta<tb?a.w|(1u<<j):a.w&~(1u<<j),nb=ta<tb?b.w&~(1u<<i):b.w|(1u<<i);bool turn=na!=a.w;
    double g=wait(a.w,a.t)+wait(b.w,b.t)-wait(na,ta)-wait(nb,tb)+lnq(x,a.t)+lnq(y,b.t)-lnq(x,ta)-lnq(y,tb);Sum d;d.add(bits(a.w),a.t,-1);d.add(bits(b.w),b.t,-1);d.add(bits(na),ta,1);d.add(bits(nb),tb,1);g-=change(d);if(g<0&&!(U()<exp(g)))return;if(turn&&!legal(s,j,e,i,na,nb))return;
    double oa=a.t,ob=b.t;unsigned va=a.w,vb=b.w;a.t=ta;b.t=tb;a.w=na;b.w=nb;if(turn){claim(s);claim(e);}if(clash(s)||clash(e)){stopped[0]++;a.t=oa;b.t=ob;a.w=va;b.w=vb;if(turn){claim(s);claim(e);}return;}keep(d);flips+=turn;}
void drop(int s){int l=C.size()-1;if(s!=l){int q[5];for(int j=0;j<5;j++)q[j]=across(l,j);for(int j=0;j<5;j++)C[C[l].n[j]].n[q[j]]=s;C[s]=C[l];Cell&c=C[s];for(int j=0;j<5;j++)if(home[c.v[j]]==l)home[c.v[j]]=s;for(int x=3;x<31;x++)if(bits(x)>1){Piece&p=P[c.id[x]];if(p.wr==l)p.wr=s;if(p.se==l)p.se=s;}}C.pop_back();}
double fix(double n){double x=n-target,c=.5/eps;return fabs(x)<c?eps*x*x:fabs(x)-.25/eps;}
double choose(int j,int n){double x=1;for(int i=0;i<j;i++)x=x*(n-i)/(i+1);return x;}
double timing=.3,fresh=.1;// the share of tries that only change times, and the share of the others that write a new site, or take one away. They change how fast a run forgets, and not what it settles to
void replace(){double u=U();int n=C.size(),k=u<fresh?1:u<2*fresh?5:2+R(3),o[5],n2=n+B-2*k,s=R(n);double g=ka*((k==1)-(k==5))-kc*(B-2*k)-fix(n2)+fix(n);
    for(int i=0;i<5;i++)o[i]=i;for(int i=0;i<5;i++)swap(o[i],o[i+R(5-i)]);// the odds of proposing this move, and below of proposing its undoing
    if(k==5){if(ripe.empty())return;int v=ripe[R(ripe.size())];s=home[v];swap(o[0],o[find(o,o+5,at(C[s],v))-o]);g+=log(double(ripe.size()));}
    else if(k==3||k==4){auto&l=k==4?ripe2:ripe3;if(l.empty())return;const Piece&p=P[l[R(l.size())]];s=p.wr;for(int i=0;i<p.size;i++)swap(o[i],o[find(o,o+5,at(C[s],p.s[i]))-o]);g+=log(double(l.size()));}
    else g+=log(n*choose(B-k,5)/k);
    Move m;if(!build(m,s,k,o))return;Table&t=tab[k];const int Qm=(1<<k)-1,Pm=63&~Qm;
    int id[64],six[B];for(int i=0;i<k;i++)six[i]=m.Q[i];for(int f=0;f<m.m;f++)six[k+f]=m.P[f];// the pieces of the region, by their sites among the six
    auto was=[&](int y){return k-bits(y&Qm);};auto now=[&](int y){return m.m-bits(y&Pm);};// how many old and new cells have a piece
    if(k==1){int z=1;for(int i=0;i<5;i++){int d=deg[C[s].v[i]];z+=(d+3==5)-(d==5);}g-=log(double(ripe.size()+z));}
    else if(k==4||k==5)g-=log(n2*choose(k,5)/m.m);// for k=2 and 3 the number of ways back comes below
    int ext[B][B],back_[B][B],outer=0,in=0;for(int i=0;i<k;i++){const Cell&c=C[m.s[i]];for(int f=0;f<m.m;f++){int j=at(c,m.P[f]);ext[i][f]=c.n[j];if(c.w>>j&1)outer|=1<<(i*m.m+f);}for(int j=i+1;j<k;j++)if(c.w>>at(c,m.Q[j])&1)in|=1<<pid(i,j);}
    auto&ok=t.ok[outer|size_t(in)<<t.no];if(ok.empty())return;double when[B],old[B];
    Win w[B],v[B];for(int f=0;f<m.m;f++)w[f]={-1e300,1e300};for(int i=0;i<k;i++)v[i]={-1e300,1e300};
    for(int i=0;i<k;i++)for(int f=0;f<m.m;f++){double x=C[ext[i][f]].t;if(outer>>(i*m.m+f)&1){w[f].hi=min(w[f].hi,x);v[i].hi=min(v[i].hi,x);}else{w[f].lo=max(w[f].lo,x);v[i].lo=max(v[i].lo,x);}}
    int pick=ok[R(ok.size())];double q=ordered(m.m,w,pick,when,true);if(std::isnan(q))return;g-=q;for(int i=0;i<k;i++)old[i]=C[m.s[i]].t;q=ordered(k,v,in,old,false);if(std::isnan(q))return;g+=q;for(int i=0;i<k;i++)g+=wait(C[m.s[i]].w,old[i]);
    {Table&r=tab[m.m];int ro=0;for(int i=0;i<k;i++)for(int f=0;f<m.m;f++)if(outer>>(i*m.m+f)&1)ro|=1<<(f*k+i);g+=log(double(ok.size())/r.ok[ro|size_t(pick)<<r.no].size());}
    int nr[B],nw[B];for(int f=0;f<m.m;f++){int wr=0;nr[f]=nw[f]=0;for(int i=0;i<k;i++)if(outer>>(i*m.m+f)&1){wr++;nw[f]|=1<<i;}else nr[f]|=1<<i;for(int h=0;h<m.m;h++)if(h!=f){if(when[f]<when[h]){wr++;nw[f]|=1<<(k+h);}else nr[f]|=1<<(k+h);}g-=when[f]*(5-2*wr);}// nr, nw: sites opposite the walls it reads and writes
    if(crowd>0)for(int i=0;i<B;i++){double d=six[i]<0?0:deg[six[i]],e=now(1<<i)-was(1<<i);g-=crowd*e*(2*d+e);}// the far start: sites touched by many cells are made less likely
    Sum d;for(int i=0;i<k;i++)d.add(bits(C[m.s[i]].w),old[i],-1);for(int f=0;f<m.m;f++)d.add(bits(nw[f]),when[f],1);g-=change(d);
    double luck=log(U());if(k==2||k==3){// the move would be undone by choosing among the links in 4 cells, or the triangles in 3. That number is within 20 of the one now, so most tries can be turned down before it is counted
        if(!(luck<g-log(max(1.,double((k==2?ripe2:ripe3).size())-20))))return;}else if(!(luck<g))return;
    for(int i=0;i<k;i++){const Cell&c=C[m.s[i]];int b[5],y[32];for(int j=0;j<5;j++)b[j]=find(six,six+B,c.v[j])-six;y[0]=0;for(int x=1;x<31;x++){y[x]=y[x&(x-1)]|1<<b[__builtin_ctz(x)];if(x&(x-1))id[y[x]]=c.id[x];}}
    if(k==2||k==3){int sz=k==2?2:3,full=k==2?4:3,z=(k==2?ripe2:ripe3).size();for(int y=3;y<63;y++)if(bits(y)==sz){bool fresh=(y&Qm)==Qm,gone=(y&Pm)==Pm;int c0=fresh?0:P[id[y]].cells;z+=((gone?0:c0-(fresh?0:was(y))+now(y))==full)-(c0==full);}if(!(luck<g-log(double(z))))return;}
    // who writes and who seals each piece that stays or is new, and would it then be open together with its like?
    int wr[64],se[64];for(int y=3;y<63;y++){int b=bits(y);if(b<2||b>4||(y&Pm)==Pm)continue;wr[y]=se[y]=-1;for(int f=0;f<m.m;f++)if(!(y>>(k+f)&1)){if(!(nr[f]&~y))wr[y]=f;if(!(nw[f]&~y))se[y]=f;}
        if((y&Qm)==Qm){if(k==1)continue;int s4[4],c=0;for(int i=0;i<B;i++)if(y>>i&1)s4[c++]=six[i];sort(s4,s4+c);if(twice(s4,c,hashed(s4,c),when[wr[y]],when[se[y]])){stopped[1]++;return;}}
        else if(wr[y]>=0||se[y]>=0){const Piece&p=P[id[y]];if(p.twin!=id[y]&&twice(id[y],wr[y]>=0?when[wr[y]]:C[p.wr].t,se[y]>=0?when[se[y]]:C[p.se].t)){stopped[1]++;return;}}}
    // carry it out
    for(int i=0;i<k;i++)for(int f=0;f<m.m;f++)back_[i][f]=across(m.s[i],at(C[m.s[i]],m.P[f]));
    keep(d);if(k==1){int x;if(freeV.size()){x=freeV.back();freeV.pop_back();}else x=names++;m.Q[0]=six[0]=x;room(x);}
    int nid[B];for(int f=0;f<m.m;f++){if(f<k)nid[f]=m.s[f];else{nid[f]=C.size();C.push_back(Cell());}}
    for(int y=3;y<63;y++){int b=bits(y);if(b<2||b>4)continue;if((y&Pm)==Pm){cells(id[y],-P[id[y]].cells);continue;}if((y&Qm)==Qm){int s4[4],c=0;for(int i=0;i<B;i++)if(y>>i&1)s4[c++]=six[i];id[y]=make(s4,c);cells(id[y],now(y));}else if(now(y)!=was(y))cells(id[y],now(y)-was(y));
        if(wr[y]>=0)P[id[y]].wr=nid[wr[y]];if(se[y]>=0)P[id[y]].se=nid[se[y]];}
    for(int f=0;f<m.m;f++){Cell&c=C[nid[f]];c.w=0;c.t=when[f];int b[5],p=0;for(int i=0;i<B;i++)if(i!=k+f){c.v[p]=six[i];b[p]=i;if(i<k){c.n[p]=ext[i][f];C[ext[i][f]].n[back_[i][f]]=nid[f];}else c.n[p]=nid[i-k];if(nw[f]>>i&1)c.w|=1u<<p;p++;}
        for(int x=3;x<31;x++)if(bits(x)>1){int y=0;for(int j=0;j<5;j++)if(x>>j&1)y|=1<<b[j];c.id[x]=id[y];}}
    for(int i=0;i<k;i++)count(m.Q[i],m.m-(k-1));for(int f=0;f<m.m;f++)count(m.P[f],(m.m-1)-k);for(int f=0;f<m.m;f++)for(int j=0;j<5;j++)home[C[nid[f]].v[j]]=nid[f];
    if(k==1)N0++;if(k==5){N0--;freeV.push_back(m.P[0]);}
    if(k>m.m){int z[B],c=0;for(int i=m.m;i<k;i++)z[c++]=m.s[i];sort(z,z+c,greater<int>());for(int i=0;i<c;i++)drop(z[i]);}
    done[k]++;}
void step(){tried++;if(U()<timing)retime();else replace();}
void start(){names=B;for(int x=0;x<B;x++){Cell c;int p=0;c.w=0;c.t=x;for(int i=0;i<B;i++)if(i!=x){if(x<i)c.w|=1u<<p;c.v[p]=i;c.n[p++]=i;}C.push_back(c);}N0=B;map<vector<int>,int> made;
    for(int i=0;i<B;i++){Cell&c=C[i];for(int j=0;j<5;j++){count(c.v[j],1);home[c.v[j]]=i;}for(int x=3;x<31;x++)if(bits(x)>1){vector<int> s;for(int j=0;j<5;j++)if(x>>j&1)s.push_back(c.v[j]);auto q=made.find(s);int y=q==made.end()?made[s]=make(s.data(),s.size()):q->second;c.id[x]=y;cells(y,1);}}for(int i=0;i<B;i++)claim(i);}
void tally(){Sum d;for(auto&c:C)d.add(bits(c.w),c.t,1);held.n0=d.n;held.m0=d.m;held.c0=d.c;}
void rebuild(){// all pieces and lists afresh, from the cells, their neighbours and who writes. A piece is all the cells that hang together through walls that have it
    P.clear();spare.clear();fill(bucket.begin(),bucket.end(),-1);live=0;ripe2.clear();ripe3.clear();ripe.clear();fill(deg.begin(),deg.end(),0);fill(where.begin(),where.end(),-1);N0=0;room(names);for(auto&c:C)for(int&x:c.id)x=-1;
    for(size_t i=0;i<C.size();i++)for(int j=0;j<5;j++){count(C[i].v[j],1);home[C[i].v[j]]=i;}for(int v=0;v<names;v++)N0+=deg[v]>0;
    for(size_t i=0;i<C.size();i++)for(int x=3;x<31;x++)if(bits(x)>1&&C[i].id[x]<0){int s[4],k=0;for(int z=0;z<5;z++)if(x>>z&1)s[k++]=C[i].v[z];int y=make(s,k);vector<pair<int,int>> q{{int(i),x}};C[i].id[x]=y;
        for(size_t h=0;h<q.size();h++){int c=q[h].first,m=q[h].second;for(int j=0;j<5;j++)if(!(m>>j&1)){int e=C[c].n[j],o=0;for(int z=0;z<5;z++)if(m>>z&1)o|=1<<at(C[e],C[c].v[z]);if(C[e].id[o]<0){C[e].id[o]=y;q.push_back({e,o});}}}cells(y,q.size());}
    for(size_t i=0;i<C.size();i++)claim(i);}
void join(vector<Cell>&A,int&an){// the world in C is written after the world in A: the last cell of A and the first of C go, and the five cells of space they had are the same
    int l=-1,f=-1,k=A.size();for(int i=0;i<k;i++)if(A[i].w==0)l=i;for(size_t i=0;i<C.size();i++)if(C[i].w==31)f=i;Cell L=A[l],F=C[f];double shift=L.t-F.t;vector<int> name(names,-1);for(int j=0;j<5;j++)name[F.v[j]]=L.v[j];for(int&x:name)if(x<0)x=an++;
    int bl[5],bf[5];{swap(A,C);for(int j=0;j<5;j++)bl[j]=across(l,j);swap(A,C);}for(int j=0;j<5;j++)bf[j]=across(f,j);
    for(auto c:C){for(int j=0;j<5;j++){c.v[j]=name[c.v[j]];c.n[j]+=k;}c.t+=shift;A.push_back(c);}
    for(int j=0;j<5;j++){A[L.n[j]].n[bl[j]]=F.n[j]+k;A[F.n[j]+k].n[bf[j]]=L.n[j];}// wall j of L is wall j of F by the naming above. Its writer now meets its reader
    int z[2]={max(l,f+k),min(l,f+k)};for(int s:z){int e=A.size()-1;if(s!=e){for(auto&c:A)for(int&x:c.n)if(x==e)x=s;A[s]=A[e];}A.pop_back();}}
void audit(){auto die=[](const char*s){fprintf(stderr,"audit: %s\n",s);exit(2);};map<int,int> d;vector<int> cn(P.size(),0),wr(P.size(),-1),se(P.size(),-1);int first=0,last=0;
    for(size_t i=0;i<C.size();i++){const Cell&c=C[i];first+=c.w==31;last+=c.w==0;for(int j=0;j<5;j++){d[c.v[j]]++;for(int q=0;q<j;q++)if(c.v[q]==c.v[j])die("a site twice in a cell");int e=c.n[j],q=across(i,j);const Cell&b=C[e];if(q<0||b.n[q]!=int(i))die("neighbour");if((c.w>>j&1)==(b.w>>q&1))die("wall without one writer and one reader");if(c.w>>j&1?!(c.t<b.t):!(c.t>b.t))die("read before written");
            for(int x=3;x<31;x++)if(bits(x)>1&&!(x>>j&1)){int o=0;for(int z=0;z<5;z++)if(x>>z&1){int y=at(b,c.v[z]);if(y<0)die("wall");o|=1<<y;}if(b.id[o]!=c.id[x])die("neighbours differ about a piece");}}
        for(int x=3;x<31;x++)if(bits(x)>1){int y=c.id[x];const Piece&p=P[y];if(p.size!=bits(x))die("piece size");int s[4],k=0;for(int z=0;z<5;z++)if(x>>z&1)s[k++]=c.v[z];sort(s,s+k);for(int z=0;z<k;z++)if(s[z]!=p.s[z])die("piece sites");cn[y]++;if(writes(c.w,x)){if(wr[y]>=0)die("written twice");wr[y]=i;}if(seals(c.w,x)){if(se[y]>=0)die("sealed twice");se[y]=i;}}}
    if(first!=1||last!=1)die("one first cell and one last");size_t z2=0,z3=0,n=0;for(size_t y=0;y<P.size();y++)if(P[y].size){n++;if(cn[y]!=P[y].cells)die("cells of a piece");if(wr[y]!=P[y].wr||se[y]!=P[y].se||wr[y]<0||se[y]<0)die("writer or sealer");{const Piece&q=P[P[y].twin];if(q.before!=int(y)||q.size!=P[y].size||!equal(q.s,q.s+q.size,P[y].s))die("twins");int a=0,b=0;for(int z=bucket[P[y].h&(bucket.size()-1)];z>=0;z=P[z].next)a+=P[z].h==P[y].h&&P[z].size==P[y].size&&equal(P[z].s,P[z].s+P[z].size,P[y].s);for(int z=P[y].twin;;z=P[z].twin){b++;if(z==int(y))break;}if(a!=b)die("ring of twins");}z2+=P[y].size==2&&cn[y]==4;z3+=P[y].size==3&&cn[y]==3;if(P[y].size==4&&cn[y]!=2)die("wall with two cells");if(twice(y))die("open twice");}
    if(n!=live||z2!=ripe2.size()||z3!=ripe3.size())die("lists");size_t z=0;for(auto&x:d){if(deg[x.first]!=x.second||at(C[home[x.first]],x.first)<0)die("site count");z+=x.second==5;}if(z!=ripe.size()||int(d.size())!=N0)die("sites");
    // each piece is in one part: its cells hang together through walls that have it
    vector<int> seen(C.size(),-1);for(size_t y=0;y<P.size();y++)if(P[y].size&&P[y].size<4){vector<int> q{P[y].wr};seen[q[0]]=y;for(size_t h=0;h<q.size();h++){const Cell&c=C[q[h]];int m=0;for(int z=0;z<5;z++)for(int i=0;i<P[y].size;i++)if(c.v[z]==P[y].s[i])m|=1<<z;for(int j=0;j<5;j++)if(!(m>>j&1)&&seen[c.n[j]]!=int(y)){seen[c.n[j]]=y;q.push_back(c.n[j]);}}if(int(q.size())!=P[y].cells)die("a piece in two parts");}
    if(held.on){Hold h=held;tally();if(h.n0!=held.n0||h.m0!=held.m0||h.c0!=held.c0)die("space at time 0");}
    size_t sites=N0;if(n!=5*sites+5*C.size()-10)die("number of pieces");}// links, triangles and walls: 6 sites + 5 cells - 10, less the sites
// ---- readings
vector<int> by_time(){vector<int> o(C.size());for(size_t i=0;i<o.size();i++)o[i]=i;sort(o.begin(),o.end(),[](int a,int b){return C[a].t<C[b].t;});return o;}
void dump(){for(int i:by_time())printf("%d %d %d %d %d ",C[i].v[0],C[i].v[1],C[i].v[2],C[i].v[3],C[i].v[4]);printf("\n");}
struct Life{double rounds,mean,when;int most;};
Life life(){// how long the world lasts, in rounds: (sum of space over time) squared over (sum of its square). The mean size of space, felt by a wall. The largest space, and when
    vector<int> o=by_time();double all=0,sq=0;long S=0;Life l{0,0,0,0};for(size_t i=0;i+1<o.size();i++){S+=2*bits(C[o[i]].w)-5;double d=C[o[i+1]].t-C[o[i]].t;all+=S*d;sq+=double(S)*S*d;if(S>l.most){l.most=S;l.when=.5*(C[o[i]].t+C[o[i+1]].t);}}l.rounds=all*all/sq;l.mean=sq/all;return l;}
double middle(int src){// mean number of steps between two cells of the world, through walls
    int n=C.size();double m=0;vector<int> d(n),q;for(int s=0;s<src;s++){fill(d.begin(),d.end(),-1);q.assign(1,R(n));d[q[0]]=0;double tot=0;for(size_t i=0;i<q.size();i++){tot+=d[q[i]];for(int w:C[q[i]].n)if(d[w]<0){d[w]=d[q[i]]+1;q.push_back(w);}}m+=tot/n/src;}return m;}
void space_at(double now){vector<pair<int,int>> w;for(size_t i=0;i<C.size();i++)if(C[i].t<=now)for(int j=0;j<5;j++)if((C[i].w>>j&1)&&C[C[i].n[j]].t>now)w.push_back({int(i),j});printf("%zu",w.size());for(auto&x:w)for(int q=0;q<5;q++)if(q!=x.second)printf(" %d",C[x.first].v[q]);printf("\n");}// every open wall, by its four sites
int main(int argc,char**argv){map<string,double> a={{"target",1000},{"ka",0},{"kc",1},{"eps",.0005},{"warm",200},{"sweeps",200},{"every",20},{"seed",1},{"exact",0},{"dump",0},{"crowd",0},{"hold",0},{"chain",0},{"cells",0},{"sites",0},{"past",0},{"ever",0},{"grow",1500},{"timing",.3},{"fresh",.1},{"src",3},{"quiet",0}};
    for(int i=1;i<argc;i++){string s=argv[i];size_t e=s.find('=');if(!a.count(s.substr(0,e)))return fprintf(stderr,"unknown %s\n",argv[i]),1;a[s.substr(0,e)]=atof(s.c_str()+e+1);}
    target=a["target"];ka=a["ka"];kc=a["kc"];eps=a["eps"];ever=a["ever"];timing=a["timing"];fresh=a["fresh"];rng.seed(uint64_t(a["seed"])*7919+13);tables();start();audit();
    if(a["exact"]>0){if(a["cells"]>0){double z=0;for(auto&x:C)z+=x.t;z/=C.size();for(auto&x:C)x.t-=z+.01;held.on=true;held.n=a["cells"];held.m=a["sites"];held.c=a["past"];held.al=.1;held.be=.5;held.ga=.3;tally();}map<array<long,4>,long> at0;
        map<pair<int,int>,long> h;for(long i=0;i<long(a["exact"]);i++){step();if(C.size()>4000)return fprintf(stderr,"cap\n"),1;if(i%8==0){if(held.on)at0[{held.n0,held.m0,held.c0,long(C.size())}]++;else h[{N0,int(C.size())}]++;}if(i%100003==0)audit();if(a["dump"]&&i%long(a["dump"])==0)dump();}audit();for(auto&x:at0)printf("%ld %ld %ld %ld %ld\n",x.first[0],x.first[1],x.first[2],x.first[3],x.second);if(!a["dump"])for(auto&x:h)printf("%d %d %ld\n",x.first.first,x.first.second,x.second);fprintf(stderr,"done %ld %ld %ld %ld %ld flips %ld stopped %ld %ld of %ld\n",done[1],done[2],done[3],done[4],done[5],flips,stopped[0],stopped[1],tried);return 0;}
    // Space held: "cells" and "sites" at time 0, with "past" cells before it and as many after. It grows from the smallest world over "grow" sweeps, and is held for "hold" sweeps more. With crowd above 0 busy sites are made less likely until sweep 0, which drives space much too far across. That is the far start. Then this is switched off for good.
    // Linear prices follow the counts, quickly for the first 1,000 sweeps and then very slowly. They steer the counts, and not which space goes with them. Only spaces with exactly the counts asked for are read, and printed to stdout.
    if(a["cells"]>0){int n=a["cells"],m=a["sites"],c=a["past"];long grow=a["grow"],hold=a["hold"],sweeps=a["sweeps"],every=a["every"];double most=a["crowd"];double z=0;for(auto&x:C)z+=x.t;z/=C.size();for(auto&x:C)x.t-=z+.01;tally();held.on=true;held.al=.3/(n*.1);held.be=.5;long unit=2*c,missed=0;eps=.5/pow(.03*2*c,2);
        for(long s=-grow-hold;s<sweeps;s++){double g=s<-hold?min(1.,(s+grow+hold+1.)/(.7*grow)):1;held.n=max(5.,n*g);held.m=max(5.,m*g);held.c=max(3.,c*g);target=max(6.,2*c*g);held.ga=.5/pow(max(3.,.03*held.c),2);crowd=s<0?most:0;if(s==0){double k=kc;kc=k;}
            double x=0,y=0,w=0;for(long i=0;i<unit;i++){step();x+=held.n0-held.n;y+=held.m0-held.m;w+=double(C.size())-target;}x/=unit;y/=unit;w/=unit;double q=s<1000?.05:.004;held.mu-=q*2*held.al*x;held.nu-=q*2*held.be*y;kc+=max(-.02,min(.02,(s<1000?.2:.02)*2*eps*w));if(s%2000==0)audit();
            if(s>=-hold&&(s<0?-s%max(1l,hold/5)==0:s%every==0)){for(long i=0;(held.n0!=n||held.m0!=m)&&i<20*unit;i++)step();if(held.n0!=n||held.m0!=m){missed+=s>=0;continue;}int b=0;for(int v=0;v<names;v++)b=max(b,deg[v]);fprintf(stderr,"%ld %zu %d %ld %.4f %.4f %.4f %.5f\n",s,C.size(),N0,held.c0,kc,held.mu,held.nu,b/double(C.size()));space_at(0);fflush(stdout);}}
        audit();fprintf(stderr,"finished %ld %ld %ld %ld %ld flips %ld stopped %ld %ld of %ld missed %ld\n",done[1],done[2],done[3],done[4],done[5],flips,stopped[0],stopped[1],tried,missed);return missed*every*2>sweeps?5:0;}
    // Whole worlds, with nothing held but the number of cells. A sweep is one try for each cell of the target. The price of a cell follows until "warm" and is then left alone.
    // The long start: "chain" small worlds, each after 600 sweeps more of the one before, written one after another. The far start: busy sites are made less likely by exp(-crowd * sum over sites of the square of how many cells touch it) for "hold" sweeps.
    // Readings go to stderr, one line each: sweep, cells, sites, price of a cell, rounds, mean space, largest space, share of cells at the busiest site, middle distance. The largest space itself goes to stdout.
    int warm=a["warm"],sweeps=a["sweeps"],every=a["every"],hold=a["hold"];double most=a["crowd"];
    if(a["chain"]>1){int all=target,parts=a["chain"],an=0;double loose=eps;target=all/parts;eps=max(eps,2./target);vector<Cell> A;for(int p=0;p<parts;p++){for(int s=0;s<(p?600:2000);s++){double sum=0;for(int i=0;i<target;i++){step();sum+=C.size();}if(p==0)kc+=max(-.02,min(.02,.3*eps*(sum/target-target)));}if(!p){A=C;an=names;}else{vector<Cell> keep=C;int kn=names;join(A,an);C=keep;names=kn;}}
        C=A;names=an;freeV.clear();rebuild();target=all;eps=loose;audit();Life l=life();fprintf(stderr,"start %.2f rounds, %zu cells\n",l.rounds,C.size());}
    bool full=false;for(int s=1-hold;s<=warm+sweeps;s++){crowd=s<=0?most:0;double sum=0;for(int i=0;i<target;i++){step();sum+=C.size();}double mean=sum/target;full|=mean>.9*target||s>warm/10;if(s<=warm&&full)kc+=max(-.02,min(.02,.3*eps*(mean-target)));if(s%50==0){double z=0;for(auto&c:C)z+=c.t;z/=C.size();for(auto&c:C)c.t-=z;}if(s%5000==0)audit();
        if(s==0||(s>0&&s%every==0)){Life l=life();int b=0;for(int v=0;v<names;v++)b=max(b,deg[v]);fprintf(stderr,"%d %zu %d %.4f %.4f %.2f %d %.5f %.4f\n",s,C.size(),N0,kc,l.rounds,l.mean,l.most,b/double(C.size()),middle(a["src"]));if(!a["quiet"])space_at(l.when);}}
    audit();fprintf(stderr,"finished %ld %ld %ld %ld %ld flips %ld stopped %ld %ld of %ld\n",done[1],done[2],done[3],done[4],done[5],flips,stopped[0],stopped[1],tried);}

