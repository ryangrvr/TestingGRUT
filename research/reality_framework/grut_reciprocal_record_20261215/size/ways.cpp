// Spaces, each as often as there are ways to build it one cell at a time, held to the counts asked for.
// A space is a closed three-dimensional space of n cells and m sites. A cell of the world, five sites linked to each other, changes it in one small place: it reads 1 to 4 of its cells and writes the other 4 to 1.
// A past of a space is everything written before it: one first cell, and then cells that each read what an earlier one wrote. Only who reads what counts, and not the order of writing.
//   past=0   no pasts: every space counts once. This is a typical space.
//   past=C   a space counts once for each of its pasts, of between "least" and C cells. A past weighs exp(ka sites sealed - kc cells), and heights learned on the way make all lengths come up about equally often.
// A link, triangle or wall that a past has sealed is never written in it again.
// This is the sampler of ../ways made faster. It weighs the same pasts. It keeps a list of the cells of the past that can be taken back, and picks from that list instead of looking for one in a random place.
//   push, floor   by how much a length is made less likely each time it comes up, at first and at last. wide: the spacing of the heights
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <map>
#include <vector>
#include <string>
#include <random>
#include <algorithm>
#include <array>
using namespace std;
struct Dice{uint64_t s[4];static uint64_t l(uint64_t x,int k){return (x<<k)|(x>>(64-k));}void seed(uint64_t z){for(auto&x:s){z+=0x9E3779B97F4A7C15ull;uint64_t y=z;y=(y^(y>>30))*0xBF58476D1CE4E5B9ull;y=(y^(y>>27))*0x94D049BB133111EBull;x=y^(y>>31);}}
    uint64_t operator()(){uint64_t o=l(s[0]+s[3],23)+s[0],t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=l(s[3],45);return o;}};// xoshiro256++
struct Keys{vector<uint64_t> t;uint64_t mask;size_t used=0;Keys():t(1024,0),mask(1023){}// a set of keys other than 0
    static uint64_t h(uint64_t z){z*=0x9E3779B97F4A7C15ull;return z^(z>>29);}
    bool count(uint64_t k)const{for(uint64_t i=h(k)&mask;t[i];i=(i+1)&mask)if(t[i]==k)return true;return false;}
    void insert(uint64_t k){if(4*(used+1)>t.size()){vector<uint64_t> o(4*t.size(),0);o.swap(t);mask=t.size()-1;used=0;for(auto x:o)if(x)insert(x);}uint64_t i=h(k)&mask;for(;t[i];i=(i+1)&mask)if(t[i]==k)return;t[i]=k;used++;}
    bool erase(uint64_t k){uint64_t i=h(k)&mask;for(;t[i]!=k;i=(i+1)&mask)if(!t[i])return false;for(uint64_t j=i;;){j=(j+1)&mask;if(!t[j])break;if(((j-h(t[j]))&mask)>=((j-i)&mask)){t[i]=t[j];i=j;}}t[i]=0;used--;return true;}
    size_t size()const{return used;}void clear(){fill(t.begin(),t.end(),0);used=0;}};
struct Cell{int v[4],n[4],w;};// w: which cell of the past wrote it
static vector<Cell> C;static vector<int> S,at,home,deg,spare;static vector<vector<unsigned short>> L;static Keys F;static Dice rng;

// ---- the past. A site keeps one name, a random number, from the moment it is written, also when it has been sealed and its place in the list of open sites is used again
struct Rec{uint64_t s[5];int prev[5],wrote,open,at,one;};// one cell of the past. prev: who wrote the piece opposite each site, or -1 if this cell writes it. open: how many of the pieces it wrote are still open. If all are, it can be taken back: at is its place in the list of such cells, and one is one of its pieces
static vector<Rec> P;static vector<int> tops;static void tip(int w){P[w].at=tops.size();tops.push_back(w);}static void untip(int w){int a=P[w].at,l=tops.back();tops[a]=l;P[l].at=a;tops.pop_back();P[w].at=-1;}
static vector<int> free_;static vector<uint64_t> name;static Keys sealed;static int cells=1,shut=0;// shut: sites sealed so far
static uint64_t mix(uint64_t z){z=(z^(z>>30))*0xBF58476D1CE4E5B9ull;z=(z^(z>>27))*0x94D049BB133111EBull;return z^(z>>31);}
static int R(int n){return int((__uint128_t(rng())*n)>>64);}static double U(){return (rng()>>11)*0x1p-53;}
static uint64_t key(int a,int b,int c){if(a>b)swap(a,b);if(b>c)swap(b,c);if(a>b)swap(a,b);return (uint64_t(a)<<42)|(uint64_t(b)<<21)|uint64_t(c);}// never 0, because c is the largest
static void die(const char*w){fprintf(stderr,"broken: %s\n",w);exit(3);}
static int slot(const Cell&c,int v){for(int j=0;j<4;j++)if(c.v[j]==v)return j;return -1;}
static int back(int c,int from){for(int j=0;j<4;j++)if(C[c].n[j]==from)return j;die("back");return -1;}
static void link(int c,int s){const Cell&x=C[c];for(int i=0;i<4;i++){deg[x.v[i]]+=s;for(int j=0;j<i;j++){L[x.v[i]][x.v[j]]+=s;L[x.v[j]][x.v[i]]+=s;}}}// L: how many cells share a link
static int site(){int s;if(spare.empty()){s=deg.size();deg.push_back(0);home.push_back(-1);at.push_back(-1);for(auto&r:L)r.push_back(0);L.push_back(vector<unsigned short>(s+1,0));}else{s=spare.back();spare.pop_back();}at[s]=S.size();S.push_back(s);return s;}
static void unsite(int s){S[at[s]]=S.back();at[S.back()]=at[s];S.pop_back();spare.push_back(s);}
static void homes(int c){for(int j=0;j<4;j++)home[C[c].v[j]]=c;}
static void turn(int c,int from,int to){for(int j=0;j<4;j++)if(C[c].n[j]==from){C[c].n[j]=to;return;}die("turn");}// two cells share at most one wall
static void drop(int c){int l=C.size()-1;if(c!=l){C[c]=C[l];for(int j=0;j<4;j++){turn(C[c].n[j],l,c);if(home[C[c].v[j]]==l)home[C[c].v[j]]=c;}if(P.size()&&P[C[c].w].one==l)P[C[c].w].one=c;}C.pop_back();}
static double eps=.01,del=.1,mu=0,nu=0,ka=0,kc=0;static int T3=0,T0=0,most=1<<30,least=0,cap=1<<30;static bool past=true;
static double cost(int n,int m){return mu*n+nu*m+(T3?eps*(n-T3)*(double)(n-T3)+del*(m-T0)*(double)(m-T0):0);}
static long done[4];
static void tune(double g,double n,double m){mu=max(-12.,min(12.,mu+g*eps*(n-T3)));nu=max(-12.,min(12.,nu+g*del*(m-T0)));}
struct Change{int k,s[5],w[5],to[5];bool write;uint64_t fresh;};// a cell of the world: the first k of its sites are opposite the pieces of space that go. s: -1 for a site that is not open. w: who wrote those pieces. to: who wrote the pieces that come
static uint64_t piece(const Change&x,int a,int b){uint64_t z=0x1234567ull*(b-a);for(int j=a;j<b;j++)z+=mix(name[x.s[j]]);return mix(z)|1;}// the link, triangle or wall made of sites a to b-1 of the change
static vector<double> H;static double wide=100;// a height for every length of the past, learned while settling so that every length between the least and the most comes up about equally often
static double rush=0;static double tension(int c){if(H.empty())return (kc-rush)*c;double y=max(0.,(c-least)/wide);int i=int(y);y-=i;return kc*c+H[i]*(1-y)+H[i+1]*y;}
static double push=1e-6,small=1e-7;static int end_=0,ends=0;
static void learn(){double y=max(0.,(cells-least)/wide);int i=int(y);y-=i;H[i]+=push*(1-y);H[i+1]+=push*y;
    if(end_<=0&&cells>=cap-wide)end_=1;else if(end_>=0&&cells<=least+wide)end_=-1;else return;
    ends++;push=max(small,push/2);}
// A try either writes a cell somewhere, or picks one of the cells that can be taken back and takes it back. Both ways of a change must come up equally often for their weights:
// a cell is written with a chance of 1/4 for its kind and then 1 in n for a cell of space, 1 in m for a site, or 2 in 4n and 3 in 6n for a wall and a link, and taken back with a chance of 1 in the number of cells that can be.
static double ratio(int k,int dn,int dm,bool write){// the weight of the change, times what the counts give, but for the number of cells that can be taken back
    int n=C.size(),m=S.size();double r=cost(n,m)-cost(n+dn,m+dm);if(!past)return exp(r)*(k==1?double(n)/(m+1):k==4?double(m)/(n-3):double(n)/(n+dn));
    if(write)return cells>=cap?0:exp(r+tension(cells)-tension(cells+1)+(k==4?ka:0))*4*(k==1?n:k==4?m:2*n);
    return H.size()&&cells<=least?0:exp(r+tension(cells)-tension(cells-1)-(k==1?ka:0))/4/(k==4?n-3:k==1?m+1:2*(n+dn));}// the counts of the smaller past
static double chance_=0,luck=0;
static bool worth(double r,bool write){// a first look, before the place is looked at. A write covers at most four of the cells that could be taken back
    chance_=r;luck=U();return luck<(!past?r:write?r/max(1,int(tops.size())-3):r*tops.size());}
static bool may(const Change&x){// may the past take part
    if(!x.write)return true;// what a cell sealed was new when it was sealed, and nothing has written it since
    int t=tops.size()+1;for(int j=0;j<x.k;j++){bool seen=false;for(int i=0;i<j;i++)seen|=x.w[i]==x.w[j];if(!seen&&P[x.w[j]].at>=0)t--;}
    if(luck*t>=chance_)return false;
    return x.k==1||!sealed.count(piece(x,0,x.k));}// the sites opposite the pieces that go become linked by the cell, as a link, a triangle or a wall, and that must be new
static void carry(Change&x){
    if(x.write){int id;if(free_.empty()){id=P.size();P.push_back(Rec());}else{id=free_.back();free_.pop_back();}
        Rec&q=P[id];q.wrote=q.open=5-x.k;tip(id);if(x.k==1)x.fresh=rng();
        for(int j=0;j<5;j++){q.s[j]=x.s[j]<0?x.fresh:name[x.s[j]];q.prev[j]=j<x.k?x.w[j]:-1;if(j>=x.k)x.to[j]=id;}
        for(int j=0;j<x.k;j++){Rec&o=P[x.w[j]];if(o.at>=0)untip(x.w[j]);o.open--;}
        if(x.k<4)sealed.insert(piece(x,x.k,5));// what the pieces that go have in common is sealed: a wall, a triangle, a link, or for k=4 a site, whose name never comes back
        cells++;shut+=x.k==4;return;}
    int id=x.w[0];untip(id);Rec&q=P[id];uint64_t rest=0;for(int j=0;j<5;j++)rest^=q.s[j];
    for(int j=0;j<5;j++)if(x.s[j]>=0)rest^=name[x.s[j]];
    if(x.k==1)x.fresh=rest;// the site that opens again
    for(int j=x.k;j<5;j++){int f=-1;for(int l=0;l<5;l++)if(q.s[l]==name[x.s[j]])f=l;if(f<0||q.prev[f]<0)die("past");x.to[j]=q.prev[f];}
    for(int j=x.k;j<5;j++){Rec&o=P[x.to[j]];o.open++;if(x.to[j]&&o.open==o.wrote)tip(x.to[j]);}
    if(x.k>1&&!sealed.erase(piece(x,0,x.k)))die("sealed");
    free_.push_back(id);cells--;shut-=x.k==1;}
static bool go(Change&x,bool write){x.write=write;if(past){if(!may(x))return false;carry(x);}return true;}
static void wear(int c,const Change&x,int j){C[c].w=past?x.to[j]:0;if(past)P[x.to[j]].one=c;}
static void gone(Change&x,int j,int c){x.w[j]=C[c].w;}
static void in(int c,bool write){// a new site inside a cell: one cell becomes four
    int n=C.size(),m=S.size();if(m>=most)return;Cell o=C[c];Change x;x.k=1;x.s[0]=-1;for(int q=0;q<4;q++)x.s[q+1]=o.v[q];gone(x,0,c);if(!go(x,write))return;
    int s=site(),id[4]={c,n,n+1,n+2};link(c,-1);C.resize(n+3);
    if(int(name.size())<=s)name.resize(s+1);
    name[s]=x.fresh;
    for(int j=0;j<4;j++){Cell y;for(int q=0;q<4;q++){y.v[q]=q==j?s:o.v[q];y.n[q]=q==j?o.n[j]:id[q];}C[id[j]]=y;wear(id[j],x,j+1);if(j)turn(o.n[j],c,id[j]);link(id[j],1);homes(id[j]);}
    for(int i=0;i<4;i++)for(int j=0;j<i;j++)F.insert(key(s,o.v[i],o.v[j]));
    done[0]++;}
static void out(int s,bool write){// a site that only four cells touch is taken out: four cells become one
    if(C.size()<=5||deg[s]!=4)return;
    int c=home[s],j=slot(C[c],s),id[4],f[4],v[4],t=-1;for(int q=0;q<4;q++)id[q]=q==j?c:C[c].n[q];const Cell&d=C[id[(j+1)%4]];for(int q=0;q<4;q++)if(slot(C[c],d.v[q])<0)t=d.v[q];
    for(int q=0;q<4;q++){v[q]=q==j?t:C[c].v[q];f[q]=C[id[q]].n[slot(C[id[q]],s)];}// id[q] is the cell around s without v[q], and f[q] lies beyond it
    Change x;x.k=4;x.s[4]=s;for(int q=0;q<4;q++){x.s[q]=v[q];gone(x,q,id[q]);}if(!go(x,write))return;
    for(int i=0;i<4;i++)for(int k=0;k<i;k++)F.erase(key(s,v[i],v[k]));
    for(int q=0;q<4;q++){link(id[q],-1);if(q!=j)turn(f[q],id[q],c);}
    for(int q=0;q<4;q++){C[c].v[q]=v[q];C[c].n[q]=f[q];}wear(c,x,4);link(c,1);homes(c);unsite(s);id[j]=-1;sort(id,id+4);for(int q=3;q>0;q--)drop(id[q]);
    done[1]++;}
static void two(int c,int j,bool write){// two cells become three around a new link
    int n=C.size();int d=C[c].n[j],a=C[c].v[j],b=C[d].v[back(d,c)];if(L[a][b])return;
    int t[3],p=0,fa[3],fb[3],id[3]={c,d,n};for(int q=0;q<4;q++)if(q!=j)t[p++]=C[c].v[q];for(int q=0;q<3;q++){fa[q]=C[c].n[slot(C[c],t[q])];fb[q]=C[d].n[slot(C[d],t[q])];}
    Change x;x.k=2;x.s[0]=a;x.s[1]=b;for(int q=0;q<3;q++)x.s[q+2]=t[q];gone(x,0,d);gone(x,1,c);if(!go(x,write))return;// c lacks b, d lacks a
    link(c,-1);link(d,-1);F.erase(key(t[0],t[1],t[2]));C.resize(n+1);
    for(int q=0;q<3;q++){turn(fa[q],c,-2-q);turn(fb[q],d,-2-q);}
    for(int q=0;q<3;q++){int y=(q+1)%3,z=(q+2)%3;C[id[q]]={{a,b,t[y],t[z]},{fb[q],fa[q],id[y],id[z]}};wear(id[q],x,q+2);turn(fa[q],-2-q,id[q]);turn(fb[q],-2-q,id[q]);link(id[q],1);homes(id[q]);F.insert(key(a,b,t[q]));}
    done[2]++;}
static const int A[6][4]={{0,1,2,3},{0,2,1,3},{0,3,1,2},{1,2,0,3},{1,3,0,2},{2,3,0,1}};
static void three(int c,int i,bool write){// a link that only three cells share is taken out: three cells become two
    int a=C[c].v[A[i][0]],b=C[c].v[A[i][1]],x=C[c].v[A[i][2]],y=C[c].v[A[i][3]];if(L[a][b]!=3)return;
    int d=C[c].n[A[i][2]],e=C[c].n[A[i][3]],z=-1;for(int q=0;q<4;q++){int u=C[d].v[q];if(u!=a&&u!=b&&u!=y)z=u;}if(F.count(key(x,y,z)))return;
    int id[3]={c,d,e},t[3]={z,x,y},fa[3],fb[3];for(int q=0;q<3;q++){fa[q]=C[id[q]].n[slot(C[id[q]],b)];fb[q]=C[id[q]].n[slot(C[id[q]],a)];}// cell id[q] lacks t[q]
    Change X;X.k=3;X.s[3]=a;X.s[4]=b;for(int q=0;q<3;q++){X.s[q]=t[q];gone(X,q,id[q]);}if(!go(X,write))return;
    for(int q=0;q<3;q++){link(id[q],-1);F.erase(key(a,b,t[q]));turn(fa[q],id[q],-2);turn(fb[q],id[q],-3);}F.insert(key(x,y,z));
    C[c]={{t[0],t[1],t[2],a},{fa[0],fa[1],fa[2],d}};C[d]={{t[0],t[1],t[2],b},{fb[0],fb[1],fb[2],c}};wear(c,X,4);wear(d,X,3);// c keeps a and lacks b
   
    for(int q=0;q<3;q++){turn(fa[q],-2,c);turn(fb[q],-3,d);}link(c,1);link(d,1);homes(c);homes(d);drop(e);
    done[3]++;}
static void step(){uint64_t z=rng()>>60;
    if(!past||z>>3)switch(z&3){// write a cell, or change a space that has no past
        case 0:if(worth(ratio(1,3,1,true),true))in(R(C.size()),true);return;
        case 1:if(worth(ratio(4,-3,-1,true),true))out(S[R(S.size())],true);return;
        case 2:if(worth(ratio(2,1,0,true),true))two(R(C.size()),R(4),true);return;
        default:if(worth(ratio(3,-1,0,true),true))three(R(C.size()),R(6),true);return;}
    if(tops.empty())return;int w=tops[R(tops.size())],c=P[w].one,k=P[w].wrote;const Cell&x=C[c];auto same=[&](int j){return C[x.n[j]].w==w;};// take one back
    if(k==1){if(worth(ratio(1,3,1,false),false))in(c,false);return;}
    long b=done[1]+done[2]+done[3];// what follows must succeed
    if(k==4){if(!worth(ratio(4,-3,-1,false),false))return;for(int j=0;j<4;j++)if(deg[x.v[j]]==4&&same((j+1)%4)&&same((j+2)%4)&&same((j+3)%4)){out(x.v[j],false);break;}}
    if(k==2){if(!worth(ratio(2,1,0,false),false))return;for(int j=0;j<4;j++)if(same(j)){two(c,j,false);break;}}
    if(k==3){if(!worth(ratio(3,-1,0,false),false))return;for(int i=0;i<6;i++)if(L[x.v[A[i][0]]][x.v[A[i][1]]]==3&&same(A[i][2])&&same(A[i][3])){three(c,i,false);break;}}
    if(done[1]+done[2]+done[3]==b)die("take back");}
static void audit(){map<uint64_t,int> f;long l=0;vector<int> g(deg.size(),0);for(size_t c=0;c<C.size();c++)for(int j=0;j<4;j++){g[C[c].v[j]]++;const Cell&d=C[C[c].n[j]];int k=back(C[c].n[j],int(c));(void)k;int sh=0;for(int q=0;q<4;q++)if(q!=j&&slot(d,C[c].v[q])>=0)sh++;if(sh!=3)die("neighbour");f[key(C[c].v[(j+1)%4],C[c].v[(j+2)%4],C[c].v[(j+3)%4])]++;}
    for(auto&x:f)if(x.second!=2||!F.count(x.first))die("wall count");if(f.size()!=F.size()||f.size()!=2*C.size())die("walls");if(g!=deg)die("degree");for(size_t a=0;a<L.size();a++)for(size_t b=0;b<a;b++)l+=L[a][b]>0;if(long(S.size())-l+long(f.size())-long(C.size())!=0)die("Euler");for(int s:S)if(slot(C[home[s]],s)<0)die("home");}
static void load(const vector<Cell>&cells){map<int,int> name;C=cells;for(auto&c:C)for(int j=0;j<4;j++)name[c.v[j]]=0;int m=0;for(auto&x:name)x.second=m++;for(auto&c:C)for(int j=0;j<4;j++)c.v[j]=name[c.v[j]];deg.assign(m,0);home.assign(m,-1);at.resize(m);S.resize(m);L.assign(m,vector<unsigned short>(m,0));F.clear();for(int i=0;i<m;i++)S[i]=at[i]=i;map<uint64_t,pair<int,int>> f;for(size_t c=0;c<C.size();c++){link(c,1);homes(c);for(int j=0;j<4;j++){uint64_t k=key(C[c].v[(j+1)%4],C[c].v[(j+2)%4],C[c].v[(j+3)%4]);F.insert(k);auto it=f.find(k);if(it==f.end())f[k]={int(c),j};else{C[c].n[j]=it->second.first;C[it->second.first].n[it->second.second]=c;}}}}
static void show(){printf("%zu",C.size());for(auto&c:C)printf(" %d %d %d %d",c.v[0],c.v[1],c.v[2],c.v[3]);printf("\n");}
static uint64_t look(){// what a space looks like, whatever its sites are called: for each site its cells and those of each of its links
    uint64_t z=0;for(int s:S){uint64_t y=0;for(int t:S)if(L[s][t])y+=mix(1000003ull*L[s][t]+deg[t]);z+=mix(y*31+deg[s]);}return z>>12;}
static void check(){if(!past)return;vector<int> w(P.size(),0);for(auto&c:C)w[c.w]++;if(long(P.size()-free_.size())!=cells)die("cells of the past");for(size_t r=0;r<w.size();r++){if(w[r]>P[r].wrote)die("written pieces");}
    vector<char> gone(P.size(),0);for(int f:free_)gone[f]=1;size_t t=0;for(size_t r=1;r<P.size();r++)if(!gone[r]){if(P[r].open!=w[r]||(P[r].at>=0)!=(w[r]==P[r].wrote))die("list");if(P[r].at>=0){t++;if(tops[P[r].at]!=int(r)||C[P[r].one].w!=int(r))die("place");}}if(t!=tops.size())die("tops");}
int main(int argc,char**argv){
    map<string,double> a={{"cells",0},{"sites",0},{"past",0},{"once",1},{"ka",0},{"kc",1.4},{"mu",0},{"nu",0},{"warm",1000},{"ramp",.2},{"over",1},{"every",100},{"readings",100},{"seed",1},{"exact",0},{"cap",1e9},{"most",1e9},{"eps",.03},{"del",.3},{"least",0},{"push",1e-6},{"floor",1e-7},{"wide",100}};
    for(int i=1;i<argc;i++){string s=argv[i];size_t e=s.find('=');if(!a.count(s.substr(0,e)))return fprintf(stderr,"unknown %s\n",argv[i]),1;a[s.substr(0,e)]=atof(s.c_str()+e+1);}
    rng.seed(uint64_t(a["seed"])*7919+13);if(!a["once"])return fprintf(stderr,"writing once cannot be switched off here\n"),1;ka=a["ka"];kc=a["kc"];mu=a["mu"];nu=a["nu"];most=a["most"];cap=a["cap"];eps=a["eps"];push=a["push"];if(a["past"]>0)rush=.03;small=a["floor"];wide=a["wide"];del=a["del"];past=a["past"]>0||a["exact"]>0;
    vector<Cell> s(5);for(int i=0;i<5;i++){int p=0;for(int j=0;j<5;j++)if(j!=i)s[i].v[p++]=j;s[i].w=0;}load(s);audit();
    name.resize(5);for(auto&x:name)x=rng();Rec f;f.wrote=f.open=5;f.at=-1;f.one=0;for(int j=0;j<5;j++)f.s[j]=name[j],f.prev[j]=-1;P.push_back(f);// the first cell writes all it has
    if(a["exact"]>0){map<array<long,4>,long> h;for(long i=0;i<long(a["exact"]);i++){step();if(i%4==0)h[{long(S.size()),long(C.size()),long(look()),cells}]++;if(i%100003==0){audit();check();}}
        for(auto&x:h)printf("%ld %ld %ld %ld %ld\n",x.first[0],x.first[1],x.first[2],x.first[3],x.second);return 0;}
    // Start from the first cell. The counts wanted grow over the first part of the settling, and space is first made larger than wanted by a factor "over". Until the past first reaches the least length asked for, its cells are a little cheaper. After that it may have any length from the least to
    // the most asked for. Each length is made less likely the more it has come up. The step is halved whenever the past has gone from one end of the range to the other, down to a least step that is kept for good. So the past keeps shrinking almost to its shortest and growing again,
    // and its deep part is written anew each time. The heights only steer how long the past is, and not which space goes with a past of a given length. The prices of space go on following the counts too, very slowly. They only steer the counts, and only spaces with exactly the counts asked for are read. A sweep is one try for each cell of space wanted
    int n=a["cells"],m=a["sites"];long warm=a["warm"],ramp=long(warm*a["ramp"]);if(past)cap=a["past"];
    for(long w=0;w<warm;w++){double x=0,y=0,g=min(1.,(w+1.)/ramp),o=w<ramp?1+(a["over"]-1)*min(1.,4*(1-g)):1;T3=max(5,int(n*g*o));T0=max(5,int(m*g*o));
        if(past&&w>=ramp&&H.empty()&&int(C.size())<=n*1.05&&cells>a["least"]){least=a["least"];H.assign(int((cap-least)/wide)+3,0.);fprintf(stderr,"began %ld\n",w);}
        for(int i=0;i<T3;i++){step();x+=C.size();y+=S.size();if(H.size())learn();}
        tune(w<ramp?.2:.02,x/T3,y/T3);}
    if(past&&H.empty())return fprintf(stderr,"the past never reached its least length\n"),5;
    ends=0;
    audit();check();
    for(int r=0;r<int(a["readings"]);r++){for(int s=0;s<int(a["every"])||int(C.size())!=T3||int(S.size())!=T0;s++){double x=0,y=0;for(int i=0;i<T3;i++){step();if(past)learn();x+=C.size();y+=S.size();if(s>=int(a["every"])&&int(C.size())==T3&&int(S.size())==T0)break;}tune(.002,x/T3,y/T3);}
        show();fprintf(stderr,"%d %d\n",cells,shut);}// only spaces with exactly the counts asked for are kept. Next to each: cells of its past, and sites sealed in it
    audit();check();fprintf(stderr,"ends reached while reading %d step %.1e\nprices %.4f %.4f slope at the longest pasts %.4f moves %ld %ld %ld %ld\n",ends,push,mu,nu,past?kc+(H[H.size()-3]-H[H.size()*3/4])/(wide*(H.size()-3-H.size()*3/4)):0.,done[0],done[1],done[2],done[3]);
    fprintf(stderr,"heights");for(size_t i=0;i+2<H.size();i++)fprintf(stderr," %.2f",H[i]-H[0]);fprintf(stderr,"\n");}
