// Spaces whose cells hold things. The law of LOOSE_END.md, for cells: a tie between two cells that share a wall can be made or undone if one of the two has no other tie. Ties never close a loop.
// K kinds of tie, each by itself. Every space together with its ties counts once, so a space counts as often as its cells can be tied without loops, to the power K. trees=1: all cells hang together, for comparison.
// When a few cells are rewritten, the ties at their walls are drawn anew among all ways that close no loop, given how the cells around hang together. That leaves every case equally often.
// places=Q: and Q kinds of tie between places that share a link, by the same law
// fixed=1: the number of sites stays as it is, and only the last three moves are used
// trace=T: while settling, the space is also written to the error output every T sweeps, on a line that starts with w
// ties=R: first the ties alone are drawn, for R sweeps, on the space as it was read. For going on from a saved space. Lines that start with t say how many there are, for each kind, and the share of the largest tree
// Moves: put a site into a cell and take it out again; swap two cells for three around a new link, and back; turn a link that four cells share.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <map>
#include <vector>
#include <array>
#include <unordered_map>
#include <string>
#include <random>
#include <algorithm>
#include <unordered_set>
using namespace std;
struct Cell{int v[4],n[4];};
static vector<Cell> C;static vector<int> S,at,home,deg,spare;static vector<vector<unsigned short>> L;static unordered_set<uint64_t> F;static mt19937_64 rng;
static int R(int n){return int((__uint128_t(rng())*n)>>64);}static double U(){return (rng()>>11)*0x1p-53;}
static uint64_t key(int a,int b,int c){if(a>b)swap(a,b);if(b>c)swap(b,c);if(a>b)swap(a,b);return (uint64_t(a)<<42)|(uint64_t(b)<<21)|uint64_t(c);}
static void die(const char*w){fprintf(stderr,"broken: %s\n",w);exit(3);}
static int slotn(int c,int d){for(int j=0;j<4;j++)if(C[c].n[j]==d)return j;fprintf(stderr,"broken: not a neighbour\n");exit(3);}
static int slot(const Cell&c,int v){for(int j=0;j<4;j++)if(c.v[j]==v)return j;return -1;}
static int back(int c,int from){for(int j=0;j<4;j++)if(C[c].n[j]==from)return j;die("back");return -1;}
static void link(int c,int s){const Cell&x=C[c];for(int i=0;i<4;i++){deg[x.v[i]]+=s;for(int j=0;j<i;j++){L[x.v[i]][x.v[j]]+=s;L[x.v[j]][x.v[i]]+=s;}}}// L: how many cells share a link
static int site(){int s;if(spare.empty()){s=deg.size();deg.push_back(0);home.push_back(-1);at.push_back(-1);for(auto&r:L)r.push_back(0);L.push_back(vector<unsigned short>(s+1,0));}else{s=spare.back();spare.pop_back();}at[s]=S.size();S.push_back(s);return s;}
static void unsite(int s){S[at[s]]=S.back();at[S.back()]=at[s];S.pop_back();spare.push_back(s);}
static void homes(int c){for(int j=0;j<4;j++)home[C[c].v[j]]=c;}
static void turn(int c,int from,int to){for(int j=0;j<4;j++)if(C[c].n[j]==from){C[c].n[j]=to;return;}die("turn");}// two cells share at most one wall
static void move(int from,int to);static void drop(int c){int l=C.size()-1;if(c!=l){C[c]=C[l];for(int j=0;j<4;j++){turn(C[c].n[j],l,c);if(home[C[c].v[j]]==l)home[C[c].v[j]]=c;}move(l,c);}C.pop_back();}
static double eps=.01,del=.1,mu=0,nu=0;static int T3=0,T0=0,most=1<<30;
static double cost(int n,int m){return mu*n+nu*m+(T3?eps*(n-T3)*(double)(n-T3)+del*(m-T0)*(double)(m-T0):0);}
static bool take(double r){return r>=1||U()<r;}
static long done[6];
static int K=0,trees=0;static vector<vector<unsigned char>> Ti;static vector<vector<signed char>> up;// for each kind: which walls of a cell carry a tie, and the wall towards the root of its tree (-1 at the root)
static void room(){for(int k=0;k<K;k++){Ti[k].resize(C.size(),0);up[k].resize(C.size(),-1);}}
// Shapes that are rewritten: inner cells, and which inner cell each wall touches. Walls: first the outer ones, then the inner ones
struct Shape{int in,out;vector<pair<int,int>> e;unordered_map<int,vector<unsigned short>> way;void make(int i,int o,vector<int> at){in=i;out=o;for(int q=0;q<o;q++)e.push_back({at[q],-1});for(int a=0;a<i;a++)for(int b=a+1;b<i;b++)e.push_back({a,b});}void make(int i,int o,vector<int> at,vector<pair<int,int>> inner){in=i;out=o;for(int q=0;q<o;q++)e.push_back({at[q],-1});for(auto&x:inner)e.push_back(x);}
    const vector<unsigned short>&ways(const int*block){int code=0;for(int q=0;q<out;q++)code|=block[q]<<(3*q);auto it=way.find(code);if(it!=way.end())return it->second;auto&w=way[code];int B=0;for(int q=0;q<out;q++)B=max(B,block[q]+1);int M=e.size();for(int m=0;m<1<<M;m++){int f[16];for(int i=0;i<in+B;i++)f[i]=i;auto r=[&](int x){while(f[x]!=x)x=f[x];return x;};bool ok=true;int n=in+B;for(int j=0;j<M&&ok;j++)if(m>>j&1){int a=r(e[j].first),b=r(e[j].second<0?in+block[j]:e[j].second);if(a==b)ok=false;else{f[a]=b;n--;}}if(ok&&(!trees||n==1))w.push_back(m);}return w;}};
static double most_of(Shape&a,Shape&b){int m=a.out;vector<int> p(8,0);double r=0;while(true){r=max(r,double(b.ways(p.data()).size())/a.ways(p.data()).size());int i=m-1;for(;i>0;i--){int t=0;for(int j=0;j<i;j++)t=max(t,p[j]);if(p[i]<=t){p[i]++;for(int j=i+1;j<m;j++)p[j]=0;break;}}if(i==0)return r;}}// over all ways the cells around can hang together
static Shape One,Four,Two,Three,Ring;static void shapes(){Ring.make(4,8,{0,1,2,3,0,1,2,3},{{0,1},{1,2},{2,3},{0,3}});One.make(1,4,{0,0,0,0});Four.make(4,4,{0,1,2,3});Two.make(2,6,{0,0,0,1,1,1});Three.make(3,6,{0,1,2,0,1,2});}
struct Region{int out;int o[8],os[8];vector<array<int,8>> block;double r;};static Region Re;// the cells around, the wall of each that looks in, and for each kind how they hang together outside
static bool inside(int x,const int*id,int n){for(int i=0;i<n;i++)if(id[i]==x)return true;return false;}
static double lot=0;static bool look(const int*id,int n,int m,const int*o,const int*os,Shape&old,Shape&fresh,double first,double top_){Re.out=m;lot=U();static double pw=1;(void)pw;for(int q=0;q<m;q++){Re.o[q]=o[q];Re.os[q]=os[q];}Re.block.resize(K);Re.r=1;for(int k=0;k<K;k++){int top[8],c=0;for(int q=0;q<m;q++){int x=o[q];while(up[k][x]>=0){int p=C[x].n[up[k][x]];if(inside(p,id,n))break;x=p;}int b=-1;for(int p=0;p<q;p++)if(top[p]==x){b=Re.block[k][p];break;}top[q]=x;Re.block[k][q]=b<0?c++:b;}for(int q=m;q<8;q++)Re.block[k][q]=0;Re.r*=double(fresh.ways(Re.block[k].data()).size())/old.ways(Re.block[k].data()).size();double rest=1;for(int j=k+1;j<K;j++)rest*=top_;if(first*Re.r*rest<lot)return false;}return true;}
static void cutoff(const int*id,int n){for(int k=0;k<K;k++)for(int q=0;q<Re.out;q++){int x=Re.o[q],w=Re.os[q];Ti[k][x]&=~(1<<w);if(up[k][x]==w)up[k][x]=-1;}(void)id;(void)n;}// before the rewriting: the ties to the cells that go
static void turnround(int k,int a){int x=a,w=up[k][a];up[k][a]=-1;while(w>=0){int p=C[x].n[w],v=up[k][p];up[k][p]=back(p,x);x=p;w=v;}}
static void draw(const int*id,int n,Shape&f){// after it: new ties, drawn evenly. id: the new cells, in the order of the shape
    for(int k=0;k<K;k++){for(int i=0;i<n;i++){Ti[k][id[i]]=0;up[k][id[i]]=-1;}auto&w=f.ways(Re.block[k].data());int m=w[R(w.size())],M=f.e.size();if(!m)continue;
        bool cell[4]={0,0,0,0},blk[8]={0};auto put=[&](int c,int s){Ti[k][c]|=1<<s;};
        for(int s0=0;s0<n;s0++)if(!cell[s0]){int q[4],h=0,t=0;q[t++]=s0;cell[s0]=true;vector<int> wait;// from each new cell outward; the first of a tree is its root
            auto enter=[&](int e,int from){int b=Re.block[k][e],x=Re.o[e];blk[b]=true;turnround(k,x);up[k][x]=Re.os[e];(void)from;wait.push_back(b);};
            while(h<t||!wait.empty()){if(h<t){int a=q[h++];for(int j=0;j<M;j++)if(m>>j&1){if(j<f.out){if(f.e[j].first==a&&!blk[Re.block[k][j]]){put(id[a],slotn(id[a],Re.o[j]));put(Re.o[j],Re.os[j]);m&=~(1<<j);enter(j,a);}}else{int u=f.e[j].first,v=f.e[j].second;if(u==a||v==a){int y=u==a?v:u;put(id[a],slotn(id[a],id[y]));put(id[y],slotn(id[y],id[a]));m&=~(1<<j);up[k][id[y]]=slotn(id[y],id[a]);cell[y]=true;q[t++]=y;}}}}
                else{int b=wait.back();wait.pop_back();for(int j=0;j<f.out;j++)if((m>>j&1)&&Re.block[k][j]==b){int y=f.e[j].first;put(id[y],slotn(id[y],Re.o[j]));put(Re.o[j],Re.os[j]);m&=~(1<<j);up[k][id[y]]=slotn(id[y],Re.o[j]);cell[y]=true;q[t++]=y;}}}}
        if(m)die("ties left over");}}
static int Q=0;static vector<vector<int>> pu;// for each kind: with which place a place is tied on the way to the root of its tree, -1 at the root
static int proot(int k,int x){while(pu[k][x]>=0)x=pu[k][x];return x;}static void pturn(int k,int a){int p=-1,x=a;while(x>=0){int q=pu[k][x];pu[k][x]=p;p=x;x=q;}}
static double pjoin(int a,int b){double r=1;for(int k=0;k<Q;k++)if(proot(k,a)!=proot(k,b))r*=2;return r;}static void pjoined(int a,int b){for(int k=0;k<Q;k++)if(proot(k,a)!=proot(k,b)&&(rng()&1)){pturn(k,a);pu[k][a]=b;}}
static bool ptied(int k,int a,int b){return pu[k][a]==b||pu[k][b]==a;}static double pcut(int a,int b){double r=1;for(int k=0;k<Q;k++)if(ptied(k,a,b)||proot(k,a)!=proot(k,b))r*=2;return 1/r;}static void pcutoff(int a,int b){for(int k=0;k<Q;k++){if(pu[k][a]==b)pu[k][a]=-1;else if(pu[k][b]==a)pu[k][b]=-1;}}
static double pways(int k,const int*v,int s){int top[4],n[4],c=0;double r=1;for(int i=0;i<4;i++){int x=v[i];while(pu[k][x]>=0&&pu[k][x]!=s)x=pu[k][x];int j=0;while(j<c&&top[j]!=x)j++;if(j==c){top[c]=x;n[c++]=0;}n[j]++;}for(int j=0;j<c;j++)r*=1+n[j];return r;}// a place among four: for each tree around it, no tie or one of those that reach it
static void pnew(int s,const int*v){for(int k=0;k<Q;k++){if(int(pu[k].size())<=s)pu[k].resize(s+1,-1);pu[k][s]=-1;int top[4],use[4],c=0,n[4];for(int i=0;i<4;i++){int x=proot(k,v[i]),j=0;while(j<c&&top[j]!=x)j++;if(j==c){top[c]=x;use[c]=-1;n[c++]=1;}if(R(++n[j])==0)use[j]=v[i];}for(int j=0;j<c;j++)if(use[j]>=0){pturn(k,use[j]);pu[k][use[j]]=s;}}}
static void pgone(int s,const int*v){for(int k=0;k<Q;k++){for(int i=0;i<4;i++)if(pu[k][v[i]]==s)pu[k][v[i]]=-1;pu[k][s]=-1;}}
static void move(int from,int to){for(int k=0;k<K;k++){Ti[k][to]=Ti[k][from];up[k][to]=up[k][from];}}
static void in(){// a new site inside a cell: one cell becomes four
    int n=C.size(),m=S.size();if(m>=most)return;int c=R(n);Cell o=C[c];double r=exp(cost(n,m)-cost(n+3,m+1))*n/(m+1);if(K){int os[4];for(int q=0;q<4;q++)os[q]=back(o.n[q],c);for(int k=0;k<Q;k++)r*=pways(k,o.v,-9);static double t=most_of(One,Four);if(!look(&c,1,4,o.n,os,One,Four,r,t))return;}else{for(int k=0;k<Q;k++)r*=pways(k,o.v,-9);if(!take(r))return;}if(K)cutoff(&c,1);
    int s=site(),id[4]={c,n,n+1,n+2};link(c,-1);C.resize(n+3);
    for(int j=0;j<4;j++){Cell x;for(int q=0;q<4;q++){x.v[q]=q==j?s:o.v[q];x.n[q]=q==j?o.n[j]:id[q];}C[id[j]]=x;if(j)turn(o.n[j],c,id[j]);link(id[j],1);homes(id[j]);}
    for(int i=0;i<4;i++)for(int j=0;j<i;j++)F.insert(key(s,o.v[i],o.v[j]));
    if(K){room();draw(id,4,Four);}
    pnew(s,o.v);
    done[0]++;}
static void out(){// a site that only four cells touch is taken out: four cells become one
    int n=C.size(),m=S.size();if(n<=5)return;int s=S[R(m)];if(deg[s]!=4)return;
    int c=home[s],j=slot(C[c],s),id[4],f[4],v[4],t=-1;for(int q=0;q<4;q++)id[q]=q==j?c:C[c].n[q];const Cell&d=C[id[(j+1)%4]];for(int q=0;q<4;q++)if(slot(C[c],d.v[q])<0)t=d.v[q];
    for(int q=0;q<4;q++){v[q]=q==j?t:C[c].v[q];f[q]=C[id[q]].n[slot(C[id[q]],s)];}// id[q] is the cell around s without v[q], and f[q] lies beyond it
    {double r=exp(cost(n,m)-cost(n-3,m-1))*m/(n-3);if(K){int os[4];for(int q=0;q<4;q++)os[q]=back(f[q],id[q]);for(int k=0;k<Q;k++)r/=pways(k,v,s);static double t=most_of(Four,One);if(!look(id,4,4,f,os,Four,One,r,t))return;}else{for(int k=0;k<Q;k++)r/=pways(k,v,s);if(!take(r))return;}if(K)cutoff(id,4);pgone(s,v);}
    for(int i=0;i<4;i++)for(int k=0;k<i;k++)F.erase(key(s,v[i],v[k]));
    for(int q=0;q<4;q++){link(id[q],-1);if(q!=j)turn(f[q],id[q],c);}
    for(int q=0;q<4;q++){C[c].v[q]=v[q];C[c].n[q]=f[q];}link(c,1);homes(c);unsite(s);if(K)draw(&c,1,One);id[j]=-1;sort(id,id+4);for(int q=3;q>0;q--)drop(id[q]);
    done[1]++;}
static void two(){// two cells become three around a new link
    int n=C.size(),m=S.size(),c=R(n),j=R(4),d=C[c].n[j],a=C[c].v[j],b=C[d].v[back(d,c)];if(L[a][b])return;
    int t[3],p=0,fa[3],fb[3],id[3]={c,d,n};for(int q=0;q<4;q++)if(q!=j)t[p++]=C[c].v[q];for(int q=0;q<3;q++){fa[q]=C[c].n[slot(C[c],t[q])];fb[q]=C[d].n[slot(C[d],t[q])];}
    {double r=exp(cost(n,m)-cost(n+1,m))*n/(n+1);if(Q)r*=pjoin(a,b);if(K){int o[6],os[6];for(int q=0;q<3;q++){o[q]=fa[q];os[q]=back(fa[q],c);o[3+q]=fb[q];os[3+q]=back(fb[q],d);}static double t=most_of(Two,Three);if(!look(id,2,6,o,os,Two,Three,r,t))return;}else if(!take(r))return;if(K)cutoff(id,2);}
    link(c,-1);link(d,-1);F.erase(key(t[0],t[1],t[2]));C.resize(n+1);
    for(int q=0;q<3;q++){turn(fa[q],c,-2-q);turn(fb[q],d,-2-q);}
    for(int q=0;q<3;q++){int y=(q+1)%3,z=(q+2)%3;C[id[q]]={{a,b,t[y],t[z]},{fb[q],fa[q],id[y],id[z]}};turn(fa[q],-2-q,id[q]);turn(fb[q],-2-q,id[q]);link(id[q],1);homes(id[q]);F.insert(key(a,b,t[q]));}
    if(K){room();draw(id,3,Three);}pjoined(a,b);done[2]++;}
static void three(){// a link that only three cells share is taken out: three cells become two
    static const int A[6][4]={{0,1,2,3},{0,2,1,3},{0,3,1,2},{1,2,0,3},{1,3,0,2},{2,3,0,1}};int n=C.size(),m=S.size(),c=R(n),i=R(6),a=C[c].v[A[i][0]],b=C[c].v[A[i][1]],x=C[c].v[A[i][2]],y=C[c].v[A[i][3]];if(L[a][b]!=3)return;
    int d=C[c].n[A[i][2]],e=C[c].n[A[i][3]],z=-1;for(int q=0;q<4;q++){int u=C[d].v[q];if(u!=a&&u!=b&&u!=y)z=u;}if(F.count(key(x,y,z)))return;
    int id[3]={c,d,e},t[3]={z,x,y},fa[3],fb[3];for(int q=0;q<3;q++){fa[q]=C[id[q]].n[slot(C[id[q]],b)];fb[q]=C[id[q]].n[slot(C[id[q]],a)];}// cell id[q] lacks t[q]
    {double r=exp(cost(n,m)-cost(n-1,m))*n/(n-1);if(Q)r*=pcut(a,b);if(K){int o[6],os[6];for(int q=0;q<3;q++){o[q]=fa[q];os[q]=back(fa[q],id[q]);o[3+q]=fb[q];os[3+q]=back(fb[q],id[q]);}static double t=most_of(Three,Two);if(!look(id,3,6,o,os,Three,Two,r,t))return;}else if(!take(r))return;if(K)cutoff(id,3);pcutoff(a,b);}
    for(int q=0;q<3;q++){link(id[q],-1);F.erase(key(a,b,t[q]));turn(fa[q],id[q],-2);turn(fb[q],id[q],-3);}F.insert(key(x,y,z));
    C[c]={{t[0],t[1],t[2],a},{fa[0],fa[1],fa[2],d}};C[d]={{t[0],t[1],t[2],b},{fb[0],fb[1],fb[2],c}};
    for(int q=0;q<3;q++){turn(fa[q],-2,c);turn(fb[q],-3,d);}link(c,1);link(d,1);homes(c);homes(d);if(K){int nw[2]={c,d};draw(nw,2,Two);}drop(e);
    done[3]++;}
static int rootof(int k,int x){while(up[k][x]>=0)x=C[x].n[up[k][x]];return x;}
static void centre(){static vector<int> d,q;for(int k=0;k<K;k++){int n=C.size();vector<vector<int>> kid(n);vector<int> top;for(int x=0;x<n;x++)if(up[k][x]<0)top.push_back(x);else kid[C[x].n[up[k][x]]].push_back(x);for(int r:top){auto far=[&](int a){d.assign(1,0);q.assign(1,a);vector<int> from(1,-1);int e=a,D=0;for(size_t h=0;h<q.size();h++){int x=q[h];if(d[h]>=D){D=d[h];e=x;}for(int j=0;j<4;j++)if(Ti[k][x]>>j&1){int y=C[x].n[j];if(y!=from[h]){q.push_back(y);d.push_back(d[h]+1);from.push_back(x);}}}return make_pair(e,D);};if(kid[r].empty())continue;int a=far(r).first;turnround(k,a);auto b=far(a);int x=b.first;for(int h=0;h<b.second/2;h++)x=C[x].n[up[k][x]];turnround(k,x);}}}
static vector<int> mark;static int stamp=0;static void tell(){// one kind of tie, no change of space
    int k=R(K),a=R(C.size()),j=R(4),b=C[a].n[j],i=back(b,a);bool on=Ti[k][a]>>j&1;done[4]++;
    if(!trees){if(on){Ti[k][a]&=~(1<<j);Ti[k][b]&=~(1<<i);if(up[k][a]==j)up[k][a]=-1;else up[k][b]=-1;}else if(rootof(k,a)!=rootof(k,b)){turnround(k,a);up[k][a]=j;Ti[k][a]|=1<<j;Ti[k][b]|=1<<i;}return;}// a tie is undone, or made if it closes no loop
    if(on)return;if(mark.size()<C.size())mark.resize(C.size()*2,0);stamp++;for(int x=a;;x=C[x].n[up[k][x]]){mark[x]=stamp;if(up[k][x]<0)break;}int t=b,lb=0;while(mark[t]!=stamp){t=C[t].n[up[k][t]];lb++;}int la=0;for(int x=a;x!=t;x=C[x].n[up[k][x]])la++;
    int q=R(la+lb+1);if(q==la+lb)return;int from=q<la?a:b,fs=q<la?j:i,to=q<la?b:a,ts=q<la?i:j,h=q<la?q:q-la,x=from;while(h--)x=C[x].n[up[k][x]];int w=up[k][x],p=C[x].n[w];Ti[k][x]&=~(1<<w);Ti[k][p]&=~(1<<back(p,x));up[k][x]=-1;turnround(k,from);up[k][from]=fs;Ti[k][from]|=1<<fs;Ti[k][to]|=1<<ts;}
static void ptell(){static const int A[6][2]={{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};int k=R(Q),c=R(C.size()),i=R(6),a=C[c].v[A[i][0]],b=C[c].v[A[i][1]];done[4]++;if(pu[k][a]==b)pu[k][a]=-1;else if(pu[k][b]==a)pu[k][b]=-1;else if(proot(k,a)!=proot(k,b)){pturn(k,a);pu[k][a]=b;}}
static int turns=1,fixed=0;static void turn4(){// a link (a,b) with four cells around it, on the ring x y z w: it goes, and the link (x,z) comes
    static const int A[6][4]={{0,1,2,3},{0,2,1,3},{0,3,1,2},{1,2,0,3},{1,3,0,2},{2,3,0,1}};int n=C.size(),c=R(n),i=R(6),f=R(2),a=C[c].v[A[i][0]],b=C[c].v[A[i][1]],x=C[c].v[A[i][2+f]],y=C[c].v[A[i][3-f]];if(L[a][b]!=4)return;
    int id[4];id[0]=c;/* a b x y */id[1]=C[c].n[slot(C[c],x)];/* a b y z */int z=-1;for(int v:C[id[1]].v)if(v!=a&&v!=b&&v!=y)z=v;id[2]=C[id[1]].n[slot(C[id[1]],y)];/* a b z w */int w=-1;for(int v:C[id[2]].v)if(v!=a&&v!=b&&v!=z)w=v;id[3]=C[id[2]].n[slot(C[id[2]],z)];/* a b w x */
    if(L[x][z]||C[id[3]].n[slot(C[id[3]],w)]!=c)return;int r[4]={x,y,z,w},fa[4],fb[4];// fa[q]: beyond cell q on the side of a
    for(int q=0;q<4;q++){fa[q]=C[id[q]].n[slot(C[id[q]],b)];fb[q]=C[id[q]].n[slot(C[id[q]],a)];}
    // new cells around (x,z): 0: x z y a, 1: x z y b, 2: x z w b, 3: x z w a. In this order they lie in a ring: 0-1 share x z y, 1-2 x z b, 2-3 x z w, 3-0 x z a
    int o[8]={fa[0],fb[0],fb[2],fa[2],fa[1],fb[1],fb[3],fa[3]};// 0: (x y a) (y z a); 1: (x y b) (y z b); 2: (z w b) (w x b); 3: (z w a) (w x a)
    double p=1;int os[8],own[8]={0,0,2,2,1,1,3,3};for(int q=0;q<8;q++)os[q]=back(o[q],id[own[q]]);
    if(K){Re.out=8;Re.block.resize(K);for(int q=0;q<8;q++){Re.o[q]=o[q];Re.os[q]=os[q];}for(int k=0;k<K;k++){int top[8],cc=0;for(int q=0;q<8;q++){int u=o[q];while(up[k][u]>=0){int g=C[u].n[up[k][u]];if(inside(g,id,4))break;u=g;}int B=-1;for(int j=0;j<q;j++)if(top[j]==u){B=Re.block[k][j];break;}top[q]=u;Re.block[k][q]=B<0?cc++:B;}static const int to[8]={0,1,4,5,3,2,7,6};/* place of each outer wall in the old ring: walls 0..3 and 4..7 of cells 0..3 */
            int old[8];/* old ring: cell q has fa[q] and fb[q] */old[0]=Re.block[k][0];old[4]=Re.block[k][1];old[2]=Re.block[k][3];old[6]=Re.block[k][2];old[1]=Re.block[k][4];old[5]=Re.block[k][5];old[3]=Re.block[k][7];old[7]=Re.block[k][6];(void)to;p*=double(Ring.ways(Re.block[k].data()).size())/Ring.ways(old).size();}}
    // places: the link (a,b) goes first, then (x,z) comes
    static vector<int> save;if(Q){p*=pcut(a,b);save.assign(Q,0);for(int k=0;k<Q;k++)if(pu[k][a]==b)save[k]=1;else if(pu[k][b]==a)save[k]=2;pcutoff(a,b);p*=pjoin(x,z);}
    if(!take(p)){for(int k=0;k<Q;k++)if(save[k]==1)pu[k][a]=b;else if(save[k]==2)pu[k][b]=a;return;}if(K)cutoff(id,4);
    for(int q=0;q<4;q++){link(id[q],-1);F.erase(key(a,b,r[q]));}for(int q=0;q<8;q++)C[o[q]].n[os[q]]=-9;
    int v[4][4]={{x,z,y,a},{x,z,y,b},{x,z,w,b},{x,z,w,a}};int g[4][4]={{o[4],o[0],id[3],id[1]},{o[5],o[1],id[2],id[0]},{o[2],o[6],id[1],id[3]},{o[3],o[7],id[0],id[2]}};// beyond the wall without v
    for(int q=0;q<4;q++){for(int j=0;j<4;j++){C[id[q]].v[j]=v[q][j];C[id[q]].n[j]=g[q][j];}}
    static const int cell8[8]={0,1,2,3,0,1,2,3};for(int q=0;q<8;q++)C[o[q]].n[os[q]]=id[cell8[q]];for(int q=0;q<4;q++){link(id[q],1);homes(id[q]);}F.insert(key(x,z,y));F.insert(key(x,z,b));F.insert(key(x,z,w));F.insert(key(x,z,a));
    if(K)draw(id,4,Ring);pjoined(x,z);done[5]++;}
static void step(){if(K+Q&&(rng()&1)){if(R(K+Q)<K)tell();else ptell();return;}switch(fixed?2+R(turns?4:2):R(turns?6:4)){case 0:in();break;case 1:out();break;case 2:two();break;case 3:three();break;default:turn4();}}
static void audit(){map<uint64_t,int> f;long l=0;vector<int> g(deg.size(),0);for(size_t c=0;c<C.size();c++)for(int j=0;j<4;j++){g[C[c].v[j]]++;const Cell&d=C[C[c].n[j]];int k=back(C[c].n[j],int(c));(void)k;int sh=0;for(int q=0;q<4;q++)if(q!=j&&slot(d,C[c].v[q])>=0)sh++;if(sh!=3)die("neighbour");f[key(C[c].v[(j+1)%4],C[c].v[(j+2)%4],C[c].v[(j+3)%4])]++;}
    for(auto&x:f)if(x.second!=2||!F.count(x.first))die("wall count");if(f.size()!=F.size()||f.size()!=2*C.size())die("walls");if(g!=deg)die("degree");for(size_t a=0;a<L.size();a++)for(size_t b=0;b<a;b++)l+=L[a][b]>0;if(long(S.size())-l+long(f.size())-long(C.size())!=0)die("Euler");for(int s:S)if(slot(C[home[s]],s)<0)die("home");
    for(int k=0;k<K;k++){long ends=0,roots=0;for(int c=0;c<int(C.size());c++){for(int j=0;j<4;j++)if(Ti[k][c]>>j&1){ends++;if(!(Ti[k][C[c].n[j]]>>back(C[c].n[j],c)&1))die("half a tie");}if(up[k][c]<0)roots++;else if(!(Ti[k][c]>>up[k][c]&1))die("root wall without a tie");int x=c,h=0;while(up[k][x]>=0&&++h<=int(C.size()))x=C[x].n[up[k][x]];if(h>int(C.size()))die("loop");}if(ends/2+roots!=long(C.size()))die("ties and roots");if(trees&&roots!=1)die("more than one tree");}}
static void paudit(){for(int k=0;k<Q;k++)for(int s:S){if(pu[k][s]>=0&&!L[s][pu[k][s]])die("a tie off a link");int x=s,h=0;while(pu[k][x]>=0&&++h<=int(S.size()))x=pu[k][x];if(h>int(S.size()))die("a loop of places");}}
static void load(const vector<Cell>&cells){map<int,int> name;C=cells;for(auto&c:C)for(int j=0;j<4;j++)name[c.v[j]]=0;int m=0;for(auto&x:name)x.second=m++;for(auto&c:C)for(int j=0;j<4;j++)c.v[j]=name[c.v[j]];deg.assign(m,0);home.assign(m,-1);at.resize(m);S.resize(m);L.assign(m,vector<unsigned short>(m,0));F.clear();for(int i=0;i<m;i++)S[i]=at[i]=i;map<uint64_t,pair<int,int>> f;for(size_t c=0;c<C.size();c++){link(c,1);homes(c);for(int j=0;j<4;j++){uint64_t k=key(C[c].v[(j+1)%4],C[c].v[(j+2)%4],C[c].v[(j+3)%4]);F.insert(k);auto it=f.find(k);if(it==f.end())f[k]={int(c),j};else{C[c].n[j]=it->second.first;C[it->second.first].n[it->second.second]=c;}}}
    pu.assign(Q,vector<int>(m,-1));Ti.assign(K,vector<unsigned char>(C.size(),0));up.assign(K,vector<signed char>(C.size(),-1));if(trees)for(int k=0;k<K;k++){vector<int> q{0};vector<char> z(C.size(),0);z[0]=1;for(size_t h=0;h<q.size();h++)for(int j=0;j<4;j++){int y=C[q[h]].n[j],i=back(y,q[h]);if(!z[y]){z[y]=1;up[k][y]=i;Ti[k][y]|=1<<i;Ti[k][q[h]]|=1<<j;q.push_back(y);}}}}
static void ties(long i){double n=0,m=0,b=0,p=0;for(int k=0;k<K;k++){vector<int> z(C.size(),0);int h=0;for(int c=0;c<int(C.size());c++){n+=up[k][c]>=0;h=max(h,++z[rootof(k,c)]);}b+=h;}for(int k=0;k<Q;k++){unordered_map<int,int> z;int h=0;for(int s:S){m+=pu[k][s]>=0;h=max(h,++z[proot(k,s)]);}p+=h;}fprintf(stderr,"t %ld: cells %.5f %.4f, places %.5f %.4f\n",i,n/K/C.size(),b/K/C.size(),m/max(Q,1)/S.size(),p/max(Q,1)/S.size());}
static void show(){printf("%zu",C.size());for(auto&c:C)printf(" %d %d %d %d",c.v[0],c.v[1],c.v[2],c.v[3]);printf("\n");}
int main(int argc,char**argv){map<string,double> a={{"cells",0},{"sites",0},{"warm",1000},{"every",100},{"readings",100},{"seed",1},{"exact",0},{"mu",0},{"nu",0},{"most",1e9},{"eps",.01},{"del",.05},{"things",0},{"trees",0},{"near",0},{"places",0},{"turns",1},{"shapes",0},{"fixed",0},{"trace",0},{"ties",0},{"wait",2e7}};for(int i=1;i<argc;i++){string s=argv[i];size_t e=s.find('=');if(!a.count(s.substr(0,e)))return fprintf(stderr,"unknown %s\n",argv[i]),1;a[s.substr(0,e)]=atof(s.c_str()+e+1);}
    rng.seed(uint64_t(a["seed"])*7919+13);T3=a["cells"];T0=a["sites"];mu=a["mu"];nu=a["nu"];most=a["most"];eps=a["eps"];del=a["del"];K=a["things"];trees=a["trees"];Q=a["places"];turns=a["turns"];fixed=a["fixed"];shapes();
    if(a["exact"]>0){vector<Cell> s(5);for(int i=0;i<5;i++){int p=0;for(int j=0;j<5;j++)if(j!=i)s[i].v[p++]=j;}load(s);audit();if(fixed){int f=fixed;fixed=0;double k=nu;nu=-50;while(int(S.size())<most)step();nu=k;fixed=f;}map<pair<int,int>,long> h;map<string,long> by;for(long i=0;i<long(a["exact"]);i++){step();h[{int(S.size()),int(C.size())}]++;if(a["shapes"]>0){vector<int> d;for(int s:S)d.push_back(deg[s]);sort(d.begin(),d.end());string k;for(int x:d)k+=to_string(x)+" ";by[k]++;}if(i%100003==0)audit();}audit();paudit();if(a["shapes"]>0)for(auto&x:by)printf("%s: %ld\n",x.first.c_str(),x.second);else for(auto&x:h)printf("%d %d %ld\n",x.first.first,x.first.second,x.second);return 0;}// shapes=1: time spent, by how many cells touch each site
    int n;if(scanf("%d",&n)!=1)return 2;vector<Cell> first(n);for(auto&c:first)for(int j=0;j<4;j++)if(scanf("%d",&c.v[j])!=1)return 2;load(first);audit();for(long i=0,R0=a["ties"];i<R0;i++){if(i%25==0)centre();for(int j=0;j<T3;j++)if(R(K+Q)<K)tell();else ptell();if((i+1)%max(1L,R0/8)==0)ties(i+1);}if(a["ties"]>0){audit();paudit();}long sweep=0;// cells of the starting space on standard input; one sweep is one try for each cell wanted
    for(;sweep<long(a["warm"]);sweep++){if(sweep%25==0)centre();if(a["trace"]>0&&sweep%long(a["trace"])==0){fprintf(stderr,"w %zu",C.size());for(auto&c:C)fprintf(stderr," %d %d %d %d",c.v[0],c.v[1],c.v[2],c.v[3]);fprintf(stderr,"\n");}double x=0,y=0;for(int i=0;i<T3;i++){step();x+=C.size();y+=S.size();}double g=sweep<a["warm"]/2?.2:.04;mu=max(-2000.,min(2000.,mu+g*eps*(x/T3-T3)));nu=max(-2000.,min(2000.,nu+g*del*(y/T3-T0)));}audit();// the two prices are tuned until the counts wanted are the usual ones, and are then left alone
    for(int k=0;k<int(a["readings"]);k++){for(int s=0;s<int(a["every"]);s++){if(s%25==0)centre();for(int i=0;i<T3;i++)step();}long more=0;while(abs(int(C.size())-T3)>a["near"]*T3||abs(int(S.size())-T0)>a["near"]*T0){for(int i=0;i<T3;i++)step();if((more+=T3)>long(a["wait"]))return fprintf(stderr,"target not reached: %zu cells, %zu sites, prices %.2f %.2f\n",C.size(),S.size(),mu,nu),4;}show();}// only spaces with the counts asked for are kept, up to the share `near`. They are looked for once in a sweep: reading at the moment when the counts are met would favour spaces that are easy to enter
    audit();paudit();fprintf(stderr,"moves %ld %ld %ld %ld ties %ld turns %ld, prices %.3f %.3f\n",done[0],done[1],done[2],done[3],done[4],done[5],mu,nu);}
