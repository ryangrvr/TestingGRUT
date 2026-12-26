// Spaces that change while ties come and go on their links. The rule: a tie between two neighbours can be made or undone if one of the two has no other tie. So the ties never close a loop.
// A new site is blank and a new link untied, and so only a blank site can be sealed and only an untied link can go. Every space together with its ties counts once. Made from passed.cpp.
// how=0: ties change by the rule itself. how=1: any tie is undone, and made if it closes no loop. Both leave every case equally often, and the second forgets its beginning faster. rooted=1: a tree of n places counts n-1 times, as when each remembers who started (how=1 only)
// One line for each reading: the space. On the error output: "t", the share of sites that hold, and the share of the largest tree
// Moves: put a site into a cell and take it out again; swap two cells for three around a new link, and back.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <map>
#include <vector>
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
static int slot(const Cell&c,int v){for(int j=0;j<4;j++)if(c.v[j]==v)return j;return -1;}
static int back(int c,int from){for(int j=0;j<4;j++)if(C[c].n[j]==from)return j;die("back");return -1;}
static void link(int c,int s){const Cell&x=C[c];for(int i=0;i<4;i++){deg[x.v[i]]+=s;for(int j=0;j<i;j++){L[x.v[i]][x.v[j]]+=s;L[x.v[j]][x.v[i]]+=s;}}}// L: how many cells share a link
static int site(){int s;if(spare.empty()){s=deg.size();deg.push_back(0);home.push_back(-1);at.push_back(-1);for(auto&r:L)r.push_back(0);L.push_back(vector<unsigned short>(s+1,0));}else{s=spare.back();spare.pop_back();}at[s]=S.size();S.push_back(s);return s;}
static void unsite(int s){S[at[s]]=S.back();at[S.back()]=at[s];S.pop_back();spare.push_back(s);}
static void homes(int c){for(int j=0;j<4;j++)home[C[c].v[j]]=c;}
static void turn(int c,int from,int to){for(int j=0;j<4;j++)if(C[c].n[j]==from){C[c].n[j]=to;return;}die("turn");}// two cells share at most one wall
static void drop(int c){int l=C.size()-1;if(c!=l){C[c]=C[l];for(int j=0;j<4;j++){turn(C[c].n[j],l,c);if(home[C[c].v[j]]==l)home[C[c].v[j]]=c;}}C.pop_back();}
static double eps=.01,del=.1,mu=0,nu=0;static int T3=0,T0=0,most=1<<30;
static double cost(int n,int m){return mu*n+nu*m+(T3?eps*(n-T3)*(double)(n-T3)+del*(m-T0)*(double)(m-T0):0);}
static bool take(double r){return r>=1||U()<r;}
static long done[5];
static vector<vector<char>> Y;static vector<int> t;static vector<vector<int>> At;static int K=0,how=1,rooted=0;static bool carries(int a,int b){return Y[a][b];}
static void grow(){size_t m=deg.size();for(auto&r:Y)r.resize(m,0);while(Y.size()<m)Y.push_back(vector<char>(m,0));t.resize(m,0);At.resize(m);}
static vector<int> seen,Qu;static int now=0;static int tree(int a,int b){seen.resize(deg.size(),0);now++;Qu.assign(1,a);seen[a]=now;for(size_t h=0;h<Qu.size();h++){int x=Qu[h];for(int y:At[x])if(seen[y]!=now){seen[y]=now;Qu.push_back(y);if(y==b)return -1;}}return Qu.size();}// how many places hang together with a, or -1 if b is one of them
static double four=1;
static void in(){// a new site inside a cell: one cell becomes four
    int n=C.size(),m=S.size();if(m>=most)return;int c=R(n);if(!take(exp(cost(n,m)-cost(n+3,m+1))*four*n/(m+1)))return;
    Cell o=C[c];int s=site(),id[4]={c,n,n+1,n+2};link(c,-1);C.resize(n+3);
    for(int j=0;j<4;j++){Cell x;for(int q=0;q<4;q++){x.v[q]=q==j?s:o.v[q];x.n[q]=q==j?o.n[j]:id[q];}C[id[j]]=x;if(j)turn(o.n[j],c,id[j]);link(id[j],1);homes(id[j]);}
    for(int i=0;i<4;i++)for(int j=0;j<i;j++)F.insert(key(s,o.v[i],o.v[j]));
    grow();
    done[0]++;}
static void out(){// a site that only four cells touch is taken out: four cells become one
    int n=C.size(),m=S.size();if(n<=5)return;int s=S[R(m)];if(deg[s]!=4)return;if(t[s])return;if(!take(exp(cost(n,m)-cost(n-3,m-1))*m/(n-3)/four))return;
    int c=home[s],j=slot(C[c],s),id[4],f[4],v[4],t=-1;for(int q=0;q<4;q++)id[q]=q==j?c:C[c].n[q];const Cell&d=C[id[(j+1)%4]];for(int q=0;q<4;q++)if(slot(C[c],d.v[q])<0)t=d.v[q];
    for(int q=0;q<4;q++){v[q]=q==j?t:C[c].v[q];f[q]=C[id[q]].n[slot(C[id[q]],s)];}// id[q] is the cell around s without v[q], and f[q] lies beyond it
    for(int i=0;i<4;i++)for(int k=0;k<i;k++)F.erase(key(s,v[i],v[k]));
    for(int q=0;q<4;q++){link(id[q],-1);if(q!=j)turn(f[q],id[q],c);}
    for(int q=0;q<4;q++){C[c].v[q]=v[q];C[c].n[q]=f[q];}link(c,1);homes(c);unsite(s);id[j]=-1;sort(id,id+4);for(int q=3;q>0;q--)drop(id[q]);
    done[1]++;}
static void two(){// two cells become three around a new link
    int n=C.size(),m=S.size(),c=R(n),j=R(4),d=C[c].n[j],a=C[c].v[j],b=C[d].v[back(d,c)];if(L[a][b]||!take(exp(cost(n,m)-cost(n+1,m))*n/(n+1)))return;
    int t[3],p=0,fa[3],fb[3],id[3]={c,d,n};for(int q=0;q<4;q++)if(q!=j)t[p++]=C[c].v[q];for(int q=0;q<3;q++){fa[q]=C[c].n[slot(C[c],t[q])];fb[q]=C[d].n[slot(C[d],t[q])];}
    link(c,-1);link(d,-1);F.erase(key(t[0],t[1],t[2]));C.resize(n+1);
    for(int q=0;q<3;q++){turn(fa[q],c,-2-q);turn(fb[q],d,-2-q);}
    for(int q=0;q<3;q++){int y=(q+1)%3,z=(q+2)%3;C[id[q]]={{a,b,t[y],t[z]},{fb[q],fa[q],id[y],id[z]}};turn(fa[q],-2-q,id[q]);turn(fb[q],-2-q,id[q]);link(id[q],1);homes(id[q]);F.insert(key(a,b,t[q]));}
    done[2]++;}
static void three(){// a link that only three cells share is taken out: three cells become two
    static const int A[6][4]={{0,1,2,3},{0,2,1,3},{0,3,1,2},{1,2,0,3},{1,3,0,2},{2,3,0,1}};int n=C.size(),m=S.size(),c=R(n),i=R(6),a=C[c].v[A[i][0]],b=C[c].v[A[i][1]],x=C[c].v[A[i][2]],y=C[c].v[A[i][3]];if(L[a][b]!=3||carries(a,b))return;
    int d=C[c].n[A[i][2]],e=C[c].n[A[i][3]],z=-1;for(int q=0;q<4;q++){int u=C[d].v[q];if(u!=a&&u!=b&&u!=y)z=u;}if(F.count(key(x,y,z))||!take(exp(cost(n,m)-cost(n-1,m))*n/(n-1)))return;
    int id[3]={c,d,e},t[3]={z,x,y},fa[3],fb[3];for(int q=0;q<3;q++){fa[q]=C[id[q]].n[slot(C[id[q]],b)];fb[q]=C[id[q]].n[slot(C[id[q]],a)];}// cell id[q] lacks t[q]
    for(int q=0;q<3;q++){link(id[q],-1);F.erase(key(a,b,t[q]));turn(fa[q],id[q],-2);turn(fb[q],id[q],-3);}F.insert(key(x,y,z));
    C[c]={{t[0],t[1],t[2],a},{fa[0],fa[1],fa[2],d}};C[d]={{t[0],t[1],t[2],b},{fb[0],fb[1],fb[2],c}};
    for(int q=0;q<3;q++){turn(fa[q],-2,c);turn(fb[q],-3,d);}link(c,1);link(d,1);homes(c);homes(d);drop(e);
    done[3]++;}
static double W(int n){return rooted&&n>1?n-1:1;}
static void tell(){static const int A[6][2]={{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};int c=R(C.size()),i=R(6),a=C[c].v[A[i][0]],b=C[c].v[A[i][1]];bool on=Y[a][b];auto cut=[](int x,int y){auto&v=At[x];for(size_t i=0;i<v.size();i++)if(v[i]==y){v[i]=v.back();v.pop_back();return;}};auto set=[&](int s){if(s>0){At[a].push_back(b);At[b].push_back(a);}else{cut(a,b);cut(b,a);}Y[a][b]=Y[b][a]=s>0;t[a]+=s;t[b]+=s;done[4]++;};
    if(!how){if(on?t[a]==1||t[b]==1:!t[a]||!t[b])set(on?-1:1);return;}
    if(on){set(-1);if(rooted){int p=tree(a,-1),q=tree(b,-1);if(!take(W(p)*W(q)/W(p+q)))set(1);}}else{int p=tree(a,b);if(p<0)return;if(rooted){int q=tree(b,-1);if(!take(W(p+q)/(W(p)*W(q))))return;}set(1);}}
static void step(){if(K&&(rng()&1)){tell();return;}switch(rng()&3){case 0:in();break;case 1:out();break;case 2:two();break;default:three();}}
static void audit(){map<uint64_t,int> f;long l=0;vector<int> g(deg.size(),0);for(size_t c=0;c<C.size();c++)for(int j=0;j<4;j++){g[C[c].v[j]]++;const Cell&d=C[C[c].n[j]];int k=back(C[c].n[j],int(c));(void)k;int sh=0;for(int q=0;q<4;q++)if(q!=j&&slot(d,C[c].v[q])>=0)sh++;if(sh!=3)die("neighbour");f[key(C[c].v[(j+1)%4],C[c].v[(j+2)%4],C[c].v[(j+3)%4])]++;}
    for(auto&x:f)if(x.second!=2||!F.count(x.first))die("wall count");if(f.size()!=F.size()||f.size()!=2*C.size())die("walls");if(g!=deg)die("degree");for(size_t a=0;a<L.size();a++)for(size_t b=0;b<a;b++)l+=L[a][b]>0;if(long(S.size())-l+long(f.size())-long(C.size())!=0)die("Euler");for(int s:S)if(slot(C[home[s]],s)<0)die("home");
    long ties=0,parts=0;for(int x:S){int n=0;for(int y:S)if(Y[x][y]){n++;if(!L[x][y])die("tie off a link");}if(n!=t[x]||n!=int(At[x].size()))die("ties");ties+=n;}vector<char> z(deg.size(),0);for(int x:S)if(!z[x]){tree(x,-1);parts++;for(int y:Qu)z[y]=1;}if(long(S.size())-ties/2!=parts)die("a loop of ties");}
static void load(const vector<Cell>&cells){map<int,int> name;C=cells;for(auto&c:C)for(int j=0;j<4;j++)name[c.v[j]]=0;int m=0;for(auto&x:name)x.second=m++;for(auto&c:C)for(int j=0;j<4;j++)c.v[j]=name[c.v[j]];deg.assign(m,0);home.assign(m,-1);at.resize(m);S.resize(m);L.assign(m,vector<unsigned short>(m,0));F.clear();for(int i=0;i<m;i++)S[i]=at[i]=i;map<uint64_t,pair<int,int>> f;for(size_t c=0;c<C.size();c++){link(c,1);homes(c);for(int j=0;j<4;j++){uint64_t k=key(C[c].v[(j+1)%4],C[c].v[(j+2)%4],C[c].v[(j+3)%4]);F.insert(k);auto it=f.find(k);if(it==f.end())f[k]={int(c),j};else{C[c].n[j]=it->second.first;C[it->second.first].n[it->second.second]=c;}}}
    Y.assign(m,vector<char>(m,0));t.assign(m,0);At.assign(m,{});if(K<0){vector<int> q{0};vector<char> z(m,0);z[0]=1;for(size_t h=0;h<q.size();h++)for(int b=0;b<m;b++)if(L[q[h]][b]&&!z[b]){z[b]=1;Y[q[h]][b]=Y[b][q[h]]=1;At[q[h]].push_back(b);At[b].push_back(q[h]);t[b]++;t[q[h]]++;q.push_back(b);}K=1;}}// things=-1: begin with one tree over everything
static void show(){printf("%zu",C.size());for(auto&c:C)printf(" %d %d %d %d",c.v[0],c.v[1],c.v[2],c.v[3]);printf("\n");int h=0,g=0;vector<char> z(deg.size(),0);for(int x:S)if(t[x]&&!z[x]){h+=tree(x,-1);g=max(g,int(Qu.size()));for(int y:Qu)z[y]=1;}fprintf(stderr,"t %g %g\n",double(h)/S.size(),double(g)/S.size());}
int main(int argc,char**argv){map<string,double> a={{"cells",0},{"sites",0},{"warm",1000},{"every",100},{"readings",100},{"seed",1},{"exact",0},{"mu",0},{"nu",0},{"most",1e9},{"eps",.01},{"del",.05},{"things",0},{"how",1},{"rooted",0},{"wait",2e7}};for(int i=1;i<argc;i++){string s=argv[i];size_t e=s.find('=');if(!a.count(s.substr(0,e)))return fprintf(stderr,"unknown %s\n",argv[i]),1;a[s.substr(0,e)]=atof(s.c_str()+e+1);}
    rng.seed(uint64_t(a["seed"])*7919+13);T3=a["cells"];T0=a["sites"];mu=a["mu"];nu=a["nu"];most=a["most"];eps=a["eps"];del=a["del"];K=a["things"];how=a["how"];rooted=a["rooted"];
    if(a["exact"]>0){vector<Cell> s(5);for(int i=0;i<5;i++){int p=0;for(int j=0;j<5;j++)if(j!=i)s[i].v[p++]=j;}load(s);audit();map<pair<int,int>,long> h;for(long i=0;i<long(a["exact"]);i++){step();h[{int(S.size()),int(C.size())}]++;if(i%100003==0)audit();}audit();for(auto&x:h)printf("%d %d %ld\n",x.first.first,x.first.second,x.second);return 0;}
    int n;if(scanf("%d",&n)!=1)return 2;vector<Cell> first(n);for(auto&c:first)for(int j=0;j<4;j++)if(scanf("%d",&c.v[j])!=1)return 2;load(first);audit();long sweep=0;// cells of the starting space on standard input; one sweep is one try for each cell wanted
    for(;sweep<long(a["warm"]);sweep++){double x=0,y=0;for(int i=0;i<T3;i++){step();x+=C.size();y+=S.size();}double g=sweep<a["warm"]/2?.2:.04;mu=max(-30.,min(30.,mu+g*eps*(x/T3-T3)));nu=max(-30.,min(30.,nu+g*del*(y/T3-T0)));}audit();// the two prices are tuned until the counts wanted are the usual ones, and are then left alone
    for(int k=0;k<int(a["readings"]);k++){for(int s=0;s<int(a["every"]);s++)for(int i=0;i<T3;i++)step();long more=0;while(int(C.size())!=T3||int(S.size())!=T0){step();if(++more>long(a["wait"]))return fprintf(stderr,"target not reached: %zu cells, %zu sites, prices %.2f %.2f\n",C.size(),S.size(),mu,nu),4;}show();}// only spaces with exactly the counts asked for are kept
    audit();fprintf(stderr,"moves %ld %ld %ld %ld trees %ld, prices %.3f %.3f\n",done[0],done[1],done[2],done[3],done[4],mu,nu);}
