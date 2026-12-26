// Spaces that count as often as K different things could have been passed on through all their sites: the number of spanning trees of the links, to the power K. No tree is carried along, so no link is ever blocked (passed.cpp carries them).
// How a move changes the number of trees is read from the resistance between two sites, if every link were a wire: a link more multiplies it by 1 + r, a link less by 1 - r. The table of resistances is kept up to date.
// Made from the sampler of typical spaces (../shortcuts/typical.cpp), which it is for K = 0.
// Typical closed three-dimensional spaces: every way to join n cells and m sites into a sphere counts once.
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
static long done[4];
static double K=0;static int Z=0,G0=-1;static vector<double> G;static vector<double> gu;// G[a*Z+b]: potentials with one site held at zero. The resistance between a and b is G[aa] + G[bb] - 2 G[ab]
static inline double&g(int a,int b){return G[size_t(a)*Z+b];}static double res(int a,int b){return g(a,a)+g(b,b)-2*g(a,b);}static long upd=0;
static void wire(int a,int b,double w){// w = +1: a wire more, -1: a wire less
    double f=-w/(1+w*res(a,b));int m=S.size();const double*x=&G[size_t(a)*Z],*y=&G[size_t(b)*Z];static vector<double> u,v;u.resize(Z);for(int i=0;i<Z;i++)u[i]=x[i]-y[i];(void)m;for(int s:S){double c=f*u[s];if(c==0)continue;double*r=&G[size_t(s)*Z];const double*p=u.data();for(int i=0;i<Z;i++)r[i]+=c*p[i];}upd++;}
static void ground(){// from scratch
    int n=S.size();G0=S[0];vector<vector<double>> A(n-1,vector<double>(2*(n-1),0));for(int i=1;i<n;i++){for(int j=0;j<n;j++)if(j!=i&&L[S[i]][S[j]]){A[i-1][i-1]+=1;if(j)A[i-1][j-1]-=1;}A[i-1][n-1+i-1]=1;}
    for(int i=0;i<n-1;i++){double d=1/A[i][i];for(int k=i;k<2*(n-1);k++)A[i][k]*=d;for(int r=0;r<n-1;r++)if(r!=i&&A[r][i]!=0){double f=A[r][i];for(int k=i;k<2*(n-1);k++)A[r][k]-=f*A[i][k];}}
    fill(G.begin(),G.end(),0.);for(int i=1;i<n;i++)for(int j=1;j<n;j++)g(S[i],S[j])=A[i-1][n-1+j-1];}
static double small(double P[5][5],const int(*w)[2],int k,double sg){// what k wires more or less do to the number of trees, one after the other, on a small table of potentials
    double q=1;for(int e=0;e<k;e++){int a=w[e][0],b=w[e][1];double r=P[a][a]+P[b][b]-2*P[a][b];q*=1+sg*r;double f=-sg/(1+sg*r),u[5];for(int i=0;i<5;i++)u[i]=P[a][i]-P[b][i];for(int i=0;i<5;i++)for(int j=0;j<5;j++)P[i][j]+=f*u[i]*u[j];}return q;}
static const int W3[3][2]={{4,1},{4,2},{4,3}};
static void in(){// a new site inside a cell: one cell becomes four
    int n=C.size(),m=S.size();if(m>=most)return;int c=R(n);Cell o=C[c];double q=1;if(K){double P[5][5];for(int i=0;i<4;i++)for(int j=0;j<4;j++)P[i][j]=g(o.v[i],o.v[j]);for(int i=0;i<4;i++)P[4][i]=P[i][4]=P[0][i];P[4][4]=P[0][0]+1;q=pow(small(P,W3,3,1),K);}if(!take(exp(cost(n,m)-cost(n+3,m+1))*q*n/(m+1)))return;
    int s=site(),id[4]={c,n,n+1,n+2};link(c,-1);C.resize(n+3);
    for(int j=0;j<4;j++){Cell x;for(int q=0;q<4;q++){x.v[q]=q==j?s:o.v[q];x.n[q]=q==j?o.n[j]:id[q];}C[id[j]]=x;if(j)turn(o.n[j],c,id[j]);link(id[j],1);homes(id[j]);}
    for(int i=0;i<4;i++)for(int j=0;j<i;j++)F.insert(key(s,o.v[i],o.v[j]));
    if(K){if(s>=Z)die("too many sites");int a=o.v[0];for(int i=0;i<Z;i++)g(s,i)=g(i,s)=g(a,i);g(s,s)=g(a,a)+1;for(int i=1;i<4;i++)wire(s,o.v[i],1);}
    done[0]++;}
static void out(){// a site that only four cells touch is taken out: four cells become one
    int n=C.size(),m=S.size();if(n<=5)return;int s=S[R(m)];if(deg[s]!=4)return;double qq=1;int nb[4];if(K){int h=home[s],d=C[h].n[slot(C[h],s)==0?1:0],k=0;for(int q=0;q<4;q++)if(C[h].v[q]!=s)nb[k++]=C[h].v[q];for(int q=0;q<4;q++)if(slot(C[h],C[d].v[q])<0)nb[3]=C[d].v[q];double P[5][5];int id[5]={nb[0],nb[1],nb[2],nb[3],s};for(int i=0;i<5;i++)for(int j=0;j<5;j++)P[i][j]=g(id[i],id[j]);qq=pow(small(P,W3,3,-1),K);}if(!take(exp(cost(n,m)-cost(n-3,m-1))*qq*m/(n-3)))return;
    if(K){for(int i=1;i<4;i++)wire(s,nb[i],-1);if(s==G0){int h=nb[0];static vector<double> x;x.resize(Z);for(int i=0;i<Z;i++)x[i]=g(h,i);double z=x[h];for(int a:S)for(int b:S)g(a,b)+=z-x[a]-x[b];G0=h;}for(int i=0;i<Z;i++)g(s,i)=g(i,s)=0;}
    int c=home[s],j=slot(C[c],s),id[4],f[4],v[4],t=-1;for(int q=0;q<4;q++)id[q]=q==j?c:C[c].n[q];const Cell&d=C[id[(j+1)%4]];for(int q=0;q<4;q++)if(slot(C[c],d.v[q])<0)t=d.v[q];
    for(int q=0;q<4;q++){v[q]=q==j?t:C[c].v[q];f[q]=C[id[q]].n[slot(C[id[q]],s)];}// id[q] is the cell around s without v[q], and f[q] lies beyond it
    for(int i=0;i<4;i++)for(int k=0;k<i;k++)F.erase(key(s,v[i],v[k]));
    for(int q=0;q<4;q++){link(id[q],-1);if(q!=j)turn(f[q],id[q],c);}
    for(int q=0;q<4;q++){C[c].v[q]=v[q];C[c].n[q]=f[q];}link(c,1);homes(c);unsite(s);id[j]=-1;sort(id,id+4);for(int q=3;q>0;q--)drop(id[q]);
    done[1]++;}
static void two(){// two cells become three around a new link
    int n=C.size(),m=S.size(),c=R(n),j=R(4),d=C[c].n[j],a=C[c].v[j],b=C[d].v[back(d,c)];if(L[a][b]||!take(exp(cost(n,m)-cost(n+1,m))*(K?pow(1+res(a,b),K):1)*n/(n+1)))return;
    int t[3],p=0,fa[3],fb[3],id[3]={c,d,n};for(int q=0;q<4;q++)if(q!=j)t[p++]=C[c].v[q];for(int q=0;q<3;q++){fa[q]=C[c].n[slot(C[c],t[q])];fb[q]=C[d].n[slot(C[d],t[q])];}
    link(c,-1);link(d,-1);F.erase(key(t[0],t[1],t[2]));C.resize(n+1);
    for(int q=0;q<3;q++){turn(fa[q],c,-2-q);turn(fb[q],d,-2-q);}
    for(int q=0;q<3;q++){int y=(q+1)%3,z=(q+2)%3;C[id[q]]={{a,b,t[y],t[z]},{fb[q],fa[q],id[y],id[z]}};turn(fa[q],-2-q,id[q]);turn(fb[q],-2-q,id[q]);link(id[q],1);homes(id[q]);F.insert(key(a,b,t[q]));}
    if(K)wire(a,b,1);done[2]++;}
static void three(){// a link that only three cells share is taken out: three cells become two
    static const int A[6][4]={{0,1,2,3},{0,2,1,3},{0,3,1,2},{1,2,0,3},{1,3,0,2},{2,3,0,1}};int n=C.size(),m=S.size(),c=R(n),i=R(6),a=C[c].v[A[i][0]],b=C[c].v[A[i][1]],x=C[c].v[A[i][2]],y=C[c].v[A[i][3]];if(L[a][b]!=3)return;
    int d=C[c].n[A[i][2]],e=C[c].n[A[i][3]],z=-1;for(int q=0;q<4;q++){int u=C[d].v[q];if(u!=a&&u!=b&&u!=y)z=u;}if(F.count(key(x,y,z))||!take(exp(cost(n,m)-cost(n-1,m))*(K?pow(max(0.,1-res(a,b)),K):1)*n/(n-1)))return;
    if(K)wire(a,b,-1);
    int id[3]={c,d,e},t[3]={z,x,y},fa[3],fb[3];for(int q=0;q<3;q++){fa[q]=C[id[q]].n[slot(C[id[q]],b)];fb[q]=C[id[q]].n[slot(C[id[q]],a)];}// cell id[q] lacks t[q]
    for(int q=0;q<3;q++){link(id[q],-1);F.erase(key(a,b,t[q]));turn(fa[q],id[q],-2);turn(fb[q],id[q],-3);}F.insert(key(x,y,z));
    C[c]={{t[0],t[1],t[2],a},{fa[0],fa[1],fa[2],d}};C[d]={{t[0],t[1],t[2],b},{fb[0],fb[1],fb[2],c}};
    for(int q=0;q<3;q++){turn(fa[q],-2,c);turn(fb[q],-3,d);}link(c,1);link(d,1);homes(c);homes(d);drop(e);
    done[3]++;}
static void refresh(){vector<double> old=G;int o=G0;ground();double w=0;for(int a:S)for(int b:S)w=max(w,fabs(res(a,b)-(old[size_t(a)*Z+a]+old[size_t(b)*Z+b]-2*old[size_t(a)*Z+b])));(void)o;if(w>1e-5)die("resistances drifted");upd=0;}
static void step(){if(K&&upd>50000)refresh();switch(rng()&3){case 0:in();break;case 1:out();break;case 2:two();break;default:three();}}
static void audit(){map<uint64_t,int> f;long l=0;vector<int> g(deg.size(),0);for(size_t c=0;c<C.size();c++)for(int j=0;j<4;j++){g[C[c].v[j]]++;const Cell&d=C[C[c].n[j]];int k=back(C[c].n[j],int(c));(void)k;int sh=0;for(int q=0;q<4;q++)if(q!=j&&slot(d,C[c].v[q])>=0)sh++;if(sh!=3)die("neighbour");f[key(C[c].v[(j+1)%4],C[c].v[(j+2)%4],C[c].v[(j+3)%4])]++;}
    for(auto&x:f)if(x.second!=2||!F.count(x.first))die("wall count");if(f.size()!=F.size()||f.size()!=2*C.size())die("walls");if(g!=deg)die("degree");for(size_t a=0;a<L.size();a++)for(size_t b=0;b<a;b++)l+=L[a][b]>0;if(long(S.size())-l+long(f.size())-long(C.size())!=0)die("Euler");for(int s:S)if(slot(C[home[s]],s)<0)die("home");}
static void load(const vector<Cell>&cells){map<int,int> name;C=cells;for(auto&c:C)for(int j=0;j<4;j++)name[c.v[j]]=0;int m=0;for(auto&x:name)x.second=m++;for(auto&c:C)for(int j=0;j<4;j++)c.v[j]=name[c.v[j]];deg.assign(m,0);home.assign(m,-1);at.resize(m);S.resize(m);L.assign(m,vector<unsigned short>(m,0));F.clear();for(int i=0;i<m;i++)S[i]=at[i]=i;map<uint64_t,pair<int,int>> f;for(size_t c=0;c<C.size();c++){link(c,1);homes(c);for(int j=0;j<4;j++){uint64_t k=key(C[c].v[(j+1)%4],C[c].v[(j+2)%4],C[c].v[(j+3)%4]);F.insert(k);auto it=f.find(k);if(it==f.end())f[k]={int(c),j};else{C[c].n[j]=it->second.first;C[it->second.first].n[it->second.second]=c;}}}}
static void show(){printf("%zu",C.size());for(auto&c:C)printf(" %d %d %d %d",c.v[0],c.v[1],c.v[2],c.v[3]);printf("\n");}
int main(int argc,char**argv){map<string,double> a={{"cells",0},{"sites",0},{"warm",1000},{"every",100},{"readings",100},{"seed",1},{"exact",0},{"mu",0},{"nu",0},{"most",1e9},{"eps",.01},{"del",.05},{"things",0},{"wait",2e7}};for(int i=1;i<argc;i++){string s=argv[i];size_t e=s.find('=');if(!a.count(s.substr(0,e)))return fprintf(stderr,"unknown %s\n",argv[i]),1;a[s.substr(0,e)]=atof(s.c_str()+e+1);}
    rng.seed(uint64_t(a["seed"])*7919+13);T3=a["cells"];T0=a["sites"];mu=a["mu"];nu=a["nu"];most=a["most"];eps=a["eps"];del=a["del"];K=a["things"];Z=max(16,int(T0*1.25)+24);
    if(a["exact"]>0){vector<Cell> s(5);for(int i=0;i<5;i++){int p=0;for(int j=0;j<5;j++)if(j!=i)s[i].v[p++]=j;}load(s);audit();if(K){G.assign(size_t(Z)*Z,0);ground();}map<pair<int,int>,long> h;for(long i=0;i<long(a["exact"]);i++){step();h[{int(S.size()),int(C.size())}]++;if(i%100003==0)audit();}audit();for(auto&x:h)printf("%d %d %ld\n",x.first.first,x.first.second,x.second);return 0;}
    int n;if(scanf("%d",&n)!=1)return 2;vector<Cell> first(n);for(auto&c:first)for(int j=0;j<4;j++)if(scanf("%d",&c.v[j])!=1)return 2;load(first);audit();if(K){G.assign(size_t(Z)*Z,0);ground();}long sweep=0;// cells of the starting space on standard input; one sweep is one try for each cell wanted
    for(;sweep<long(a["warm"]);sweep++){double x=0,y=0;for(int i=0;i<T3;i++){step();x+=C.size();y+=S.size();}double g=sweep<a["warm"]/2?.2:.04;mu=max(-60.,min(60.,mu+g*eps*(x/T3-T3)));nu=max(-60.,min(60.,nu+g*del*(y/T3-T0)));}audit();// the two prices are tuned until the counts wanted are the usual ones, and are then left alone
    for(int k=0;k<int(a["readings"]);k++){for(int s=0;s<int(a["every"]);s++)for(int i=0;i<T3;i++)step();long more=0;while(int(C.size())!=T3||int(S.size())!=T0){step();if(++more>long(a["wait"]))return fprintf(stderr,"target not reached: %zu cells, %zu sites, prices %.2f %.2f\n",C.size(),S.size(),mu,nu),4;}show();}// only spaces with exactly the counts asked for are kept
    audit();fprintf(stderr,"moves %ld %ld %ld %ld, prices %.3f %.3f\n",done[0],done[1],done[2],done[3],mu,nu);}
