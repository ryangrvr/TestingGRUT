// Ties on a grid of L^d places that closes on itself, or on n places all in contact (d = 0, L = n). A place holds if it has a tie. No ties close a loop.
// Arguments: d L w how start warm-up readings gap seed. w: what a tie counts, 1 in the rule.
//   how 0: the rule itself, a tie is made or undone only if one of its two places has no other tie. how 1: any tie is undone, and made if it closes no loop. Both leave every forest equally often (at w = 1); the second forgets its beginning faster
//   start 0: blank, 1: one tree over everything
// Output: share that holds, share of the largest tree, trees per place, share of blank worlds, and the chance that two places r apart along an axis are in one tree, r = 1..L/2
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <algorithm>
using namespace std;static uint64_t z;static uint64_t R(){z^=z<<13;z^=z>>7;z^=z<<17;return z;}static double U(){return (R()>>11)*0x1p-53;}
struct N{int c[2],p;bool f;};static vector<N> T;static vector<int> sk;// which places hang together, kept while ties come and go (link-cut trees)
static bool top(int x){int p=T[x].p;return p<0||(T[p].c[0]!=x&&T[p].c[1]!=x);}static void push(int x){if(T[x].f){swap(T[x].c[0],T[x].c[1]);for(int k:T[x].c)if(k>=0)T[k].f^=1;T[x].f=false;}}
static void rot(int x){int p=T[x].p,g=T[p].p,d=T[p].c[1]==x,b=T[x].c[!d];if(!top(p))T[g].c[T[g].c[1]==p]=x;T[x].p=g;T[p].c[d]=b;if(b>=0)T[b].p=p;T[x].c[!d]=p;T[p].p=x;}
static void splay(int x){sk.clear();int y=x;sk.push_back(y);while(!top(y))sk.push_back(y=T[y].p);for(size_t i=sk.size();i--;)push(sk[i]);while(!top(x)){int p=T[x].p;if(!top(p)){int g=T[p].p;rot((T[p].c[0]==x)==(T[g].c[0]==p)?p:x);}rot(x);}}
static void access(int x){int l=-1;for(int y=x;y>=0;y=T[y].p){splay(y);T[y].c[1]=l;l=y;}splay(x);}static void root(int x){access(x);T[x].f^=1;push(x);}
static int head(int x){access(x);while(push(x),T[x].c[0]>=0)x=T[x].c[0];splay(x);return x;}
int main(int c,char**v){int d=atoi(v[1]),L=atoi(v[2]);double w=atof(v[3]);int how=atoi(v[4]),one=atoi(v[5]);long warm=atol(v[6]),K=atol(v[7]),gap=atol(v[8]);z=strtoull(v[9],0,10)*0x9E3779B97F4A7C15ull+88172645463325252ull;for(int i=0;i<50;i++)R();
    int n=1;for(int k=0;k<d;k++)n*=L;vector<pair<int,int>> E;if(!d){n=L;for(int i=0;i<n;i++)for(int j=0;j<i;j++)E.push_back({i,j});}else for(int i=0;i<n;i++){int s=1;for(int k=0;k<d;k++,s*=L){int x=i/s%L;E.push_back({i,i-x*s+(x+1)%L*s});}}
    size_t M=E.size();vector<char> on(M,0);vector<int> t(n,0);T.assign(n,{{-1,-1},-1,false});vector<vector<pair<int,int>>> nb(n);for(size_t e=0;e<M;e++){nb[E[e].first].push_back({E[e].second,int(e)});nb[E[e].second].push_back({E[e].first,int(e)});}
    auto tie=[&](size_t e){on[e]=1;t[E[e].first]++;t[E[e].second]++;if(how){root(E[e].first);T[E[e].first].p=E[e].second;}};auto untie=[&](size_t e){on[e]=0;t[E[e].first]--;t[E[e].second]--;if(how){root(E[e].first);access(E[e].second);int y=E[e].second;T[T[y].c[0]].p=-1;T[y].c[0]=-1;}};
    if(one){vector<char> seen(n,0);vector<int> q{0};seen[0]=1;for(size_t h=0;h<q.size();h++){int i=q[h];size_t k0=R()%nb[i].size();for(size_t k=0;k<nb[i].size();k++){auto y=nb[i][(k+k0)%nb[i].size()];if(!seen[y.first]){seen[y.first]=1;tie(y.second);q.push_back(y.first);}}}}
    double a=w>=1?1:w,b=w>=1?1/w:1,pa=w/(1+w);auto sweep=[&](long m){for(size_t k=m*M;k--;){size_t e=R()%M;int x=E[e].first,y=E[e].second;if(!how){if(on[e]){if((t[x]==1||t[y]==1)&&U()<b)untie(e);}else if((!t[x]||!t[y])&&U()<a)tie(e);}
        else if(on[e]){if(U()>=pa)untie(e);}else if(U()<pa){if(!t[x]||!t[y]||head(x)!=head(y))tie(e);}}};
    sweep(warm);double hold=0,big=0,trees=0,blank=0;vector<double> Ch(d?L/2+1:1,0);vector<int> id(n),q;
    for(long k=0;k<K;k++){sweep(gap);fill(id.begin(),id.end(),-1);int h=0,m=0,g=0;for(int i=0;i<n;i++)if(t[i]&&id[i]<0){q.assign(1,i);id[i]=g;for(size_t u=0;u<q.size();u++)for(auto&y:nb[q[u]])if(on[y.second]&&id[y.first]<0){id[y.first]=g;q.push_back(y.first);}g++;h+=q.size();m=max(m,int(q.size()));}
        hold+=double(h)/n;big+=double(m)/n;trees+=double(g)/n;blank+=!h;if(d)for(int r=1;r<=L/2;r++){long s=0;int st=1;for(int a=0;a<d;a++,st*=L)for(int i=0;i<n;i++)if(id[i]>=0){int x=i/st%L;s+=id[i-x*st+(x+r)%L*st]==id[i];}Ch[r]+=double(s)/n/d;}}
    printf("%g %g %g %g",hold/K,big/K,trees/K,blank/K);for(size_t r=1;r<Ch.size();r++)printf(" %.8g",Ch[r]/K);printf("\n");}
