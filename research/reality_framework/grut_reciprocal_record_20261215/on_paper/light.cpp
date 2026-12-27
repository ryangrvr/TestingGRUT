// Give and receive with its steps as amplitudes: H = sum over rings that can turn of (cost - turn the ring round). A ring of walls around a link can turn if every cell on it passes on to the next.
// Exact in imaginary time. The history, `beta` long, slides like a snake: a piece is taken off at one end and a new one is grown at the other. At both ends every state counts the same.
// Several histories run side by side, each at its own cost from the list, and neighbours may trade places. So none stays trapped.
// light beta piece settle moves every bins seed step cost [cost ...] < rings, start, modes, family of each mode      costs from high to low; `moves` for each history
// For each bin and cost: "g cost energy, turns in a unit of time (both in the middle half), then for each family how a mode at one time goes with itself at another", averaged over the family: all pairs of times 0, step, 2 step ... beta, upper half
// At the end, for each cost: "m cost share of moves taken, share of trades taken, then the usual state of each wall half way". "trips n": how often a history went from the first cost to the last and back
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <deque>
#include <random>
using namespace std;typedef double d;
int R,W,M;vector<vector<int>> rw,rs,of,os_;
struct S{vector<signed char> s;vector<int> c,L,at;// walls; how far each ring is from turning; those that can turn, and where they stand
 bool can(int p){return abs(c[p])==(int)rw[p].size();}void put(int p){bool y=can(p),x=at[p]>=0;if(y&&!x){at[p]=L.size();L.push_back(p);}else if(!y&&x){int q=L.back();L[at[p]]=q;at[q]=at[p];L.pop_back();at[p]=-1;}}
 void init(const vector<int>&a){s.assign(a.begin(),a.end());c.assign(R,0);at.assign(R,-1);L.clear();for(int p=0;p<R;p++){for(size_t i=0;i<rw[p].size();i++)c[p]+=rs[p][i]*s[rw[p][i]];put(p);}}
 void turn(int p){for(int w:rw[p]){s[w]=-s[w];for(size_t j=0;j<of[w].size();j++)c[of[w][j]]+=2*os_[w][j]*s[w];}for(int w:rw[p])for(int q:of[w])put(q);}};
struct P{vector<int> e;d n;};// the rings that turned in a piece, in order of time, and the time times the number that could
struct Snake{S a,b;deque<P> path;int dir=1;d sum=0;int half=0;};
int main(int c,char**v){d beta=atof(v[1]),del=atof(v[2]);long settle=atol(v[3]),moves=atol(v[4]);int every=atoi(v[5]),bins=atoi(v[6]);mt19937_64 g(atol(v[7])*7919+3);d step=atof(v[8]);vector<d> V;for(int i=9;i<c;i++)V.push_back(atof(v[i]));int K=V.size();uniform_real_distribution<d> U(0,1);
 if(scanf("%d %d %d",&R,&W,&M)!=3)return 1;rw.resize(R);rs.resize(R);of.resize(W);os_.resize(W);for(int p=0;p<R;p++){int k;if(scanf("%d",&k)!=1)return 1;rw[p].resize(k);rs[p].resize(k);for(int i=0;i<k;i++){if(scanf("%d %d",&rw[p][i],&rs[p][i])!=2)return 1;of[rw[p][i]].push_back(p);os_[rw[p][i]].push_back(rs[p][i]);}}
 vector<int> s0(W);for(int&x:s0)if(scanf("%d",&x)!=1)return 1;vector<float> A((size_t)W*M),B((size_t)R*M,0);for(int m=0;m<M;m++)for(int w=0;w<W;w++)if(scanf("%f",&A[(size_t)w*M+m])!=1)return 1;vector<int> fam(M);int Fs=0;for(int&x:fam){if(scanf("%d",&x)!=1)return 1;Fs=max(Fs,x+1);}vector<d> many(Fs,0);for(int x:fam)many[x]++;for(int p=0;p<R;p++)for(size_t i=0;i<rw[p].size();i++)for(int m=0;m<M;m++)B[(size_t)p*M+m]+=rs[p][i]*A[(size_t)rw[p][i]*M+m];
 auto grow=[&](S&z,P&q){q.e.clear();q.n=0;d t=0;for(;;){int n=z.L.size();d h=n?-log(1-U(g))/n:1e9;if(t+h>=del){q.n+=n*(del-t);break;}t+=h;q.n+=n*h;int p=z.L[g()%n];z.turn(p);q.e.push_back(p);}};
 int per=(int)lround(step/del),N=(int)lround(beta/del),J=(N/per)+1,first=J/4,last=J-1-first,mid=N/2;P q;
 vector<Snake> X(K);for(auto&x:X){x.a.init(s0);x.b=x.a;for(int i=0;i<N;i++){grow(x.b,q);x.path.push_back(q);x.sum+=q.n;}}
 size_t MM=J*(J+1)/2;vector<vector<d>> G(K,vector<d>(MM*Fs,0)),mean(K,vector<d>(W,0));vector<d> En(K,0),Tu(K,0);vector<long> tot(K,0),ok(K,0),tr(K,0),tk(K,0);long cnt=0,seen=0,trips=0,pb=moves/bins;vector<float> o(M),H((size_t)J*M);vector<signed char> z;X[0].half=1;
 for(long t=-settle;t<moves;t+=every){for(int k=0;k<K;k++){Snake&x=X[k];for(int r=0;r<every;r++){S&y=x.dir>0?x.b:x.a;grow(y,q);P&off=x.dir>0?x.path.front():x.path.back();tot[k]++;
   if(U(g)<exp((1-V[k])*(q.n-off.n))){ok[k]++;x.sum+=q.n-off.n;if(x.dir>0){for(int p:off.e)x.a.turn(p);x.path.pop_front();x.path.push_back(q);}else{for(size_t i=off.e.size();i--;)x.b.turn(off.e[i]);x.path.pop_back();P f=q;f.e.assign(q.e.rbegin(),q.e.rend());x.path.push_front(f);}}
   else{for(size_t i=q.e.size();i--;)y.turn(q.e[i]);x.dir=-x.dir;}}}
  for(int u=0;u<2;u++)for(int k=u;k+1<K;k+=2){tr[k]++;if(U(g)<exp((V[k]-V[k+1])*(X[k].sum-X[k+1].sum))){swap(X[k],X[k+1]);tk[k]++;}}
  if(K>1){if(X[K-1].half==1)X[K-1].half=2;if(X[0].half==2)trips++;X[0].half=1;}
  if(t<0)continue;cnt++;seen++;
  for(int k=0;k<K;k++){Snake&x=X[k];z=x.a.s;fill(o.begin(),o.end(),0.f);for(int w=0;w<W;w++)for(int m=0;m<M;m++)o[m]+=A[(size_t)w*M+m]*z[w];long n=0;d nf=0;
   for(int i=0;i<=N;i++){if(i%per==0)copy(o.begin(),o.end(),H.begin()+(size_t)(i/per)*M);if(i==mid)for(int w=0;w<W;w++)mean[k][w]+=z[w];if(i<N){auto&f=x.path[i];if(i>=first*per&&i<last*per){n+=f.e.size();nf+=f.n;}for(int p:f.e){int r=rs[p][0]*z[rw[p][0]];const float*b=&B[(size_t)p*M];for(int m=0;m<M;m++)o[m]-=2*r*b[m];for(int w:rw[p])z[w]=-z[w];}}}
   d T=(last-first)*step;En[k]+=(V[k]*nf-n)/T;Tu[k]+=n/T;size_t i=0;for(int j=0;j<J;j++)for(int l=j;l<J;l++,i++){float*h=&H[(size_t)j*M],*e=&H[(size_t)l*M];for(int m=0;m<M;m++)G[k][MM*fam[m]+i]+=h[m]*e[m]/many[fam[m]];}}
  if((t+every)/pb>t/pb){for(int k=0;k<K;k++){printf("g %g %.8g %.8g",V[k],En[k]/cnt,Tu[k]/cnt);for(d&x:G[k]){printf(" %.5g",x/cnt);x=0;}printf("\n");En[k]=Tu[k]=0;}fflush(stdout);cnt=0;}}
 for(int k=0;k<K;k++){printf("m %g %.4f %.4f",V[k],(d)ok[k]/tot[k],tr[k]?(d)tk[k]/tr[k]:0.);for(d x:mean[k])printf(" %.4f",x/seen);printf("\n");}printf("trips %ld\n",trips);}
