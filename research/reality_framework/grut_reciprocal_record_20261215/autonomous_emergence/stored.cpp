// Coherent spins and the exact derivative of the midpoint update.
// A link retains its own binding surplus. No magnetic source or site bias.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <vector>
using namespace std;
struct S { double x=0,y=0,z=0,a=0,b=0,c=0; };
struct Edge {int i,j,marks,d;};
struct Model {
 int n,b,m,N=0;array<int,8> votes;
 vector<Edge> link;
 vector<array<int,6>> nb;
 vector<int> deg,depth;
 vector<double> bell,cold,reserve;
 vector<S> s,mid,h;
 double drift=0,leak=0,lenerr=0,dtol=0,least=30,most=30;
 Model(const char *input,const char *init){
    ifstream f(input);f>>n>>b>>m;
    for(int &a:votes)f>>a;
    link.resize(m);for(auto &e:link)f>>e.i>>e.j>>e.marks>>e.d;
    depth.resize(n);for(int &a:depth)f>>a;
    nb.resize(n);for(auto &a:nb)a.fill(-1);
    deg.resize(n);s.resize(n);h.resize(n);mid.resize(n);
    bell.resize(n);cold.resize(n);ifstream z(init);
    for(int i=0;i<n;++i){
       z>>bell[i]>>cold[i];double a=30./54;
       s[i]={sqrt(a*(1-a)),0,a-.5};
    }
    assert(f&&z);
 }
 double pairwork(int i,int j){
   auto &a=s[i];auto &b=s[j];
   return 1+a.z+b.z-2*(a.x*b.x+a.y*b.y);
 }
 void admit(bool repair){
   auto e=link[N];int a=e.i,b=e.j,d=e.d;
   assert(nb[a][2*d]==-1&&nb[b][2*d+1]==-1);
   if(repair){
     bool ok=false;
     for(int r=0;r<6;++r)if(r/2!=d){
        int i=nb[a][r],j=nb[b][r];
        if(i>=0&&j>=0&&nb[i][2*d]==j)ok=true;
     }
     assert(ok);
   }
   double deposit=1;
   for(int i:{a,b}){
     auto &v=s[i];
     for(int j:nb[i])if(j>=0)deposit+=pairwork(i,j);
     v.z-=.5/54;
     assert(abs(v.z)<.5);
     double factor=sqrt((.25-v.z*v.z)/(v.x*v.x+v.y*v.y));
     v.x*=factor;v.y*=factor;
     for(int j:nb[i])if(j>=0)deposit-=pairwork(i,j);
   }
   deposit-=pairwork(a,b);
   // Any refused proposal would invalidate the assumption of a full topology.
   if(deposit<0||deposit>1){cerr<<"deposit rejected "<<N<<" "<<deposit<<endl;abort();}
   reserve.push_back(deposit);N++;
   nb[a][2*d]=b;nb[b][2*d+1]=a;deg[a]++;deg[b]++;
 }
 void field(const vector<S> &a){
   fill(h.begin(),h.end(),S{});
   for(int k=0;k<N;++k){
     int i=link[k].i,j=link[k].j;
     S &v=h[i],&w=h[j];const S &u=a[i],&r=a[j];
     v.x-=2*r.x;v.y-=2*r.y;w.x-=2*u.x;w.y-=2*u.y;
     v.a-=2*r.a;v.b-=2*r.b;w.a-=2*u.a;w.b-=2*u.b;
   }
 }
 S rate(int i,const S &v){
   const S &w=h[i];double d=deg[i];
   return {w.y*v.z-d*v.y,d*v.x-w.x*v.z,w.x*v.y-w.y*v.x,
      w.b*v.z+w.y*v.c-d*v.b,d*v.a-w.a*v.z-w.x*v.c,
      w.a*v.y+w.x*v.b-w.b*v.x-w.y*v.a};
 }
 void step(double dt){
    mid=s;double k=dt/108;
    for(int it=0;it<20;++it){
       field(mid);double err=0;
       for(int i=0;i<n;++i){
          auto &v=mid[i];auto u=rate(i,v);
#define UPDATE(t) {double a=s[i].t+k*u.t;err=max(err,abs(a-v.t));v.t=a;}
          UPDATE(x) UPDATE(y) UPDATE(z) UPDATE(a) UPDATE(b) UPDATE(c)
#undef UPDATE
       }
       if(err<1.e-13){dtol=max(dtol,err);break;}
       assert(it<19);
    }
    for(int i=0;i<n;++i){
       S &v=s[i];S u=mid[i];
       v={2*u.x-v.x,2*u.y-v.y,2*u.z-v.z,2*u.a-v.a,2*u.b-v.b,2*u.c-v.c};
       least=min(least,54*(.5+v.z));most=max(most,54*(.5+v.z));
    }
 }
 void run(double length,int sub){
    int count=int(ceil(length*sub));
    for(int k=0;k<count;++k)step(length/count);
 }
 double inspect(double time){
    long double number=N,energy=0,store=0,sum=0,ss=0,flow=0,all=0;int core=0;
    for(int i=0;i<n;++i){
       auto &v=s[i];double q=(v.z+.5)*54;
       number+=q;energy+=q;all+=(q-cold[i])*(q-cold[i]);
       lenerr=max(lenerr,abs(v.x*v.x+v.y*v.y+v.z*v.z-.25));
       if(depth[i]>=21){core++;sum+=q;ss+=(q-cold[i])*(q-cold[i]);}
    }
    for(int k=0;k<N;++k){
       int i=link[k].i,j=link[k].j;auto &v=s[i];auto &w=s[j];
       energy+=pairwork(i,j);store+=reserve[k];
       double I=2*(v.x*w.y-v.y*w.x);flow+=I*I;
    }
    drift=max(drift,abs(double(energy+store)-30*n)/(30*n));
    leak=max(leak,abs(double(number)-30*n)/(30*n));
    cout<<time<<" "<<N<<" "<<double(store)<<" "<<*min_element(reserve.begin(),reserve.end())<<" "
        <<*max_element(reserve.begin(),reserve.end())<<" "<<double(sum/core)<<" "<<sqrt(double(ss/core))
        <<" "<<sqrt(double(all/n))<<" "<<sqrt(double(flow/N))<<" "<<drift<<" "<<leak<<" "
        <<lenerr<<" "<<least<<" "<<most<<" "<<dtol<<endl;
    return double(sum/core)/54;
 }
 void pulse(int start,int sub,ofstream &out){
   double f=inspect(start),speed=sqrt(6*f*(1-f))/27;
   for(int i=0;i<n;++i){
      auto &v=s[i];v.a=bell[i]*v.y/27;v.b=-bell[i]*v.x/27;v.c=0;
   }
   vector<double> signal(n);
   for(int t=1;t<=12;++t){
     run(1/speed,sub);field(s);
     for(int i=0;i<n;++i)signal[i]=rate(i,s[i]).c/27;
     out.write((char*)signal.data(),n*sizeof(double));
     inspect(start+t/speed);
   }
   if(start==32){assert(start+12/speed<320);run(320-start-12/speed,sub);}
 }
};
int main(int argc,char** argv){
   assert(argc==5);Model z(argv[1],argv[2]);int sub=stoi(argv[3]);
   ofstream out(argv[4],ios::binary);cout<<setprecision(17);
   for(int k=0;k<z.b;++k)z.admit(false);
   z.inspect(0);
   for(int t=0;t<8;++t){
     for(int j=0;j<z.votes[t];++j)z.admit(true);
     z.run(1,sub);z.inspect(t+1);
   }
   assert(z.N==z.m);z.run(24,sub);z.pulse(32,sub,out);z.pulse(320,sub,out);
}
