// Closed zero-flux invariant subspace, held shear. No chemical potential imposed.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>
using namespace std;
using Vec=vector<double>;
struct Edge {int i,j,votes,d;};
struct Graph {
 int n,base,m,count=0,events=0,miss=0,failed=0;
 array<int,8> born;
 vector<array<int,6>> nb;
 vector<int> dep;
 vector<Edge> input,links;
 Vec q,theta,r,p,bank,mid,ma,hx,hy,x,y,onsite,grad,vd;
 double from0=0,from12=0,stored=0,stored12=0,paid=0,excess=0,ref12=0;
 double worst=0,drift=0,nerr=0,localerr=0,minq=30,maxq=30;
 mt19937_64 rng{8457031};
 Graph(const char* path) {
   ifstream f(path); f>>n>>base>>m;for(int &v:born)f>>v;
   nb.resize(n);for(auto &v:nb)v.fill(-1);
   input.resize(m);links.reserve(m);dep.resize(n);
   for(auto &e:input)f>>e.i>>e.j>>e.votes>>e.d;
   for(int &a:dep)f>>a;
   assert(f);
   for(Vec* v:{&q,&theta,&r,&p,&bank,&mid,&ma,&hx,&hy,&x,&y,&onsite,&grad})v->resize(n);
   fill(q.begin(),q.end(),30.);
   vd.resize(m);
 }
 bool witness(const Edge &e){
    for(int h=0;h<6;++h)if(h/2!=e.d){
       int a=nb[e.i][h],b=nb[e.j][h];
       if(a>=0 && b>=0 && nb[a][2*e.d]==b)return true;
    }
    return false;
 }
 double pair_energy(int i,int j) const {
    double a=q[i]/54,b=q[j]/54;
    return a+b-2*sqrt(a*(1-a)*b*(1-b))*cos(theta[i]-theta[j])
             +(q[i]+q[j])/54*(cosh(r[i]-r[j])-1);
 }
 double self(int i) const {return p[i]*p[i]*13.5/q[i]+q[i]/27*(cosh(r[i])-1)+q[i];}
 double weight(int i) const {return dep[i]>=12?1.:0.;}
 array<double,2> change_region(int a,int b,bool new_edge){
   double e=self(a)+self(b),z=self(a)*weight(a)+self(b)*weight(b);
   for(int i:{a,b})for(int j:nb[i])if(j>=0){
     double h=pair_energy(i,j);e+=h;z+=.5*(weight(i)+weight(j))*h;
   }
   if(new_edge){double h=pair_energy(a,b);e+=h;z+=.5*(weight(a)+weight(b))*h;}
   return {e,z};
 }
 void add(int k,bool assembly){
   const auto &e=input[k];int a=e.i,b=e.j;
   assert(nb[a][2*e.d]<0 && nb[b][2*e.d+1]<0);
   int s1=1,s2=1; if(!assembly){s1=(rng()&1)?1:-1;s2=(rng()&1)?1:-1;}
   if(!assembly&&!witness(e)){++miss;return;}
   if(min(q[a],q[b])<=.5){++failed;assert(!assembly);return;}
   auto before=change_region(a,b,false);
   q[a]-=.5;q[b]-=.5;
   double release=before[0]-change_region(a,b,true)[0];
   if(release<0){q[a]+=.5;q[b]+=.5;++failed;assert(!assembly);return;}
   if(assembly){bank[a]+=.5*release;bank[b]+=.5*release;from0+=release;}
   else {
      for(int i:{a,b}){
         double psq=p[i]*p[i]+(q[i]/27)*release;
         p[i]=(i==a?s1:s2)*sqrt(psq);
      }
      auto after=change_region(a,b,true);
      localerr=max(localerr,abs(after[0]-before[0]));
      from12+=after[1]-before[1];paid+=release;events++;
   }
   nb[a][2*e.d]=b;nb[b][2*e.d+1]=a;links.push_back(e);count++;
 }
 // T = sum p_r^2 / (2 nu) also shifts the carrier phase.
 void kinetic(double t) {
    for(int i=0;i<n;++i){
       double u=27*p[i]/q[i];r[i]+=t*u;theta[i]-=t*u*u/54;
    }
 }
 void potential(double dt) {
    for(int i=0;i<n;++i){onsite[i]=2*(cosh(r[i])-1);mid[i]=q[i];ma[i]=theta[i];}
    for(int e=0;e<count;++e){
       int i=links[e].i,j=links[e].j;
       double h=cosh(r[i]-r[j])-1;
       onsite[i]+=1+h;onsite[j]+=1+h;
    }
    // Implicit midpoint for the remaining Hamiltonian at fixed r.
    for(int it=0;it<12;++it){
       for(int i=0;i<n;++i){
          double f=mid[i]/54;assert(f>0&&f<1);
          double s=sqrt(f*(1-f));x[i]=s*cos(ma[i]);y[i]=s*sin(ma[i]);
          hx[i]=hy[i]=0.;
       }
       for(const auto &e:links){
          hx[e.i]+=x[e.j];hx[e.j]+=x[e.i];
          hy[e.i]+=y[e.j];hy[e.j]+=y[e.i];
       }
       double err=0;
       for(int i=0;i<n;++i){
          double f=mid[i]/54;
          double u=q[i]-dt*(y[i]*hx[i]-x[i]*hy[i]);
          double v=theta[i]+dt/108*(onsite[i]-(1-2*f)/(f*(1-f))*(x[i]*hx[i]+y[i]*hy[i]));
          err=max(err,max(abs(u-mid[i]),abs(v-ma[i])));mid[i]=u;ma[i]=v;
       }
       if(err<4.e-13){worst=max(worst,err);break;}
       assert(it<11);
    }
    for(int i=0;i<n;++i){
       q[i]=2*mid[i]-q[i];theta[i]=2*ma[i]-theta[i];
       minq=min(minq,q[i]);maxq=max(maxq,q[i]);
       grad[i]=(mid[i]/27)*sinh(r[i]);
    }
    for(const auto &e:links){
       int i=e.i,j=e.j;double g=(mid[i]+mid[j])/54*sinh(r[i]-r[j]);
       grad[i]+=g;grad[j]-=g;
    }
    for(int i=0;i<n;++i)p[i]-=dt*grad[i];
 }
 void step(double t){
   const double a=1/(2-cbrt(2.)),b=1-2*a;
   kinetic(a*t/2);potential(a*t);kinetic((a+b)*t/2);potential(b*t);
   kinetic((a+b)*t/2);potential(a*t);kinetic(a*t/2);
 }
 void release(bool hot){
   for(int i=0;i<n;++i){
     double s=(rng()&1)?1:-1;
     if(hot)p[i]=s*sqrt(2*bank[i]*q[i]/27);
     else{stored+=bank[i];stored12+=weight(i)*bank[i];}
   }
 }
 void output(int time,ofstream &snap){
    long double E=stored,N=count,Z=stored12,H=0,R=0;int k=0;
    for(int i=0;i<n;++i){
       E+=self(i);N+=q[i];Z+=weight(i)*self(i);
       H+=self(i)-q[i];
       if(dep[i]>=21){R+=r[i]*r[i];++k;}
    }
    for(const auto &e:links){
       double h=pair_energy(e.i,e.j);
       E+=h;Z+=.5*(weight(e.i)+weight(e.j))*h;
    }
    if(time==0)ref12=Z;
    double de=double(E)-30.*n;
    drift=max(drift,abs(de));nerr=max(nerr,abs(double(N)-30.*n));
    cout<<time<<" "<<count<<" "<<events<<" "<<failed<<" "<<miss<<" "<<paid<<" "
        <<double(E)<<" "<<de<<" "<<double(N)<<" "<<double(H)<<" "<<sqrt(double(R)/max(1,k))
        <<" "<<ref12+from12-double(Z)<<" "<<from12<<" "<<double(Z)<<" "
        <<minq<<" "<<maxq<<" "<<localerr<<" "<<worst<<" "<<from0<<" "<<stored<<endl;
    if(time>=28)snap.write((char*)r.data(),n*sizeof(double));
 }
};
#ifndef GRUT_FLUX_DRIVER
int main(int argc,char**argv) {
 assert(argc==5);
 Graph g(argv[1]);bool hot=stoi(argv[2]);int sub=stoi(argv[3]);ofstream z(argv[4],ios::binary);
 cout<<setprecision(17);
 for(int i=0;i<g.base;++i)g.add(i,true);
 g.release(hot);
 int next=g.base;
 for(int t=0;t<=32;++t){
    g.output(t,z);if(t==32)break;
    if(t<8)for(int j=0;j<g.born[t];++j)g.add(next++,false);
    for(int j=0;j<sub;++j)g.step(1./sub);
 }
 assert(next==g.m);
 for(auto &e:g.links){z.write((char*)&e.i,sizeof(int));z.write((char*)&e.j,sizeof(int));}
}
#endif
