// Same mechanical events as the parent. Site variables persist throughout.
#define RETURN_WAVE
#include "../autonomous_emergence/return.cpp"
#include <string>
using Vec=vector<double>;
#ifndef READINGS
#define READINGS 12
#endif
struct Path {int e,len,first;double share;};
struct Medium:Sim {
 string mode;
 int sub,launch;double mu,width,ref=0,work=0,clock=0;
 Vec initial,p,q,y,k,k0,b,g,w,d,full,prev,base;
 vector<int> dep,legs,count;
 vector<Path> routes;
 int live_count=0,partial=0,active=0;double upper=0;
 bool finite,shared,schur,standby,driven; double drive_work=0;
 Medium(string root,string source,string id,string m,int steps,double mass,double span,int start):
   Sim((root+"/initial").c_str(),5),mode(m),sub(steps),launch(start),mu(mass),width(span){
   driven=m=="drive";standby=driven||m=="standby"||m=="barekick"||m=="off"||m=="staticline";
   finite=m=="private"||standby;shared=m=="wire"||m=="wire3";
   schur=m=="ideal"||m=="ideal3";
   ifstream in(source+"/paths"+id),bell(source+"/bell"+id),depth(source+"/depth"+id);
   int r,h,v,z;in>>r>>h>>v>>z;assert(r==raw&&h==this->m&&v==n);
   int N=n;count.resize(h);
   while(z--){
      int e,l;in>>e>>l;
      if(standby&&count[e]){for(int j=0,f;j<l;j++)in>>f;continue;}
      count[e]++;
      routes.push_back({e,l,N,0});
      for(int j=0;j<l;j++){int f;in>>f;assert(abs(f)<=raw);legs.push_back(abs(f)-1);}
      if(finite)N+=l-1;
   }
   for(auto &a:routes)a.share=1./count[a.e];
   p.resize(N);q.resize(N);y.resize(N);dep.resize(n);
   for(int i=0;i<n;i++){bell>>p[i];depth>>dep[i];}
   assert(in&&bell&&depth);
   if(standby&&m!="barekick"&&m!="off")for(auto &r:routes){
      auto &e=edges[r.e];
      for(int j=1;j<r.len;j++)p[r.first+j-1]=((r.len-j)*p[e.i]+j*p[e.j])/r.len;
   }
   initial=p;
   k.resize(N,finite?1/mu:1.);k0.resize(n);full.resize(n);
   b.resize(h,1);g.resize(h,1);w.resize(h,1);prev.resize(h);base.resize(n);d.resize(n);
   for(auto &a:edges){full[a.i]++;full[a.j]++;}
   for(int e=0;e<raw;e++){base[edges[e].i]++;base[edges[e].j]++;}
   for(int i=0;i<n;i++)k0[i]=pressure(full[i]);
 }
 static double pressure(double v){double f=54/(60-v);return v/6*f*f;}
 static double sq(double a){return a*a;}
 double chain(const Path &r)const{
    auto &a=edges[r.e];double x=p[a.i],s=0;
    for(int j=r.first;j<r.first+r.len-1;j++){s+=sq(p[j]-x);x=p[j];}
    return sq(p[a.j]-x)+s;
 }
 void set(I tick,bool backwards=false){
    run(tick,backwards);
    double total=raw;d=base;active=0;live_count=0;partial=0;upper=0;
    for(int e=raw;e<m;e++){
       auto &f0=f[e];double t=f0.s==HIGH?1.:0.;
       if(f0.s==UP||f0.s==DOWN){
          double u=double(f0.next-tick)/duration(e,f0.s);
          if(f0.s==UP)u=1-u;
          // Parent progress and optional angular interpolation are distinct.
          if(finite||shared||schur){
             u=clamp(.5+(u-.5)/width,0.,1.);
             t=sq(sin(acos(-1.)*.5*u));
          }else t=.5*u*(1+u);
       }
       if(standby){
          if(mode=="staticline")t=1;
          live_count+=(t<1);partial+=(t>0&&t<1);
          if(mode!="off")t*=.875;
       }
       b[e]=t;total+=t;
       d[edges[e].i]+=t;d[edges[e].j]+=t;
       active+=t<1;
    }
    double mean=total/m;
    for(int i=0;i<n;i++){
       double u=k0[i];
       if(mode=="native"||mode=="X")u=pressure(d[i]);
       if(mode=="park")u*=d[i]/full[i];
       if(mode=="uniform")u*=mean;
       work+=(u-k[i])*q[i]*q[i];k[i]=u;
    }
    g=b;
    if(mode=="frozen"||mode=="X")fill(g.begin(),g.end(),1.);
    if(mode=="uniform")fill(g.begin(),g.end(),mean);
    if(shared||schur){
       int offset=0;
       for(auto &r:routes){
          double h=(1-b[r.e])*r.share;
          if(h!=0 && (r.len==3||(mode!="ideal3"&&mode!="wire3"))){
             if(shared)for(int j=0;j<r.len;j++)g[legs[offset+j]]+=r.len*h;
             else g[r.e]+=h; // exact Schur complement of a private massless chain
          }
          offset+=r.len;
       }
    }
    for(int e=0;e<m;e++)if(w[e]!=g[e]){
       auto &a=edges[e];work+=(g[e]-w[e])*sq(p[a.i]-p[a.j]);
    }
    if(finite)for(auto &r:routes){
       double a=(1-b[r.e])*r.share*r.len;
       if(a!=prev[r.e]*r.share*r.len)work+=(a-prev[r.e]*r.share*r.len)*chain(r);
    }
    for(int e=raw;e<m;++e)prev[e]=1-b[e];
    w=g;
    if(mode=="uniform")upper=mean;else upper=1;
 }
 inline void link(int i,int j,double a){
    double z=a*(p[i]-p[j]);y[i]+=z;y[j]-=z;
 }
 void lap(){
    fill(y.begin(),y.end(),0);
    for(int e=0;e<m;e++)link(edges[e].i,edges[e].j,w[e]);
    if(finite&&active)for(auto &r:routes)if(b[r.e]!=1){
       auto &a=edges[r.e];int i=a.i;
       double c=(1-b[r.e])*r.share*r.len;
       for(int j=r.first;j<r.first+r.len-1;j++){link(i,j,c);i=j;}
       link(i,a.j,c);
    }
 }
 double energy(){
    double E=0;for(size_t i=0;i<p.size();i++)E+=p[i]*y[i]+k[i]*q[i]*q[i];
    return E;
 }
 void diagnose(int s,ofstream &out){
    lap();out.write((char*)y.data(),n*sizeof(double));
    long double mass=0;for(double z:q)mass+=z;
    double E=energy();
    cout<<s<<" "<<clock<<" "<<(standby?live_count:active)<<" "<<(E-ref)/ref<<" "<<work/ref<<" "<<(E-ref-work)/ref<<" "<<double(mass);
    // Three local axial proxies on fully coordinated receivers. For a
    // finite private line this is only its zero-frequency terminal limit.
    for(int radius:{1,12,21}){
       int cnt=0,zero=0;double dc=0,dz=0,mc=0,mz=0;
       for(int i=0;i<n;i++)if(dep[i]>=radius){
          for(int a=0;a<6;a+=2){
             int e=ports[i][a],f=ports[i][a+1];assert(e>=0&&f>=0);
             double Y=finite?1.:.5*(w[e]+w[f]);
             double x=k[i]/k0[i];cnt++;
             double c=sqrt(x*Y);dc+=sq(c-1);mc=max(mc,abs(c-1));
             if(Y==0){zero++;continue;}
             double z=sqrt(x/Y);dz+=sq(z-1);mz=max(mz,abs(z-1));
          }
       }
       cout<<" "<<cnt<<" "<<zero<<" "<<sqrt(dc/cnt)<<" "<<sqrt(dz/max(1,cnt-zero))<<" "<<mc<<" "<<mz;
    }
    if(driven)cout<<" "<<drive_work/ref<<" "<<(E-drive_work-work)/ref;
    cout<<endl;
 }
 void drive(double pulse){
    // At fixed graph and density, measure only the work of the source.
    // It directly changes p at real vertices only.
    if(pulse==0)return;
    lap();double prior=energy();
    for(int i=0;i<n;i++)p[i]+=pulse*initial[i];
    lap();drive_work+=energy()-prior;
 }
 void go(ofstream &out){
    set(launch*unit);work=0;lap();ref=energy();if(driven)fill(p.begin(),p.end(),0.);
    double dt=1./sub,c=sqrt(1.5)/27;
    for(int s=1;s<=READINGS*sub;s++){
       set(launch*unit+llround((s-.5)*dt*unit/c));clock+=upper*dt;
       auto area=[](double t){return t-sin(2*acos(-1.)*t)/(2*acos(-1.));};
       if(driven&&s<=sub)drive(area((s-.5)*dt)-area((s-1)*dt));
       for(size_t i=0;i<p.size();i++)p[i]-=.5*dt*k[i]*q[i];
       lap();
       for(size_t i=0;i<p.size();i++){q[i]+=dt*y[i];p[i]-=.5*dt*k[i]*q[i];}
       if(driven&&s<=sub)drive(area(s*dt)-area((s-.5)*dt));
       if(s%sub==0){set(launch*unit+llround(s*dt*unit/c));diagnose(s/sub,out);}
    }
 }
};
#ifndef SPEED_TEST
int main(int argc,char**argv){
   assert(argc==10);cout<<setprecision(17);
   Medium x(argv[1],argv[2],argv[3],argv[4],stoi(argv[5]),stod(argv[6]),stod(argv[7]),stoi(argv[8]));
   ofstream out(argv[9],ios::binary);x.go(out);
}
#endif
