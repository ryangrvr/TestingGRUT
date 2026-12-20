#define BAND_TEST
#include "speed.cpp"
struct Source: Bounded {
 using Bounded::Bounded;
 void solve(ofstream &out,int T,int lead){
    driven=true;
    double dt=1./sub,c=sqrt(1.5)/27;
    set(launch*unit-llround(lead*unit/c));work=0;lap();ref=energy();fill(p.begin(),p.end(),0.);
    // Exact integral over each half interval. No energy in the line at launch.
    auto area=[T](double t){t/=T;return t-sin(2*acos(-1.)*t)/(2*acos(-1.));};
    for(int s=1;s<=(READINGS+lead)*sub;s++){
       set(launch*unit+llround((s-lead*sub-.5)*dt*unit/c));
       if(s<=sub*T)drive(area((s-.5)*dt)-area((s-1)*dt));
       for(size_t i=0;i<p.size();i++)p[i]-=.5*dt*k[i]*q[i];
       lap();
       for(size_t i=0;i<p.size();i++){q[i]+=dt*y[i];p[i]-=.5*dt*k[i]*q[i];}
       if(s<=sub*T)drive(area(s*dt)-area((s-.5)*dt));
       if(s%sub==0 && s>lead*sub){set(launch*unit+llround((s-lead*sub)*dt*unit/c));diagnose(s/sub-lead,out);}
    }
 }
};
int main(int argc,char**argv){
   assert(argc==9||argc==10);cout<<setprecision(17);
   Source x(argv[1],argv[2],argv[3],argv[4],stoi(argv[5]),1,1,1050);
   if(x.finite)x.charge(stoi(argv[6]));
   ofstream out(argv[7],ios::binary);x.solve(out,stoi(argv[8]),argc==10?stoi(argv[9]):0);
}
