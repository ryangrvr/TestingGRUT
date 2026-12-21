#define GRUT_ROTOR_CHECK
#include "rotor.cpp"
#include <random>
int main(int argc,char**argv){
    assert(argc==2);
    Rotor a(argv[1],256);
    mt19937 engine(293);uniform_real_distribution<double> rnd(-1,1);
    Vec v(a.N),x(a.m);
    for(int i=0;i<a.N;i++){v[i]=rnd(engine);a.p[i]=.3*rnd(engine);}
    for(int j=0;j<a.m;j++){a.u[j].side=0;a.u[j].x=.47;x[j]=rnd(engine);}
    a.force(false);double E=a.wave();Vec phase=a.p,ref=a.K;
    double charge=0,g=0,u=0;
    for(int i=0;i<a.N;i++){charge+=a.K[i];g+=v[i]*a.K[i];}
    for(int j=0;j<a.m;j++)u-=a.u[j].F*x[j];
    auto eval=[&](double p,double q){
        for(int i=0;i<a.N;i++)a.p[i]=phase[i]+p*v[i];
        for(int j=0;j<a.m;j++)a.u[j].x=.47+q*x[j];
        a.force(false);return a.wave();
    };
    double h=1.e-4;
    auto slope=[&](double p,double q){
        return (8*(eval(p*h,q*h)-eval(-p*h,-q*h))-(eval(p*2*h,q*2*h)-eval(-p*2*h,-q*2*h)))/(12*h);
    };
    double dp=abs(slope(1,0)-g),dx=abs(slope(0,1)-u);
    eval(0,0);for(int i=0;i<a.N;i++)a.p[i]+=1.41+2*pi*((i%5)-2);
    a.force(false);double e=abs(a.wave()-E),f=0;
    for(int i=0;i<a.N;i++)f=max(f,abs(a.K[i]-ref[i]));
    cout<<setprecision(16)<<"field "<<dp<<" pilot "<<dx<<" symmetry "<<e<<" force "<<f<<" charge "<<charge<<endl;
    assert(max(dp,dx)<5.e-7 && abs(charge)<1.e-10 && max(e,f)<1.e-10);
}
