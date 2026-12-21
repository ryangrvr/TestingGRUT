#define EVEN_CHECK
#include "parity.cpp"
#include <set>
void gradients(Even &a){
    mt19937 random(169);uniform_real_distribution<double> f(-1,1);
    Vec q(a.N),v(a.N),dx(a.m);
    for(int k=0;k<a.N;k++){q[k]=.3*f(random);v[k]=f(random);}
    for(int e=0;e<a.m;e++){dx[e]=.4*f(random);a.u[e].side=0;}
    auto potential=[&](double s,double r){
        for(int k=0;k<a.N;k++)a.p[k]=q[k]+s*v[k];
        for(int e=0;e<a.m;e++)a.u[e].x=.41+r*dx[e];
        a.force(false);return a.V;
    };
    potential(0,0);
    double grad=0,x=0,sum=0;
    for(int k=0;k<a.N;k++){grad+=v[k]*a.K[k];if(k<a.relative)sum+=a.K[k];}
    for(int e=0;e<a.m;e++)x-=a.u[e].F*dx[e];
    auto slope=[&](double s,double r){
        double h=.001;
        return (8*(potential(h*s,h*r)-potential(-h*s,-h*r))-
                 potential(2*h*s,2*h*r)+potential(-2*h*s,-2*h*r))/(12*h);
    };
    double u=abs(grad-slope(1,0)),w=abs(x-slope(0,1));
    cout<<setprecision(16)<<a.law<<" "<<u<<" "<<w<<" "<<abs(sum)<<endl;
    assert(u<5.e-6&&w<5.e-6&&abs(sum)<1.e-8);
}
void through(Even &a,string file){
    vector<int> full(a.m),at(a.m);
    ofstream out(file+".txt"),fields(file+".y",ios::binary),masks(file+".x",ios::binary);
    out<<setprecision(17);
    auto area=[](double t){t/=5;return t-sin(2*pi*t)/(2*pi);};
    a.force(true);double origin=a.wave()+a.pilot();
    double alt=0,drive=0,source_work=0,old=0;
    for(int k=0;k<900*a.sub;k++){
        if(k<5*a.sub){
            old=a.V;double v=a.amp*(area((k+.5)*a.dt)-area(k*a.dt));
            for(int i=0;i<a.N;i++)a.p[i]+=v*a.drive[i];
            a.force(false);source_work+=a.V-old;
        }
        a.step(k*a.dt);
        for(int e=0;e<a.m;e++)if(a.u[e].side==1&&a.u[e].lower>at[e]){
            full[e]++;at[e]=a.u[e].lower;
        }
        if(k<5*a.sub){
            old=a.V;double v=a.amp*(area((k+1)*a.dt)-area((k+.5)*a.dt));
            for(int i=0;i<a.N;i++)a.p[i]+=v*a.drive[i];
            a.force(false);source_work+=a.V-old;drive=a.wave()+a.pilot()-origin;
        }
        if((k+1)%a.sub==0){
            int j=(k+1)/a.sub;
            if(j>=6&&j<=17)fields.write((const char*)a.readout(),a.n*sizeof(double));
            int turns=0,miss=0,ok=0,absent=0,total=0;Vec x(a.m);
            for(int e=0;e<a.m;e++){
                auto &q=a.u[e];turns+=q.turn>0;miss+=q.topmiss>0;
                absent+=q.side!=1;ok+=full[e]>=5;total+=full[e];x[e]=q.x;
            }
            masks.write((char*)x.data(),a.m*sizeof(double));
            long double Q=0;
            for(int i=0;i<a.relative;i++)Q+=a.P[i];
            double e12=0,e21=0,hd=0;
            for(int i=0;i<a.n;i++){
                double v=a.P[a.relative+i],H=.5*v*v/a.I[i]+a.I[i]*freq2*(1-real(a.A[i]));
                hd+=H;if(a.depth[i]<12)e12+=H;if(a.depth[i]<21)e21+=H;
            }
            for(int r=0;r<a.original;r++){
                auto [i,b,d]=a.edge[r];double H=.25*a.J[r]*norm(a.A[i]-a.A[b]);
                hd+=2*H;e12+=H*((a.depth[i]<12)+(a.depth[b]<12));e21+=H*((a.depth[i]<21)+(a.depth[b]<21));
            }
            out<<j<<" "<<a.wave()+a.pilot()-origin-drive<<" "<<drive<<" "<<Q<<" "<<a.peak<<" "<<a.peakB
               <<" "<<a.transferred<<" "<<turns<<" "<<miss<<" "<<absent<<" "<<ok<<" "<<total
               <<" "<<hd<<" "<<e21<<" "<<e12<<" "<<a.pilot()<<" "<<source_work<<endl;
        }
    }
}
// Invariant sector with the signal at rest. Pilot flight is independent of the heat.
void quiet(Even &a,string file){
    vector<int> full(a.m),at(a.m);Vec x(a.m);
    ofstream out(file+".txt"),masks(file+".x",ios::binary);
    for(int k=0;k<900*a.sub;k++){
        a.fly(k*a.dt);
        for(int e=0;e<a.m;e++)if(a.u[e].side==1&&a.u[e].lower>at[e]){
            full[e]++;at[e]=a.u[e].lower;
        }
        if((k+1)%a.sub==0){
            int turns=0,miss=0,ok=0,total=0;
            for(int e=0;e<a.m;e++){
                auto &q=a.u[e];turns+=q.turn>0;miss+=q.topmiss>0;
                ok+=full[e]>=5;total+=full[e];x[e]=q.x;
            }
            masks.write((char*)x.data(),a.m*sizeof(double));
            out<<(k+1)/a.sub<<" "<<turns<<" "<<miss<<" "<<ok<<" "<<total<<" "<<*min_element(full.begin(),full.end())<<endl;
        }
    }
}
int main(int argc,char**v){
    assert(argc==10||argc==11);
    Even a(v[1],stoi(v[3]),0,argc==11?stoi(v[10]):158608,stod(v[5]));a.law=stoi(v[4]);a.amp*=stod(v[8]);
    string action=v[9];
    if(action=="grad"){a.epsilon=.01;gradients(a);}
    else if(action=="quiet")quiet(a,v[2]);
    else if(action=="long")through(a,v[2]);
    else a.probe(v[2],v[6],stoi(v[7]),action=="pulse");
}
