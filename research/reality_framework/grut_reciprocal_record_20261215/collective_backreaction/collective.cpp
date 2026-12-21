// Closed wave and mechanical motion after preparation. Time is in carrier units.
// Split kinetic pilot flight (including the original mechanical potential and gates)
// from spring kicks. An entire step is symmetric, including the order of collisions.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <queue>
#include <vector>
#include <string>
using namespace std;
using Vec=vector<double>;
using Trip=array<int,3>;
constexpr double pi=3.14159265358979323846;
const double scale=sqrt(486.);
template<class T>vector<T> readfile(string file,int n){
    vector<T> data(n);ifstream f(file,ios::binary);
    f.read((char*)data.data(),n*sizeof(T));assert(f);return data;
}
struct Pilot{
    double x=1,v=0,next=0,origin=0,T=0,inv=0,w=.125,F=0;
    int side=1; // 1 on the upper plateau, 0 on the ramp, -1 in the lower chamber
    double first=-1,back=-1,mn=1,peak=0,peakE=0,work=0,abswork=0,margin=1;
    int lower=0,turn=0,topmiss=0,blocked=0,departures=0;
};
struct Path{int i,j,l,start;};
struct World{
    string root;
    int n,raw,m,N,h,seed=0,sub;
    Vec p,P,K,inv,bell,cost,freebank;
    vector<Trip> edge,pos;
    vector<array<int,6>> ports;
    vector<Pilot> u;
    vector<Path> L;
    double peakload=0,minstock=1e20,extra=0,totalcost=0;
    bool fixed=false,mute=false,rev=false;
    double last,dt,anchor=0,energy0=0,drift=0,err0=0,source=0;
    long long events=0;
    World(string z,int resolution,string bank):root(z),sub(resolution){
        dt=1./sub;int stages,E;
        ifstream f(z+"/size");f>>n>>raw>>E>>stages;assert(f);m=E-raw;N=n+stages;
        edge=readfile<Trip>(z+"/edges",E);pos=readfile<Trip>(z+"/points",n);
        auto times=readfile<array<double,4>>(z+"/times",m);
        auto host=readfile<int>(z+"/host",stages),len=readfile<int>(z+"/length",m);
        bell=readfile<double>(z+"/bell",n);ports.resize(n);u.resize(m);
        for(auto &a:ports)a.fill(-1);
        Vec deg(n),mass(N),initial(n);
        for(int e=0;e<E;e++){
            auto [i,j,a]=edge[e];deg[i]++;deg[j]++;
            ports[i][2*a]=ports[j][2*a+1]=e;
        }
        freebank.resize(n);cost.resize(n);
        for(int i=0;i<n;i++){
            double d=deg[i],r=(60-d)/54.;
            mass[i]=initial[i]=6/d*r*r;freebank[i]=30.-d/2;
        }
        int start=n;double earliest=1e10;
        for(int e=0;e<m;e++){
            auto [a,t,org,out]=times[e];auto [i,j,axis]=edge[e+raw];int l=len[e];
            Pilot &q=u[e];q.inv=108/(a*a);q.v=scale/(2*a);q.next=t;q.origin=org;q.T=6*a/scale;
            auto r2=[&](int x){auto [x1,x2,x3]=pos[x];return x1*x1+x2*x2+x3*x3;};
            if(l==3 && min(r2(i),r2(j))<=16 && out<earliest){seed=e;earliest=out;}
            L.push_back({i,j,l,start});
            for(int j=0;j<l-1;j++){
                int a=host[start-n];double unit=initial[a]/freebank[a];
                double mu=bank=="whole"?unit:(bank=="slots"?l*unit/18:l/486.);
                mass[start++]=mu;
                if(bank=="free")extra+=mu;
                else{mass[a]-=mu;cost[a]+=mu/unit;}
            }
        }
        assert(start==N&&earliest<1e9);
        for(int i=0;i<n;i++){
            peakload=max(peakload,cost[i]);minstock=min(minstock,freebank[i]-cost[i]);
            totalcost+=cost[i];
        }
        assert(minstock>=0 && *min_element(mass.begin(),mass.end())>0);
        for(double z:mass)inv.push_back(1/z);
        p.resize(N);P.resize(N);K.resize(N);
    }
    int neighbor(int i,int d)const{
        int k=ports[i][d];if(k<0||(k>=raw&&u[k-raw].side!=1))return -1;
        return edge[k][d%2?0:1];
    }
    bool witness(int e)const{
        auto [i,j,d]=edge[raw+e];
        for(int k=0;k<6;k++)if(k/2!=d){
            int a=neighbor(i,k);if(a<0)continue;
            int b=neighbor(j,k);if(b>=0&&neighbor(a,2*d)==b)return true;
        }return false;
    }
    static double flight(const Pilot &q){return (q.side>0?37./6:1./18)/abs(q.v);}
    struct Hit{double t;int e,side;bool operator<(const Hit&o)const{return t>o.t||(t==o.t&&e>o.e);}};
    priority_queue<Hit> heap;
    void ramp(int e,double t,double duration,double end){
        Pilot &q=u[e];double v=q.v,x=q.x,b=q.inv;
        double s=1e20;int side=1;
        if(v<0){
            double D=v*v-b*x;
            if(D>=0){s=2*x/(-v+sqrt(D));side=-1;}
        }
        double fin=x+duration*(v+.25*b*duration);
        if(fin>=1&&s>duration){
            double r=sqrt(v*v+b*(1-x));s=v>=0?2*(1-x)/(v+r):2*(r-v)/b;
            side=1;
        }
        if(s<=duration+1e-14){
            q.x=side==1?1:0;q.v=v+.5*b*s;
            if(side<0){q.lower++;q.mn=0;}
            heap.push({min(end,t+s),e,side});return;
        }
        q.v=v+.5*b*duration;q.x=clamp(fin,0.,1.);
        if(v<0 && q.v>=0){q.turn++;q.mn=min(q.mn,x-v*v/b);}
        q.mn=min(q.mn,q.x);
    }
    void fly(double t){
        if(fixed)return;
        double end=t+dt;
        for(int e=0;e<m;e++){
            auto &q=u[e];
            if(q.side){if(q.next<=end)heap.push({q.next,e,q.side});}
            else ramp(e,t,dt,end);
        }
        while(!heap.empty()){
            auto [s,e,side]=heap.top();heap.pop();auto &q=u[e];events++;
            double phase=(rev?2*last-s:s)-q.origin+(side<0?.5*q.T:0);
            double offset=abs(remainder(phase,q.T))/q.T;
            bool hand=offset<1./36;
            q.margin=min(q.margin,abs(offset-1./36));
            bool open=hand&&(side>0||witness(e));
            if(hand&&!open)q.blocked++;
            if(!q.side&&side>0&&!open)q.topmiss++;
            bool toRamp=q.side?open:!open;
            if(q.side==1&&open){q.departures++;if(q.first<0)q.first=s;}
            if(q.side==0&&open&&side>0&&q.back<0)q.back=s;
            if(toRamp){
                q.side=0;q.x=side>0?1:0;q.v=-side*abs(q.v);
                ramp(e,s,end-s,end);
            }else{
                q.side=side;q.x=side>0?1:0;q.v=abs(q.v);q.next=s+flight(q);
                if(q.next<=end)heap.push({q.next,e,side});
            }
        }
    }
    inline void add(int a,int b,double g){
        double d=g*(p[a]-p[b]);K[a]+=d;K[b]-=d;
    }
    virtual void force(bool track){
        fill(K.begin(),K.end(),0.);
        for(int k=0;k<raw;k++)add(edge[k][0],edge[k][1],1.);
        for(int e=0;e<m;e++){
            auto [i,j,l,start]=L[e];Pilot &q=u[e];
            double w=(q.side>0?.125:1),wx=0;
            if(!q.side){
                double r=sqrt(1+8*q.x),z=.5*pi*(r-1);
                w=.5625+.4375*cos(z);wx=-.875*pi*sin(z)/r;
            }
            q.w=w;
            double d=p[i]-p[j];int a=i;double S=0;
            for(int k=0;k<l;k++){
                int b=k==l-1?j:start+k;
                double h=p[a]-p[b];S+=h*h;
                double f=l*w*h;K[a]+=f;K[b]-=f;a=b;
            }
            double B=.5*max(0.,l*S-d*d);
            q.F=-wx*B;
            if(track){q.peak=max(q.peak,B);q.peakE=max(q.peakE,w*B);}
            double z=(1-w)*d;K[i]+=z;K[j]-=z;
        }
    }
    virtual void kick(double h){
        for(int i=0;i<N;i++)P[i]-=h*K[i];
        if(!fixed&&!mute)for(auto &q:u)if(!q.side){
            double old=q.v;q.v+=h*q.F*q.inv;
            if(old<0 && q.v>=0)q.turn++;
            double W=.5*(old+q.v)*h*q.F;
            q.work+=W;q.abswork+=abs(W);
        }
    }
    void step(double t){
        kick(.5*dt);
        for(int i=0;i<N;i++)p[i]+=dt*inv[i]*P[i];
        fly(t);force(true);kick(.5*dt);
    }
    virtual const double *readout(){return K.data();}
    virtual double wave()const{
        long double E=0;
        for(int i=0;i<N;i++)E+=p[i]*K[i]+inv[i]*P[i]*P[i];
        return .5*double(E);
    }
    double pilot()const{
        long double E=0;
        for(auto &q:u)E+=.5*(q.v*q.v/q.inv-q.x)-1./16;
        return E;
    }
    virtual void prep(double E,bool patch){
        if(E==0){force(false);return;}
        if(patch){
            copy(bell.begin(),bell.end(),p.begin());
            for(auto [i,j,l,start]:L)for(int k=1;k<l;k++)p[start+k-1]=(p[i]*(l-k)+p[j]*k)/l;
        }else{
            // Complete plateau. Inject only at primary sites. This whole interval precedes the free run.
            auto area=[](double t){t/=5;return t-sin(2*pi*t)/(2*pi);};
            for(int s=1;s<=5*sub;s++){
                double g=area((s-.5)*dt)-area((s-1)*dt);
                for(int i=0;i<n;i++)p[i]+=g*bell[i];
                force(false);
                for(int i=0;i<N;i++){P[i]-=.5*dt*K[i];p[i]+=dt*inv[i]*P[i];}
                force(false);
                for(int i=0;i<N;i++)P[i]-=.5*dt*K[i];
                g=area(s*dt)-area((s-.5)*dt);
                for(int i=0;i<n;i++)p[i]+=g*bell[i];
            }
        }
        force(false);source=sqrt(E/wave());
        for(int i=0;i<N;i++){p[i]*=source;P[i]*=source;}
        force(false);
    }
    double seedwave(int e,double target){
        auto [i,j,l,k]=L[e];double sum=0,r=0,prev=0;
        for(int a=1;a<=l;a++){
            double cur=a==l?0:sin(pi*a/l);
            sum+=(cur-prev)*(cur-prev);
            if(a<l)r+=cur*K[k+a-1];
            prev=cur;
        }
        double b=.5*l*u[e].w*sum,amp=(sqrt(r*r+4*b*target)-r)/(2*b);
        for(int a=1;a<l;a++)p[k+a-1]+=amp*sin(pi*a/l);
        return amp;
    }
    void thermal(string file,bool probe){
        // Site and private initial momenta specified by the heat-transfer control.
        auto z=readfile<double>(file,2*N);
        if(probe){
            for(int i=0;i<N;i++){P[i]+=z[i];p[i]+=z[i+N];}
        }else{
            copy_n(z.begin(),N,P.begin());copy_n(z.begin()+N,N,p.begin());
        }
        force(false);
    }
    struct Snap{Vec p,P;vector<Pilot> u;};
    void reverse_test(int begin,int steps,const Snap&s,ostream &z){
        rev=true;
        for(double &q:P)q=-q;
        for(auto &q:u){
            if(q.side)q.next=last+flight(q)-(q.next-last);
            else q.v=-q.v;
        }
        for(int k=0;k<steps-begin;k++)step(last+k*dt);
        double dp=0,dP=0,dx=0,dv=0,df=0;int errs=0;
        for(int i=0;i<N;i++){dp=max(dp,abs(s.p[i]-p[i]));dP=max(dP,abs(s.P[i]+P[i]));}
        double t0=begin*dt;
        for(int e=0;e<m;e++){
            auto &q=u[e];auto &r=s.u[e];errs+=q.side!=r.side;
            dx=max(dx,abs(q.x-r.x));dv=max(dv,abs((q.side?q.v:-q.v)-r.v));
            if(r.side&&q.side)df=max(df,abs(t0+flight(q)-(q.next-(2*last-t0))-r.next));
        }
        z<<errs<<" "<<dp<<" "<<dP<<" "<<dx<<" "<<dv<<" "<<df<<endl;
    }
    void run(string dest,string mode,double E,double rough,int steps,bool backward,string heat){
        bool patch=n==4096;mute=mode=="mute";fixed=mode=="fixed"||mode=="darkfixed";last=steps*dt;
        int cut=rough&&!patch?sub*27/8:0;
        prep(E,patch);if(heat!="-")thermal(heat,mode=="probe");
        energy0=wave();double origin=pilot();double amp=0;Snap snap;
        ofstream signals(dest+".y",ios::binary),stats(dest+".txt"),masks(dest+".x",ios::binary);
        stats<<setprecision(17);
        ofstream states;
        if(mode=="dark"||mode=="darkfixed")states.open(dest+".state",ios::binary);
        double base=energy0;
        for(int k=0;k<=steps;k++){
            if(k==cut){
                if(rough){
                    assert(u[seed].side==1);
                    double old=wave();amp=seedwave(seed,rough);force(true);
                    assert(abs(wave()-old-rough)<1e-10);
                }else force(true);
                base=wave()+pilot()-origin;
                if(backward)snap={p,P,u};
            }
            if(k%sub==0){
                if(states.is_open()){
                    states.write((char*)p.data(),N*sizeof(double));
                    states.write((char*)P.data(),N*sizeof(double));
                }
                int count=0,lo=0,unfinished=0,turned=0,reject=0;Vec x(m);
                double B=0;
                for(int e=0;e<m;e++){
                    auto &q=u[e];x[e]=q.x;count+=q.side!=1;lo+=q.side==-1;
                    unfinished+=q.first>=0&&q.back<0;turned+=q.turn>0;reject+=q.topmiss>0;
                    B+=q.peakE;
                }
                double en=wave(),mech=pilot()-origin;
                stats<<k/sub<<" "<<count<<" "<<lo<<" "<<unfinished<<" "<<turned<<" "<<reject
                     <<" "<<en<<" "<<mech<<" "<<en+mech-base<<" "<<B<<endl;
                masks.write((char*)x.data(),m*sizeof(double));
                if(k>0)signals.write((const char*)readout(),n*sizeof(double));
            }
            if(k<steps)step(k*dt);
        }
        ofstream data(dest+".log");data<<setprecision(17);
        data<<seed<<" "<<amp<<" "<<source<<" "<<energy0<<" "<<totalcost<<" "<<minstock<<" "<<peakload<<" "<<extra<<" "<<events<<endl;
        ofstream state(dest+".q",ios::binary);
        for(auto &q:u){
            double row[]={q.first,q.back,q.mn,q.peak,q.peakE,q.work,q.abswork,q.margin,double(q.lower),
                         double(q.turn),double(q.topmiss),double(q.blocked),double(q.departures),double(q.side)};
            state.write((char*)row,sizeof row);
        }
        if(backward)reverse_test(cut,steps,snap,data);
    }
};
#ifndef GRUT_ROTOR
int main(int argc,char**argv){
    assert(argc==11);World z(argv[1],stoi(argv[3]),argv[4]);
    z.run(argv[2],argv[5],stod(argv[6]),stod(argv[7]),stoi(argv[8])*z.sub,stoi(argv[9]),argv[10]);
}
#endif
