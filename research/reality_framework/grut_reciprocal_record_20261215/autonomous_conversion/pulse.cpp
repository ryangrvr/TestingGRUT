#include "converter.hpp"
struct Live:Converter{
    using Converter::Converter;
    void all(double t,bool sample){
        force(sample);if(gain){wall(t);V+=potential;}
    }
    void advance(double t){
        kick(.5*dt);if(gain)recoil(t,.5*dt);
        for(int i=0;i<N;i++)p[i]+=dt*P[i]*inv[i];
        contacts(t);all(t+dt,true);
        kick(.5*dt);if(gain)recoil(t+dt,.5*dt);
    }
    void probe(string dest,int start,string state,int duration){
        if(start){
            if(state!="-")receive(state);
            else if(!fixed)for(int k=0;k<start*sub;k++)contacts(k*dt);
        }
        auto area=[&](double t){t/=duration;return t-sin(2*pi*t)/(2*pi);};
        double work=0;
        auto push=[&](double v,double time){
            double a=V;
            for(int i=0;i<N;i++)p[i]+=v*amp*drive[i];
            all(time,false);work+=V-a;
        };
        all(start,true);double ref=wave()+pilot();
        ofstream f(dest+".txt"),y(dest+".y",ios::binary);
        f<<setprecision(17);
        vector<int> touched(m);
        int startTrips=counts()[2];
        for(int k=0;k<(duration+12)*sub;k++){
            double t=(start*sub+k)*dt;
            if(k<duration*sub)push(area((k+.5)*dt)-area(k*dt),t);
            advance(t);
            if(k<duration*sub)push(area((k+1)*dt)-area((k+.5)*dt),t+dt);
            if((k+1)%sub==0){
                int j=(k+1)/sub;
                if(j>duration)y.write((char*)readout(),n*sizeof(double));
                long double total=0;for(int i=0;i<relative;i++)total+=P[i];
                f<<j<<" "<<wave()+pilot()-ref-work<<" "<<work<<" "<<peakB<<" "<<peak<<" "<<total;
                for(int q:counts())f<<" "<<q;
                f<<" "<<accumulate(touched.begin(),touched.end(),0)<<" "<<counts()[2]-startTrips<<" "<<transferred<<endl;
            }
            for(int e=0;e<m;e++)if(!u[e].side)touched[e]=1;
        }
    }
};
int main(int argc,char**v){
    assert(argc==10);Live a(v[1],stoi(v[3]),stoi(v[4]),stod(v[5]));
    a.fixed=stoi(v[6]);a.probe(v[2],stoi(v[7]),v[8],stoi(v[9]));
}
