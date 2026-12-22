// The parent's distant pulse sent through a core whose paths carry finite spins, with the new
// chamber and hands. Drive, launch, readout and visible forces are the parent's (pulse.cpp, quantum.cpp).
// Ripples, late pilots and refused gates from before the launch are kept.
#include "wheel.hpp"
template<int R>struct Probe:Wheel<R>{
    using W=Wheel<R>;using W::W;using W::P;using W::p;using W::K;using W::N;using W::dt;using W::inv;using W::V;using W::n;using W::m;using W::u;
    void loud(double t){
        this->quantum(true);for(int j=0;j<N;j++)P[j]-=.5*dt*K[j];
        for(int j=0;j<N;j++)p[j]+=dt*P[j]*inv[j];
        this->move(t);this->force(true);
        for(int j=0;j<N;j++)P[j]-=.5*dt*K[j];
        this->quantum(true);
    }
    double energy(double t){
        double E=this->wave()+this->spins()+this->teethEnergy(t);
        for(int e=0;e<m;e++)E+=W::pilot(e)+this->hand(e);
        return E;
    }
    int late(){int a=0;for(int e=0;e<m;e++)a+=this->misses[e]>0;return a;}
    int away(){int a=0;for(auto &q:u)a+=q.side!=1;return a;}
    void probe(string dest,int begin,int T,int sub){
        for(int k=0;k<begin*sub;k++)this->advance(k*dt);
        for(int e=0;e<m;e++)u[e].F=0;
        this->force(true);
        auto area=[&](double t){t/=T;return t-sin(2*pi*t)/(2*pi);};
        double t0=begin,work=0,base=energy(t0);int before=late();
        auto push=[&](double v){double a=V;for(int i=0;i<N;i++)p[i]+=v*this->amp*this->drive[i];this->force(false);work+=V-a;};
        ofstream f(dest+".txt"),y(dest+".y",ios::binary);f<<setprecision(15);
        for(int k=0;k<(T+12)*sub;k++){
            double t=t0+k*dt;
            if(k<T*sub)push(area((k+.5)*dt)-area(k*dt));
            loud(t);
            if(k<T*sub)push(area((k+1)*dt)-area((k+.5)*dt));
            if((k+1)%sub==0){
                int j=(k+1)/sub;if(j>T)y.write((const char*)this->readout(),8*n);
                // time, ledger, work of the pulse, late before launch, late now, pilots off the top, largest B
                f<<j<<" "<<energy(t0+j)-base-work<<" "<<work<<" "<<before<<" "<<late()<<" "<<away()<<" "<<this->maxB<<endl;
            }
        }
        // every late pilot: number, first missed gate, side at the end
        ofstream g(dest+".late");g<<setprecision(12);
        for(int e=0;e<m;e++)if(this->misses[e])g<<e<<" "<<this->firstMiss[e]<<" "<<u[e].side<<"\n";
    }
};
int main(int argc,char**v){
    // out chart sub raw table s kappa share length3 wide3 length5 wide5 begin duration
    assert(argc==15);int sub=stoi(v[3]);
    Probe<24> a(v[2],sub,stoi(v[4]),v[5],stoi(v[6]),stod(v[7]),stod(v[8]),0.,{stod(v[9]),stod(v[10])},{stod(v[11]),stod(v[12])});
    a.probe(v[1],stoi(v[13]),stoi(v[14]),sub);
}
