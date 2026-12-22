#include "wheel.hpp"
// out chart sub raw table s kappa share g tmax mode levels length3 wide3 length5 wide5
template<int R>void run(char **v){
    int sub=stoi(v[3]),T=stoi(v[10]);string out=v[1],mode=v[11];
    Wheel<R> a(v[2],sub,stoi(v[4]),v[5],stoi(v[6]),stod(v[7]),stod(v[8]),stod(v[9]),{stod(v[13]),stod(v[14])},{stod(v[15]),stod(v[16])});
    a.shut=mode=="shut";
    const auto u0=a.u;const auto g0=a.angle,J0=a.J;const auto z0=a.state;const auto p0=a.p,P0=a.P;
    ofstream f(out+".txt");f<<setprecision(12);
    double base=0;a.ready(0);
    // t, drift, pilots, spins, hands, teeth, heat, wall, heat within 21, within 12, missed, all misses,
    // trips, pilots with five trips, fewest trips, turned pilots, largest B, pilots off the top, norm error
    auto report=[&](double t){
        double W=0,S=a.spins(),H=0,V=a.teethEnergy(t),w=a.gain?a.potential:0;array<double,3> h{0,0,0};
        if(a.gain)h=a.heat();
        int missed=0,all=0,trips=0,five=0,turn=0,least=1<<30,away=0;
        for(int e=0;e<a.m;e++){
            W+=a.pilot(e);H+=a.hand(e);missed+=a.misses[e]>0;all+=a.misses[e];trips+=a.trips[e];
            five+=a.trips[e]>=5;least=min(least,a.trips[e]);turn+=a.u[e].turn>0;away+=a.u[e].side!=1;
        }
        double E=W+S+H+V+h[0]+w;if(!t)base=E;
        f<<t<<" "<<E-base<<" "<<W<<" "<<S<<" "<<H<<" "<<V<<" "<<h[0]<<" "<<w<<" "<<h[1]<<" "<<h[2]<<" "<<missed<<" "<<all<<" "
         <<trips<<" "<<five<<" "<<least<<" "<<turn<<" "<<a.maxB<<" "<<away<<" "<<a.maxNorm<<endl;
    };
    report(0);
    for(int k=0;k<T*sub;k++){a.advance(k*a.dt);if((k+1)%(5*sub)==0)report((k+1)/sub);}
    // pilot, inverse mass, legs, first miss, trips before it, misses, trips, turns, hand start and change,
    // pilot change, arrival energy error at first miss, blocked, closest approach to a gate edge
    ofstream g(out+".pilots");g<<setprecision(12);
    for(int e=0;e<a.m;e++)g<<e<<" "<<a.u[e].inv<<" "<<a.L[e].l<<" "<<a.firstMiss[e]<<" "<<a.missTrip[e]<<" "<<a.misses[e]<<" "<<a.trips[e]<<" "
        <<a.u[e].turn<<" "<<a.start0[e]<<" "<<a.hand(e)<<" "<<a.pilot(e)<<" "<<a.missEnergy[e]<<" "<<a.u[e].blocked<<" "<<a.u[e].margin<<"\n";
    if(mode=="reverse"){
        a.turnback(T);a.ready(T);
        for(int k=0;k<T*sub;k++)a.advance(T+k*a.dt);
        double d[7]={};int side=0;
        for(int e=0;e<a.m;e++){
            auto &q=a.u[e];auto &r=u0[e];side+=q.side!=r.side;
            d[0]=max(d[0],abs(q.x-r.x));d[1]=max(d[1],abs(q.v-r.v));
            d[2]=max(d[2],abs(a.stay(e)-(q.next-2*T)-r.next));
            d[3]=max(d[3],abs(remainder(a.angle[e]-g0[e],2*pi)));d[4]=max(d[4],abs(a.J[e]+J0[e]));
            for(int k=0;k<R;k++)d[5]=max(d[5],abs(a.state[e][k]-conj(z0[e][k])));
        }
        for(int i=a.relative;i<a.N;i++)d[6]=max({d[6],abs(a.p[i]-p0[i]),abs(a.P[i]+P0[i])});
        // chamber changes, then largest error in x, v, time to contact, angle, hand momentum, spin, heat field
        ofstream h(out+".rev");h<<side;for(double x:d)h<<" "<<x;h<<endl;
    }
}
int main(int argc,char**v){
    assert(argc==17);assert(stoi(v[12])==24);run<24>(v);
}
