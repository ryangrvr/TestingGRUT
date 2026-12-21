// First passage timing, separate from the long-run count of eventual trips.
#define TIMING_CHECK
#include "quantum.cpp"
int main(int argc,char**v){
    assert(argc==7);
    const int sub=stoi(v[3]);
    Spins<12> a(v[1],sub,stoi(v[4]),v[5],8192);
    if(!stoi(v[6]))a.gain=0;
    Vec low(a.m,-1),release(a.m,-1),rejected(a.m,-1);
    vector<int> side(a.m);Vec next(a.m);
    a.all(0,false);
    for(int k=0;k<60*sub;k++){
        for(int j=0;j<a.m;j++){side[j]=a.u[j].side;next[j]=a.u[j].next;}
        a.evolve(k*a.dt,false);
        for(int j=0;j<a.m;j++){
            auto &q=a.u[j];
            if(q.lower&&low[j]<0){
                if(q.side<0)low[j]=q.next-a.flight(q);
                else{
                    // This step contains a lower reflection, bracket it by the full step.
                    low[j]=(k+.5)*a.dt;
                }
            }
            if(side[j]<0&&q.side==0&&release[j]<0)release[j]=next[j];
            if(q.topmiss&&rejected[j]<0)rejected[j]=(k+.5)*a.dt;
        }
    }
    ofstream f(v[2]);f<<setprecision(17);
    for(int j=0;j<a.m;j++){
        auto &q=a.u[j];
        f<<j<<" "<<q.first<<" "<<low[j]<<" "<<release[j]<<" "<<q.back<<" "
         <<rejected[j]<<" "<<q.blocked<<" "<<q.topmiss<<" "<<q.lower<<" "<<q.turn<<"\n";
    }
}
