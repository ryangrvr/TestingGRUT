#pragma once
#include "support.hpp"
struct Quiet {
    void arrive(Support&,double) {}
    void grown(Support&,double) {}
    double switch_cost(Support&,int,double) {return 0.;}
    void flipped(Support&,int,double,double) {}
    void finish(Support&,double) {}
};

struct Draw {
    mt19937_64 rng;
    explicit Draw(uint64_t s):rng(s){}
    double uniform() {return (rng()>>11)*0x1.0p-53;}
};

struct Pending {};
template<class Observer> class Clock {
public:
    Support &g;
    Observer &field;
    int M,bits;
    bool independent;
    double outage,limit,t=0,done=-1;
    Draw gate,jump;
    vector<double> availability,when;
    set<pair<double,int>> next;
    long long hops=0,detours=0,trials=0,ballots=0,flips=0,before=0,landings=0;
    long long blocked=0,after=0,travelling=0,between=0;
    int max_queue=0,queued=0,peak=0,max_debt=0;
    double max_loss=0,late_max=0,first=-1,late_hit=-1,lastNew=0,max_wait=0;
    string status="complete";
    Clock(Support &graph,Observer &obs,int m,bool iid,int b,double out,double deadline,uint64_t seed):
        g(graph),field(obs),M(m),bits(b),independent(iid),outage(out),limit(deadline),
        gate(seed+113),jump(seed+1777),when(g.tiles.size(),-1.) {
        // Ratio of compatible to ordinary slot multiplicities on one bond.
        availability.push_back(1.);
        for(int j=1;j<=18;++j)
            availability.push_back(availability.back()*(iid?1.-m/18.:
                double(max(0,19-m-j))/(19-j)));
    }
    void score() {
        if(done<0){
            if(g.nf)max_loss=max(max_loss,double(g.lost)/g.nf);
            if(first<0 && 100*g.lost>g.nf)first=t;
        } else {
            peak=max(peak,g.lost);
            if(g.nf)late_max=max(late_max,double(g.lost)/g.nf);
            if(late_hit<0 && 100*g.lost>g.nf)late_hit=t;
        }
    }
    void schedule(int i) {
        if(when[i]>=0)next.erase({when[i],i});
        auto &q=g.tiles[i];
        int neighbors=0;
        for(int j:q.near)neighbors+=g.tiles[j].on;
        double eligible=availability[g.edges[q.e].votes]*availability[g.edges[q.f].votes];
        double jumpCost=(2.-neighbors)*(q.on?-1.:1.);
        double base=.1*(q.on?1.:eligible)*exp(-max(0.,jumpCost));
        when[i]=-1;
        if(base>0){
            double y=t-log1p(-jump.uniform())/base;
            when[i]=y;next.insert({y,i});
        }
    }
    void elapsed(double dt) {
        double stop=min(t+dt,limit);
        while(!next.empty() && next.begin()->first<=stop) {
            auto [time,i]=*next.begin();
            t=time;
            double work=field.switch_cost(g,i,t);
            if(jump.uniform()<exp(-max(0.,work))) {
                g.toggle(i);
                field.flipped(g,i,t,work);
                ++flips;
                if(done<0)++before;else ++after;
                for(int j:g.tiles[i].near)schedule(j);
                score();
            }
            schedule(i);
        }
        t=stop;
        if(t>=limit){status="timeout";throw Pending{};}
    }
    void checkword(const array<int,3> &w){
        for(int a:w) {
            max_debt=max(max_debt,abs(a));
            if(abs(a)>=(1<<(bits-1))) {status="word_full"; throw Pending{};}
        }
    }
    void offer() {
        // The physical service attempt is sampled at the end of each unit.
        // In the fast exchange law a uniformly drawn slot sees filling M/18.
        do {
            elapsed(1.);
            ++trials;
            if(outage>0 && gate.uniform()<outage){++blocked;continue;}
            if(gate.uniform()<M/18.)return;
        }while(true);
    }
    void hop(int v,int p,int u,bool transfer=false) {
        int j=g.ids.at(v)[p];
        assert(j>=0 && j<g.ne && g.ids[u][p^1]==j);
        ++hops;between+=transfer;
        offer();
        const auto &e=g.edges[j];
        if(e.dest!=e.b) {
            // Diagonal first in either direction, then the intact side.
            const auto &q=g.tiles[e.tile];
            const auto &other=g.edges[j==q.e?q.f:q.e];
            int corner=(v==e.a)?e.dest:other.a;
            int side=(v==e.a)?q.r:q.l;
            assert(v==e.a || (v==e.b && other.dest==v));
            ++detours;
            offer();
            auto &s=g.edges[side];
            assert((s.a==corner && s.dest==u)||(s.dest==corner && s.a==u));
        }
        ++landings;
    }
    void insert(int v,int p,int u,int votes) {
        auto &e=g.edges.at(g.ne);
        assert(e.a==((p&1)?u:v) && e.b==((p&1)?v:u) && e.axis==p/2 && e.votes==votes);
        field.arrive(g,t);
        bool fresh=u==g.n;
        auto changed=g.add();
        field.grown(g,t);
        for(int i:changed)schedule(i);
        if(fresh){max_wait=max(max_wait,t-lastNew);lastNew=t;}
        score();
    }
    void complete() {
        done=t;
        score();
        elapsed(108.);
        field.finish(g,t);
    }
    void dump() {
        g.audit();
        cout<<setprecision(16)<<status<<" "<<g.n<<" "<<g.ne<<" "<<g.nf<<" "<<g.nt<<" "
            <<t<<" "<<done<<" "<<lastNew<<" "<<max_wait<<" "<<hops<<" "<<detours<<" "<<trials<<" "
            <<ballots<<" "<<between<<" "<<max_queue<<" "<<queued<<" "<<max_debt<<" "<<blocked<<" "
            <<flips<<" "<<before<<" "<<after<<" "<<max_loss<<" "<<first<<" "<<late_max<<" "<<late_hit
            <<" "<<peak<<" "<<g.lost<<" "<<landings<<"\n";
    }
};
