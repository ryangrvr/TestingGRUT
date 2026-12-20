#include "route.hpp"
#include "waves.hpp"

struct Experiment {
    Field f;
    int steps;
    bool active=false;
    double t0=-1,t=0.,target=0,initial=0,err=0,gauss=0,wrong=0,peak=0,record=0;
    double birth=0,swapwork=0,abswork=0;
    int swaps=0,acts=0;
    ofstream log,endpoint;
    Experiment(Support &g,int M,int control,int rate,const string &path,bool read):
        f(g,M,control),steps(rate) {
        if(!read){log.open(path+".log");log<<setprecision(17);}
        endpoint.open(path+".bin",ios::binary);
        assert(endpoint);
    }
    void score(Support &g) {
        double h=f.energy(g);
        if(!isfinite(h))throw logic_error("nonfinite energy");
        err=max(err,abs(h-target));
        gauss=max(gauss,f.gauss(g));
        wrong=max(wrong,f.gauss(g,true));
        peak=max(peak,f.nonuniform(g));
        for(int i=0;i<g.n;++i)record=max(record,hypot(f.x[f.slot(i)],f.x[f.slot(i)+1]));
    }
    void arrive(Support &g,double now) {
        if(!active)return;
        double elapsed=now-t;
        assert(elapsed>=0.);
        int count=int(ceil(elapsed*steps));
        for(int i=0;i<count;++i){
            f.advance(g,elapsed/count);
            if((i+1)%steps==0)score(g);
        }
        t=now;
        score(g);
    }
    void grown(Support &g,double now) {
        if(log.is_open())log<<now<<" A "<<g.ne<<"\n";
        if(active){
            double h=f.energy(g);
            // New canonical pairs start at zero in the prepared vertex phases.
            Support old=g;
            --old.ne;
            while(old.nf>0 && old.faces[old.nf-1].stamp==g.ne)--old.nf;
            while(old.nt>0 && old.tiles[old.nt-1].stamp==g.ne)--old.nt;
            // Any just-added record has vanishing site energy.
            double add=h-f.energy(old);target+=add;birth+=add;
            ++acts;
            score(g);
        } else if(g.n==61) {
            active=true;t=t0=now;
            f.inject(g);
            initial=target=f.energy(g);score(g);
        }
    }
    double switch_cost(Support &g,int i,double now) {
        if(!active)return 0;
        arrive(g,now);
        if(log.is_open())log<<now<<" P "<<i<<"\n";
        double before=f.energy(g);
        g.toggle(i);
        double delta=f.energy(g)-before;
        g.toggle(i);
        return delta;
    }
    void flipped(Support &g,int i,double now,double work) {
        if(log.is_open())log<<now<<" S "<<i<<"\n";
        if(!active)return;
        target+=work;swapwork+=work;abswork+=abs(work);
        ++swaps;score(g);
    }
    void finish(Support &g,double now) {
        if(log.is_open())log<<now<<" E 0\n";
        assert(active && now>=t);
        arrive(g,now);
        auto vals=f.sample(g);
        endpoint.write(reinterpret_cast<char*>(vals.data()),vals.size()*sizeof(double));
        assert(endpoint);
    }
    void replay(Support &g,const string &path) {
        ifstream in(path+".log");assert(in);
        double now,change=0.;char op;int id;
        while(in>>now>>op>>id) {
            if(op=='A'){
                arrive(g,now);g.add();assert(g.ne==id);grown(g,now);
            } else if(op=='P'){
                change=switch_cost(g,id,now);
            } else if(op=='S'){
                g.toggle(id);flipped(g,id,now,change);
            } else if(op=='E'){finish(g,now);return;}
        }
        throw logic_error("incomplete replay");
    }
    void dump(){
        cout<<setprecision(16)<<t0<<" "<<t<<" "<<acts<<" "<<swaps<<" "<<initial<<" "<<birth<<" "
            <<swapwork<<" "<<abswork<<" "<<err/initial<<" "<<gauss<<" "<<wrong<<" "<<peak<<" "<<record<<"\n";
    }
};

void derivatives(Support g,int m) {
    while(g.ne<int(g.edges.size()))g.add();
    assert(g.nt>0);
    for(int j=0;j<g.nt;j+=2)g.toggle(j);
    Field f(g,m,0);
    for(size_t j=0;j<f.x.size();++j)f.x[j]=.037*sin(1.32*j+.7);
    f.energy(g); auto v=f.d;
    double worst=0,h=1.e-5;
    for(int i=0;i<int(v.size());++i) {
        f.x[i]+=h;double a=f.energy(g);f.x[i]-=2*h;double b=f.energy(g);f.x[i]+=h;
        int other;double sign;
        if(i<2*f.E){other=i<f.E?i+f.E:i-f.E;sign=i<f.E?-1.:1.;}
        else {bool first=(i-2*f.E)%8<4;other=i+(first?4:-4);sign=first?-1.:1.;}
        worst=max(worst,abs((a-b)/(2*h)-sign*v[other]));
    }
    assert(worst<1.e-7);
    cout<<setprecision(16)<<worst<<"\n";
}

int main(int argc,char **argv) {
    if(argc!=10)return 2;
    Support g(argv[1]);
    uint64_t seed=stoull(argv[2]);
    int M=stoi(argv[4]),control=stoi(argv[5]),steps=stoi(argv[6]);
    bool read=bool(stoi(argv[7]));
    Experiment exp(g,M,control,steps,argv[8],read);
    if(read)exp.replay(g,argv[9]);
    else {
        derivatives(g,M);
        Clock<Experiment> clock(g,exp,M,false,16,0.,1.e8,seed);
        Search<Experiment> search(clock,seed,stod(argv[3]));
        search.run();
    }
    exp.dump();
}
