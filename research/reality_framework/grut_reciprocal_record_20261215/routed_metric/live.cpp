// Split recorded switch dynamics and Hamiltonian propagation on the same graph.
#ifdef NDEBUG
#error "Run with assertions enabled"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <set>
#include <vector>

constexpr double I=1.7, k=0.7071067811865475244;
constexpr int stages=12, ticks=16, horizon=120;
struct V {
    double f=0, u=0, v=0;
    V operator-(const V &z) const { return {f-z.f,u-z.u,v-z.v}; }
    void add(const V &z,double c) { f+=c*z.f; u+=c*z.u; v+=c*z.v; }
};
struct Edge {
    int a,b,axis,votes,stage;
    int dest,side=-1,sign=0;
};
struct Switch {
    int first,second,left,right,stage;
    bool flipped=false;
    int votes;
    std::set<int> neighbors;
    std::vector<int> faces;
};
struct Face {int stage,one,two,damage=0;};

// Negative input selects a constant per-switch free energy of its magnitude.
double extra(double price,int votes){return price>=0?price*votes:-price;}

struct Graph {
    int n=0, nlinks=0, ns=0, nf=0, lost=0;
    std::vector<int> depth;
    std::vector<std::array<int,3>> outgoing;
    std::vector<Edge> links;
    std::vector<Switch> tiles;
    std::vector<Face> faces;

    explicit Graph(const char *path) {
        std::ifstream in(path);
        int N,E,S,F;
        in>>N>>E>>S>>F;
        assert(in && N>0 && E>0 && S>0 && F>0);
        depth.resize(N); outgoing.resize(N,{-1,-1,-1});
        links.resize(E); tiles.resize(S); faces.resize(F);
        for(int &x:depth)in>>x;
        for(auto &e:links) {
            in>>e.a>>e.b>>e.axis>>e.votes>>e.stage;
            e.dest=e.b;
        }
        for(auto &s:tiles) {
            in>>s.first>>s.second>>s.left>>s.right>>s.stage;
            const auto &a=links[s.first], &b=links[s.second];
            const auto &l=links[s.left], &r=links[s.right];
            s.votes=a.votes+b.votes;
            assert(a.axis==b.axis && l.axis==r.axis && a.axis!=l.axis);
            assert(a.a==l.a && a.b==r.a && b.a==l.b && b.b==r.b);
        }
        for(auto &f:faces)in>>f.stage>>f.one>>f.two;
        assert(in);
    }
    void grow(int t) {
        while(nlinks<int(links.size()) && links[nlinks].stage<=t) {
            auto &e=links[nlinks];
            n=std::max({n,e.a+1,e.b+1});
            assert(outgoing[e.a][e.axis]<0);
            outgoing[e.a][e.axis]=nlinks++;
        }
        while(ns<int(tiles.size()) && tiles[ns].stage<=t)++ns;
        // A later switch may also touch a face already present. Rebuild
        // current incidence from the eligible prefix, ignoring future tiles.
        for(int i=0;i<ns;++i) {
            tiles[i].neighbors.clear();
            tiles[i].faces.clear();
        }
        nf=lost=0;
        while(nf<int(faces.size()) && faces[nf].stage<=t) {
            auto &f=faces[nf];
            f.damage=0;
            for(int i:{f.one,f.two}) if(i>=0 && i<ns) {
                tiles[i].faces.push_back(nf);
                f.damage+=tiles[i].flipped;
            }
            if(f.two>=0 && f.two<ns) {
                // Disjoint tiles sharing a spoiled square occupy opposite edges.
                tiles[f.one].neighbors.insert(f.two);
                tiles[f.two].neighbors.insert(f.one);
            }
            lost+=f.damage>0;
            ++nf;
        }
        check();
    }
    void check() const {
        // The side edges stay intact. Each retired comparison link is
        // still traversable via a diagonal and one side, in either direction.
        for(int j=0;j<ns;++j) {
            auto &s=tiles[j];
            auto &a=links[s.first], &b=links[s.second], &l=links[s.left], &r=links[s.right];
            assert(l.dest==l.b && r.dest==r.b);
            if(s.flipped)assert(a.dest==r.b && b.dest==r.a);
            else assert(a.dest==a.b && b.dest==b.b);
        }
        // Recount complete faces from actual unswitched ports separately.
        int original=0;
        for(int v=0;v<n;++v)for(int a=0;a<3;++a) {
            int b=(a+1)%3;
            int j=outgoing[v][a],h=outgoing[v][b];
            if(j<0 || h<0 || links[j].sign || links[h].sign)continue;
            int s=outgoing[links[j].dest][b],t=outgoing[links[h].dest][a];
            if(s>=0 && t>=0 && !links[s].sign && !links[t].sign &&
                    links[s].dest==links[t].dest)++original;
        }
        assert(original==nf-lost);
        int count=0;
        for(int j=0;j<nf;++j) {
            auto &f=faces[j];
            int d=0;
            for(int i:{f.one,f.two}) if(i>=0 && i<ns)d+=tiles[i].flipped;
            assert(d==f.damage);
            count+=d>0;
        }
        assert(count==lost);
    }
    double structural(double price) const {
        double en=0;
        for(int i=0;i<ns;++i) if(tiles[i].flipped) {
            en+=2.+extra(price,tiles[i].votes);
            for(int j:tiles[i].neighbors)if(j<i && tiles[j].flipped)en-=1.;
        }
        return en;
    }
    void toggle(int i) {
        auto &s=tiles[i];
        auto &a=links[s.first], &b=links[s.second];
        std::swap(a.dest,b.dest);
        s.flipped=!s.flipped;
        a.sign=s.flipped?1:0; b.sign=-a.sign;
        a.side=b.side=s.flipped?links[s.left].axis:-1;
        for(int id:s.faces) {
            int &loss=faces[id].damage;
            lost-=loss>0;
            loss+=s.flipped?1:-1;
            lost+=loss>0;
            assert(loss>=0 && loss<=2);
        }
    }
};

struct Field {
    Graph &g;
    bool dynamic;
    bool fixed_mean=false;
    double mass=0.;
    std::vector<V> x,p,a;
    Field(Graph &graph,bool moving):g(graph),dynamic(moving),x(g.depth.size()),p(x),a(x) {
        x[0].f=.6;
    }
    // Forward corner gradient. A diagonal has displacement e_i +/- e_j.
    // A column of the inverse frame mixes x and y at the same source.
    double site(int j,bool force) {
        const V &z=x[j];
        double d[3]={}, pot=0;
        for(int id:g.outgoing[j]) if(id>=0) {
            const auto &e=g.links[id];
            V diff=x[e.dest]-z;
            double w=e.sign?.5:1.;
            d[e.axis]+=w*diff.f;
            if(e.sign)d[e.side]+=e.sign*w*diff.f;
            if(dynamic) {
                pot+=.5*I*w*(diff.u*diff.u+diff.v*diff.v);
                if(force) {
                    V load{0,I*w*diff.u,I*w*diff.v};
                    a[j].add(load,1.);a[e.dest].add(load,-1.);
                }
            }
        }
        double m=dynamic?std::exp(-.5*k*z.u):1., c=dynamic?k*z.v:0.;
        double r=m*d[0]-c*d[1], s=d[1]/m;
        pot+=.5*(r*r+s*s+d[2]*d[2]);
        if(force) {
            if(dynamic) {
                a[j].u+=.5*k*(r*m*d[0]-s*s);
                a[j].v+=k*r*d[1];
            }
            double grad[3]={m*r, s/m-c*r, d[2]};
            for(int id:g.outgoing[j])if(id>=0) {
                const auto &e=g.links[id];
                double t=grad[e.axis];
                if(e.sign)t=.5*(t+e.sign*grad[e.side]);
                a[j].f+=t;a[e.dest].f-=t;
            }
        }
        if(mass>0) {
            double pin=I*mass*mass;
            pot+=.5*pin*(z.u*z.u+z.v*z.v);
            if(force){a[j].u-=pin*z.u;a[j].v-=pin*z.v;}
        }
        return pot;
    }
    double energy(bool force=false) {
        if(force)std::fill(a.begin(),a.begin()+g.n,V{});
        double en=0;
        for(int j=0;j<g.n;++j) {
            auto &z=p[j];
            en+=site(j,force)+.5*(z.f*z.f+(z.u*z.u+z.v*z.v)/I);
        }
        if(force && fixed_mean && g.n>0) {
            V mean;
            for(int j=0;j<g.n;++j)mean.add(a[j],1./g.n);
            for(int j=0;j<g.n;++j){a[j].u-=mean.u;a[j].v-=mean.v;}
        }
        return en;
    }
    double local_change(int i) {
        auto &s=g.tiles[i];
        int j=g.links[s.first].a, l=g.links[s.second].a;
        double before=site(j,false)+site(l,false);
        g.toggle(i);
        double after=site(j,false)+site(l,false);
        g.toggle(i);
        return after-before;
    }
    // Kick, drift, kick. The caller initializes the force at batch boundaries.
    double advance(double dt) {
        for(int j=0;j<g.n;++j) {
            p[j].add(a[j],.5*dt);
            x[j].f+=dt*p[j].f;
            if(dynamic){x[j].u+=dt*p[j].u/I;x[j].v+=dt*p[j].v/I;}
        }
        double en=energy(true);
        double dk=0;
        for(int j=0;j<g.n;++j) {
            dk+=a[j].f*(p[j].f+.25*dt*a[j].f);
            if(dynamic)dk+=(a[j].u*(p[j].u+.25*dt*a[j].u)
                           +a[j].v*(p[j].v+.25*dt*a[j].v))/I;
            p[j].add(a[j],.5*dt);
        }
        return en+.5*dt*dk;
    }
};

double finite_difference(Graph g) {
    g.grow(stages);
    for(int i=0;i<g.ns;i+=3)g.toggle(i);
    g.check();
    Field y(g,true);
    for(int j=0;j<g.n;++j)
        y.x[j]={.1*std::cos(1.6*j),.04*std::sin(.8*j),.06*std::sin(.1*j)};
    y.energy(true);
    double err=0,h=1.e-4;
    for(int mode=0;mode<3;++mode) {
        std::vector<V> d(g.n);
        double force=0;
        for(int j=0;j<g.n;++j) {
            double w=std::cos(j*.73)/std::sqrt(g.n);
            d[j]={mode==0?w:0.,mode==1?w:0.,mode==2?w:0.};
            const auto &r=y.a[j];
            force+=r.f*d[j].f+r.u*d[j].u+r.v*d[j].v;
            y.x[j].add(d[j],h);
        }
        double plus=y.energy();
        for(int j=0;j<g.n;++j)y.x[j].add(d[j],-2*h);
        double minus=y.energy();
        for(int j=0;j<g.n;++j)y.x[j].add(d[j],h);
        err=std::max(err,std::abs((plus-minus)/(2*h)+force));
    }
    for(int j=0;j<g.ns;j+=51) {
        double before=y.energy(), change=y.local_change(j);
        g.toggle(j);
        err=std::max(err,std::abs(y.energy()-before-change));
    }
    assert(err<1.e-7);
    return err;
}
double sq(double x){return x*x;}

int main(int argc,char **argv) {
    // config, seed, price, substeps per jump block, event log, read-log, endpoint
    if(argc<8 || argc>9)return 2;
    Graph g(argv[1]);
    std::mt19937_64 rng(std::stoull(argv[2]));
    auto draw=[&]() {return (rng()>>11)*0x1.0p-53;};
    double fee=std::stod(argv[3]);
    int m=std::stoi(argv[4]);
    bool replay=std::stoi(argv[6]);
    double eps=finite_difference(g);
    Field live(g,true), clamped(g,false);
    if(argc==9) {
        // Diagnostic only. Reuse the same recorded switches to isolate shear.
        assert(replay);
        live.fixed_mean=std::string(argv[8])=="project";
        if(!live.fixed_mean)live.mass=std::stod(argv[8]);
    }
    std::ofstream record,end;
    std::ifstream input;
    if(replay)input.open(argv[5]);else record.open(argv[5]);
    end.open(argv[7],std::ios::binary);
    assert(end && (replay ? bool(input):bool(record)));
    double add=0,switchWork=0,absWork=0,structAdd=0,structSwitch=0,maxResidual=0;
    double peakU=0,peakV=0,far=0,aggregate=0,first=-1,peakRemote=0;
    int proposed=0,accepted=0,during=0,peakLost=0,off=0;
    int nextTick=-1,nextId=-1;
    auto read=[&](){if(!(input>>nextTick>>nextId))nextTick=-1;};
    if(replay)read();
    auto score=[&](double t){
        if(t>=stages) {
            peakLost=std::max(peakLost,g.lost);
            if(first<0 && 100*g.lost>g.nf)first=t;
        }
    };
    for(int tick=ticks;tick<ticks*horizon;++tick) {
        double t=double(tick)/ticks;
        bool changed=false;
        if(tick%ticks==0 && t<=stages) {
            double e=live.energy(),s=g.structural(fee);
            g.grow(tick/ticks);
            add+=live.energy()-e;
            structAdd+=g.structural(fee)-s;
            score(t);
            changed=true;
        }
        auto attempt=[&](int i,double mark) {
            ++proposed;
            assert(i>=0 && i<g.ns);
            auto &tile=g.tiles[i];
            int near=0;
            for(int u:tile.neighbors)near+=g.tiles[u].flipped;
            double cost=(tile.flipped?-1:1)*(2.+extra(fee,tile.votes)-near);
            double work=live.local_change(i);
            if(!replay && mark>=std::exp(-std::max(0.,cost)-std::max(0.,work)))return;
            if(!replay)record<<tick<<" "<<i<<"\n";
            switchWork+=work;absWork+=std::abs(work);
            structSwitch+=cost;
            ++accepted;during+=t<stages;off+=!tile.flipped;
            g.toggle(i);changed=true;
            score(t);
        };
        if(replay) {
            while(nextTick==tick){attempt(nextId,0);read();}
        } else {
            // Uniformize the independent rate-0.1 streams for this block.
            double exposure=.1*g.ns/ticks,clock=0;
            while((clock-=std::log1p(-draw()))<exposure) {
                int i=int(draw()*g.ns);
                double mark=draw();attempt(i,mark);
            }
        }
        if(changed){live.energy(true);clamped.energy(true);}
        for(int sub=0;sub<m;++sub) {
            double dt=1./(ticks*m);
            // Fourth-order symmetric composition between event blocks.
            constexpr double w=1.351207191959657634;
            double e=0;
            for(double c:{w,1.-2.*w,w}) {
                e=live.advance(c*dt);
                clamped.advance(c*dt);
            }
            maxResidual=std::max(maxResidual,std::abs(e-add-switchWork));
            assert(std::isfinite(e));
        }
        if(tick%ticks==ticks-1) {
            g.check();
            assert(std::abs(g.structural(fee)-structAdd-structSwitch)<1.e-8);
        }
        double remote=0;
        for(int j=0;j<g.n;++j) {
            const V &x=live.x[j];
            peakU=std::max(peakU,std::abs(x.u));peakV=std::max(peakV,std::abs(x.v));
            if(g.depth[j]>=5) {
                remote+=.5*sq(live.p[j].f);
                peakRemote=std::max(peakRemote,std::hypot(x.u,x.v));
            }
        }
        far=std::max(far,remote);
    }
    assert(!replay || nextTick==-1);
    double norm=0,delta=0,maxDiff=0,mu=0,mv=0,power=0;
    for(int j=0;j<g.n;++j) {
        mu+=live.x[j].u;mv+=live.x[j].v;
        power+=sq(live.x[j].u)+sq(live.x[j].v);
        norm+=sq(clamped.x[j].f)+sq(clamped.p[j].f);
        double d=sq(live.x[j].f-clamped.x[j].f)+sq(live.p[j].f-clamped.p[j].f);
        delta+=d;aggregate+=live.p[j].f;
        if(g.depth[j]>=5)maxDiff=std::max(maxDiff,std::sqrt(d));
        double buf[]={live.x[j].f,live.p[j].f,live.x[j].u,live.p[j].u,live.x[j].v,live.p[j].v,
                      clamped.x[j].f,clamped.p[j].f};
        end.write(reinterpret_cast<char *>(buf),sizeof(buf));
    }
    assert(std::abs(aggregate)<1.e-9);
    std::cout<<std::setprecision(15)<<proposed<<" "<<accepted<<" "<<during<<" "<<off<<" "
        <<first<<" "<<peakLost<<" "<<g.lost<<" "<<peakU<<" "<<peakV<<" "<<peakRemote<<" "
        <<far<<" "<<std::sqrt(delta/norm)<<" "<<maxDiff<<" "<<add<<" "<<switchWork<<" "
        <<absWork<<" "<<maxResidual<<" "<<structAdd<<" "<<structSwitch<<" "
        <<std::abs(aggregate)<<" "<<eps<<" "<<live.energy()<<" "<<(sq(mu)+sq(mv))/(g.n*power)<<"\n";
}

