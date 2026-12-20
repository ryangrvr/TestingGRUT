// Inspect the same quiet-clock process at fixed terminal inventory.
// A tangent test vector follows the changes of basis without backreaction.
#define GRUT_COMPLETION
#include "clock.hpp"
struct Probe: Quiet {
    vector<double> E,live,div;
    int count=0,peak=0,peak_lost=0;
    double err=0,wrong=0;
    int active=0,first=-1;
    explicit Probe(Support &g):E(g.ne),div(g.n) {
        for(int j=0;j<g.nf;++j){
            auto &z=g.faces[j];
            double a=sin(.31*(j+1));
            E[z.e]+=a;E[z.r]+=a;E[z.f]-=a;E[z.l]-=a;
        }
        live=E;
    }
    double divergence(Support &g,const vector<double> &D) {
        fill(div.begin(),div.end(),0.);
        for(int j=0;j<g.ne;++j) {
            div[g.edges[j].a]-=D[j];div[g.edges[j].dest]+=D[j];
        }
        double m=0;
        for(auto z:div)m=max(m,abs(z));
        return m;
    }
    void flipped(Support &g,int i,double,double){
        if(!count)first=i;
        ++count;auto &tile=g.tiles[i];
        live[tile.r]=E[tile.r]+(tile.on?E[tile.f]-E[tile.e]:0.);
        active+=tile.on?1:-1;
        peak=max(peak,active);peak_lost=max(peak_lost,g.lost);
        err=max(err,divergence(g,live));wrong=max(wrong,divergence(g,E));
    }
};
int main(int argc,char **argv){
    assert(argc==3);
    Support g(argv[1]);
    while(g.ne<int(g.edges.size()))g.add();
    g.audit();auto rings=g.rings;
    Probe field(g);
    Clock<Probe> c(g,field,10,false,16,0,1e8,stoull(argv[2]));
    for(int i=0;i<g.nt;++i)c.schedule(i);
    c.done=0;
    c.elapsed(1000000.);
    g.audit();
    int events=field.count,active=field.active;
    for(int i=0;i<g.nt;++i)if(g.tiles[i].on) {
        g.toggle(i);field.flipped(g,i,c.t,0.);
    }
    assert(!field.active && g.rings==rings && g.lost==0 && field.live==field.E);
    assert(events>0 && field.err<1.e-12);
    cout<<setprecision(17)<<events<<" "<<field.peak<<" "<<field.peak_lost<<" "
        <<active<<" "<<field.first<<" "<<field.err<<" "<<field.wrong<<" "<<rings.size()<<"\n";
}
